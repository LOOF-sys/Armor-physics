// Replay files: a simulation is run once (PrecomputeJob), recorded frame by
// frame into a compressed, random-access file (ReplayWriter), and scrubbed later
// without recomputation (ReplayReader).
//
// File layout (little-endian):
//   Start    "ARMORRPL" | u32 version | u32 codec | u64 headerRaw | u64 headerComp | u32 checksum
//            | compressed header payload (static per-particle data, materials, parts, shot, ...)
//   Frame*   u32 'APFR' | u32 frame index | f64 time | u8 kind (0 key, 1 delta) | u8 codec | u16 0
//            | u32 keyframe index | u32 raw size | u32 compressed size | u32 stats size | u32 checksum
//            | SimStats bytes | compressed payload
//   Index    u32 'APIX' | u32 count | count x (u64 offset, f64 time, u32 kind, u32 key, SimStats bytes)
//   Footer   u64 index offset | u32 count | u32 stats size | u32 version | u32 'APEN'
// "SimStats bytes" = the SimStats fields as float64 in the fixed order of visitStats()
// (new fields are appended, so files stay readable in both directions).
// A file without index/footer (crashed run) is recovered by scanning frame blocks
// and verifying their checksums; it stops at the first incomplete block. Every frame
// read verifies its checksum.
//
// Keyframes store every particle: per channel, codes delta-coded along the particle
// list and split into byte planes before compression. Delta frames reference their
// keyframe (never the previous frame), so any frame decodes from at most two
// blocks. They carry a changed-particle bitmask (sleeping / static particles cost one
// bit) and, for changed particles only, code differences against the keyframe's
// quantisers (position boxes, channel scales); particles that left their keyframe
// box are stored as float32 exceptions, and a float16 channel that outgrew the
// keyframe scale is stored with its own scale. A new keyframe starts after 32
// frames or when more than 5% of the particles left their keyframe boxes.
// Codec: XPRESS_HUFF (LZMS compresses ~18% smaller but ~60x slower).
//
// Memory: the writer holds at most 4 snapshots (~45 B/particle each) plus the
// keyframe codes (~35 B/particle); the reader caches one decoded keyframe.
//
// Quantisation, worst case per particle (dead particles: flags exact, other channels unspecified):
//   position     16 bit per axis inside a per-block (4096 particles) robust box:
//                |error| <= box extent / 131070 per axis. Particles outside the box
//                (far-flung fragments) are stored exactly as float32 exceptions.
//   temperature  log-encoded uint16 over 0.1 K .. 1e11 K: relative error <= 2.2e-4; 0 K exact
//                (values outside the range are clamped).
//   phase        uint8, step 1/127 (0, 1, 2 exact): |error| <= 0.0040.
//   damage       uint8, step 1/255: |error| <= 0.0020.
//   speed, plastic strain, pressure, potential, current density:
//                float16 times a per-frame power-of-two scale s (largest |value| maps to
//                [2^14, 2^15)): relative error <= 2^-11 (4.9e-4) for |v| >= 6.1e-5 s,
//                absolute error <= 2^-25 s below that.
//   flags        exact.
// Unchanged particles in delta frames decode to their keyframe value, which lies in
// the same quantisation cell as the true value, so the bounds hold for every frame.
#include "Replay.h"
#include "Parallel.h"

#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <compressapi.h>

#include <algorithm>
#include <bit>
#include <cerrno>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <deque>
#ifdef ARMOR_REPLAY_DEBUG
#include <functional>
#endif
#include <mutex>
#include <type_traits>

namespace ap {

namespace {

static_assert(std::endian::native == std::endian::little, "replay files are little-endian");

constexpr char kFileMagic[8] = {'A', 'R', 'M', 'O', 'R', 'R', 'P', 'L'};
constexpr uint32_t kVersion = 1;
constexpr uint32_t kFrameMagic = 0x52465041u;  // "APFR"
constexpr uint32_t kIndexMagic = 0x58495041u;  // "APIX"
constexpr uint32_t kFooterMagic = 0x4E455041u; // "APEN"
constexpr uint32_t kBlock = 4096;
constexpr int kMaxKeyInterval = 32;
constexpr double kKeyLeaveFraction = 0.05;  // new keyframe when this many particles leave the keyframe boxes
constexpr size_t kQueueDepth = 2;              // snapshots in flight between the sim and the encoder
constexpr size_t kStartBytes = 8 + 4 + 4 + 8 + 8 + 4;
constexpr size_t kFrameHeaderBytes = 4 + 4 + 8 + 1 + 1 + 2 + 4 + 4 + 4 + 4 + 4;
constexpr size_t kFooterBytes = 8 + 4 + 4 + 4 + 4;
constexpr float kTempMin = 0.1f, kTempMax = 1e11f;

// Writer-thread counters (diagnostics only).
std::atomic<int> g_keyframes{0};
std::atomic<uint64_t> g_rawBytes{0}, g_encodeNs{0}, g_compressNs{0}, g_writeNs{0};
inline uint64_t nsSince(std::chrono::steady_clock::time_point t) {
    return uint64_t(std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t).count());
}

enum Codec : uint32_t { CodecNone = 0, CodecXpressHuff = 1, CodecLzms = 2 };
constexpr Codec kFrameCodec = CodecXpressHuff;  // see benchmark in the module report
constexpr Codec kHeaderCodec = CodecXpressHuff;

// ---------------------------------------------------------------------------
// Byte buffers
// ---------------------------------------------------------------------------
struct ByteWriter {
    std::vector<uint8_t> b;
    void bytes(const void* p, size_t n) {
        const size_t o = b.size();
        b.resize(o + n);
        if (n) std::memcpy(b.data() + o, p, n);
    }
    template <class T> void put(const T& v) { static_assert(std::is_trivially_copyable_v<T>); bytes(&v, sizeof(T)); }
    void str(const std::string& s) { put(uint32_t(s.size())); bytes(s.data(), s.size()); }
    void vec3(const Vec3& v) { put(v.x); put(v.y); put(v.z); }
    uint8_t* grow(size_t n) { const size_t o = b.size(); b.resize(o + n); return b.data() + o; }
};

struct ByteReader {
    const uint8_t* p = nullptr;
    size_t n = 0, o = 0;
    bool ok = true;
    void bytes(void* dst, size_t k) {
        if (!ok || o + k > n) { ok = false; if (k) std::memset(dst, 0, k); return; }
        if (k) std::memcpy(dst, p + o, k);
        o += k;
    }
    template <class T> T get() { T v{}; bytes(&v, sizeof(T)); return v; }
    const uint8_t* take(size_t k) {
        if (!ok || o + k > n) { ok = false; return nullptr; }
        const uint8_t* r = p + o;
        o += k;
        return r;
    }
    std::string str() {
        const uint32_t len = get<uint32_t>();
        if (!ok || o + len > n) { ok = false; return {}; }
        std::string s(reinterpret_cast<const char*>(p + o), len);
        o += len;
        return s;
    }
    Vec3 vec3() { Vec3 v; v.x = get<float>(); v.y = get<float>(); v.z = get<float>(); return v; }
};

uint32_t fnv1a(const uint8_t* p, size_t n, uint32_t h = 2166136261u) {
    for (size_t i = 0; i < n; ++i) { h ^= p[i]; h *= 16777619u; }
    return h;
}

// ---------------------------------------------------------------------------
// Half floats (round to nearest even)
// ---------------------------------------------------------------------------
uint16_t floatToHalf(float f) {
    uint32_t x;
    std::memcpy(&x, &f, 4);
    const uint32_t sign = (x >> 16) & 0x8000u;
    uint32_t mant = x & 0x007FFFFFu;
    const int exp = int((x >> 23) & 0xFF);
    if (exp == 0xFF) return uint16_t(sign | (mant ? 0x7E00u : 0x7C00u)); // NaN / Inf
    int e = exp - 127 + 15;
    if (e >= 0x1F) return uint16_t(sign | 0x7BFFu);                     // clamp to max finite
    if (e <= 0) {                                                        // subnormal / zero
        if (e < -10) return uint16_t(sign);
        mant |= 0x00800000u;
        const int shift = 14 - e;
        uint32_t h = mant >> shift;
        const uint32_t rem = mant & ((1u << shift) - 1), half = 1u << (shift - 1);
        if (rem > half || (rem == half && (h & 1))) ++h;
        return uint16_t(sign | h);
    }
    uint32_t h = (uint32_t(e) << 10) | (mant >> 13);
    const uint32_t rem = mant & 0x1FFFu;
    if (rem > 0x1000u || (rem == 0x1000u && (h & 1))) ++h; // may carry into the exponent (correct)
    if ((h & 0x7C00u) == 0x7C00u) h = 0x7BFFu;
    return uint16_t(sign | h);
}

float halfToFloat(uint16_t h) {
    const uint32_t sign = uint32_t(h & 0x8000u) << 16;
    const uint32_t e = (h >> 10) & 0x1Fu, m = h & 0x3FFu;
    uint32_t x;
    if (e == 0) {
        if (m == 0) x = sign;
        else { // subnormal
            int k = -1;
            uint32_t mm = m;
            do { ++k; mm <<= 1; } while (!(mm & 0x400u));
            x = sign | (uint32_t(127 - 15 - k) << 23) | ((mm & 0x3FFu) << 13);
        }
    } else if (e == 0x1F) {
        x = sign | 0x7F800000u | (m << 13);
    } else {
        x = sign | ((e - 15 + 127) << 23) | (m << 13);
    }
    float f;
    std::memcpy(&f, &x, 4);
    return f;
}

// ---------------------------------------------------------------------------
// Quantisers
// ---------------------------------------------------------------------------
inline uint16_t tempCode(float T) {
    if (!(T > 0.f)) return 0;
    static const float lnMin = std::log(kTempMin), inv = 65534.f / (std::log(kTempMax) - std::log(kTempMin));
    const float t = (std::log(clampf(T, kTempMin, kTempMax)) - lnMin) * inv;
    return uint16_t(1 + (int)std::lround(t));
}
inline float tempValue(uint16_t c) {
    if (c == 0) return 0.f;
    static const float lnMin = std::log(kTempMin), step = (std::log(kTempMax) - std::log(kTempMin)) / 65534.f;
    return std::exp(lnMin + float(c - 1) * step);
}
inline uint8_t phaseCode(float p) { return isBad(p) ? 0 : uint8_t(std::lround(clampf(p, 0.f, 2.f) * 127.f)); }
inline float phaseValue(uint8_t c) { return float(c) / 127.f; }
inline uint8_t damageCode(float d) { return isBad(d) ? 0 : uint8_t(std::lround(clampf(d, 0.f, 1.f) * 255.f)); }
inline float damageValue(uint8_t c) { return float(c) / 255.f; }

// Power-of-two scale so the largest |value| lands in [2^14, 2^15) as a half.
float halfScale(const float* v, const uint32_t* idx, size_t m) {
    float mx = 0.f;
    for (size_t k = 0; k < m; ++k) {
        const float a = std::fabs(v[idx ? idx[k] : k]);
        if (!isBad(a)) mx = std::max(mx, a);
    }
    if (mx <= 0.f) return 1.f;
    int e;
    std::frexp(mx, &e);           // mx = f * 2^e, f in [0.5, 1)
    return std::ldexp(1.f, e - 15);
}
inline uint16_t halfCode(float v, float invScale) { return isBad(v) ? 0 : floatToHalf(v * invScale); }

// ---------------------------------------------------------------------------
// Plane transforms: optional delta along the list, then byte planes (low, high).
// ---------------------------------------------------------------------------
void putU16(ByteWriter& w, const uint16_t* v, size_t m, bool delta) {
    uint8_t* lo = w.grow(2 * m);
    uint8_t* hi = lo + m;
    uint16_t prev = 0;
    for (size_t k = 0; k < m; ++k) {
        const uint16_t x = delta ? uint16_t(v[k] - prev) : v[k];
        prev = v[k];
        lo[k] = uint8_t(x & 0xFF);
        hi[k] = uint8_t(x >> 8);
    }
}
bool getU16(ByteReader& r, uint16_t* v, size_t m, bool delta) {
    const uint8_t* lo = r.take(2 * m);
    if (!lo) return false;
    const uint8_t* hi = lo + m;
    uint16_t prev = 0;
    for (size_t k = 0; k < m; ++k) {
        const uint16_t x = uint16_t(lo[k] | (uint16_t(hi[k]) << 8));
        v[k] = delta ? uint16_t(prev + x) : x;
        prev = v[k];
    }
    return true;
}
void putU8(ByteWriter& w, const uint8_t* v, size_t m) {
    uint8_t* o = w.grow(m);
    uint8_t prev = 0;
    for (size_t k = 0; k < m; ++k) { o[k] = uint8_t(v[k] - prev); prev = v[k]; }
}
bool getU8(ByteReader& r, uint8_t* v, size_t m) {
    const uint8_t* s = r.take(m);
    if (!s) return false;
    uint8_t prev = 0;
    for (size_t k = 0; k < m; ++k) { v[k] = uint8_t(prev + s[k]); prev = v[k]; }
    return true;
}

// ---------------------------------------------------------------------------
// Compression (Windows Compression API)
// ---------------------------------------------------------------------------
DWORD algorithmFor(uint32_t codec) { return codec == CodecLzms ? COMPRESS_ALGORITHM_LZMS : COMPRESS_ALGORITHM_XPRESS_HUFF; }

class Compressor {
public:
    ~Compressor() { if (h_) CloseCompressor(h_); }
    bool run(uint32_t codec, const std::vector<uint8_t>& in, std::vector<uint8_t>& out) {
        if (codec == CodecNone) { out = in; return true; }
        if (!h_ || codec != codec_) {
            if (h_) CloseCompressor(h_);
            h_ = nullptr;
            codec_ = codec;
            if (!CreateCompressor(algorithmFor(codec), nullptr, &h_)) { h_ = nullptr; return false; }
        }
        SIZE_T need = 0;
        if (!Compress(h_, in.data(), in.size(), nullptr, 0, &need) && GetLastError() != ERROR_INSUFFICIENT_BUFFER) return false;
        out.resize(need);
        SIZE_T got = 0;
        if (!Compress(h_, in.data(), in.size(), out.data(), out.size(), &got)) return false;
        out.resize(got);
        return true;
    }
private:
    COMPRESSOR_HANDLE h_ = nullptr;
    uint32_t codec_ = CodecNone;
};

class Decompressor {
public:
    ~Decompressor() { if (h_) CloseDecompressor(h_); }
    bool run(uint32_t codec, const uint8_t* in, size_t n, std::vector<uint8_t>& out, size_t rawSize) {
        out.resize(rawSize);
        if (codec == CodecNone) {
            if (n != rawSize) return false;
            std::memcpy(out.data(), in, n);
            return true;
        }
        if (!h_ || codec != codec_) {
            if (h_) CloseDecompressor(h_);
            h_ = nullptr;
            codec_ = codec;
            if (!CreateDecompressor(algorithmFor(codec), nullptr, &h_)) { h_ = nullptr; return false; }
        }
        SIZE_T got = 0;
        if (!Decompress(h_, in, n, out.data(), out.size(), &got)) return false;
        return got == rawSize;
    }
private:
    DECOMPRESSOR_HANDLE h_ = nullptr;
    uint32_t codec_ = CodecNone;
};

// ---------------------------------------------------------------------------
// Files (UTF-8 paths)
// ---------------------------------------------------------------------------
std::FILE* openFile(const std::string& path, const wchar_t* mode) {
    const int wn = MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, nullptr, 0);
    std::wstring w(wn > 0 ? size_t(wn) : 1, L'\0');
    if (wn > 0) MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, w.data(), wn);
    else return std::fopen(path.c_str(), mode[0] == L'w' ? "wb" : "rb");
    return _wfopen(w.c_str(), mode);
}

std::string ioError(const char* what, const std::string& path, int err) {
    std::string msg = std::string(what) + " '" + path + "'";
    if (err == ENOSPC) msg += ": disk full";
    else if (err) { char buf[128]; strerror_s(buf, sizeof buf, err); msg += std::string(": ") + buf; }
    return msg;
}

// ---------------------------------------------------------------------------
// Header serialisation
// ---------------------------------------------------------------------------
uint32_t statsFieldCount(); // defined with the SimStats serialiser below

void writeMaterial(ByteWriter& w, const Material& m) {
    w.str(m.name); w.str(m.category); w.str(m.notes); w.str(m.crystalBasis);
    const auto& fields = materialFields();
    w.put(uint32_t(fields.size()));
    for (const MaterialField& f : fields) { w.str(f.key); w.put(m.*(f.ptr)); }
    w.put(uint8_t(m.brittle)); w.put(uint8_t(m.granular)); w.put(uint8_t(m.builtin)); w.put(uint8_t(m.useCustomPotential));
    w.put(int32_t(m.crystal)); w.put(int32_t(m.atomicNumber)); w.put(int32_t(m.valenceElectrons));
    w.vec3(m.crystalCell);
    w.put(m.color[0]); w.put(m.color[1]); w.put(m.color[2]);
}

Material readMaterial(ByteReader& r) {
    Material m;
    m.name = r.str(); m.category = r.str(); m.notes = r.str(); m.crystalBasis = r.str();
    const uint32_t nf = r.get<uint32_t>();
    const auto& fields = materialFields();
    for (uint32_t k = 0; k < nf && r.ok; ++k) {
        const std::string key = r.str();
        const float v = r.get<float>();
        for (const MaterialField& f : fields)
            if (key == f.key) { m.*(f.ptr) = v; break; }
    }
    m.brittle = r.get<uint8_t>() != 0; m.granular = r.get<uint8_t>() != 0; m.builtin = r.get<uint8_t>() != 0;
    m.useCustomPotential = r.get<uint8_t>() != 0;
    m.crystal = (LatticeKind)r.get<int32_t>(); m.atomicNumber = r.get<int32_t>(); m.valenceElectrons = r.get<int32_t>();
    m.crystalCell = r.vec3();
    m.color[0] = r.get<float>(); m.color[1] = r.get<float>(); m.color[2] = r.get<float>();
    return m;
}

void writeShot(ByteWriter& w, const ShotInfo& s) {
    w.put(uint8_t(s.valid)); w.put(uint8_t(s.hit));
    w.vec3(s.dir); w.vec3(s.aim); w.vec3(s.entry); w.vec3(s.targetCenter);
    w.put(s.sEntry); w.put(s.sExit); w.put(s.losThickness); w.put(int32_t(s.firstMaterial));
    w.put(s.projectileMass); w.put(s.projectileLength); w.put(s.velocity);
}

ShotInfo readShot(ByteReader& r) {
    ShotInfo s;
    s.valid = r.get<uint8_t>() != 0; s.hit = r.get<uint8_t>() != 0;
    s.dir = r.vec3(); s.aim = r.vec3(); s.entry = r.vec3(); s.targetCenter = r.vec3();
    s.sEntry = r.get<float>(); s.sExit = r.get<float>(); s.losThickness = r.get<float>(); s.firstMaterial = r.get<int32_t>();
    s.projectileMass = r.get<float>(); s.projectileLength = r.get<float>(); s.velocity = r.get<float>();
    return s;
}

void writeHeader(ByteWriter& w, const ReplayHeader& h) {
    w.put(h.version);
    w.str(h.sceneName);
    w.put(h.particles); w.put(int32_t(h.level)); w.put(h.spacing); w.put(h.groundY); w.put(uint8_t(h.groundOn));
    w.vec3(h.boundsMin); w.vec3(h.boundsMax);
    w.put(h.duration); w.put(h.frameInterval); w.put(uint8_t(h.hasElectric));
    w.put(statsFieldCount());
    w.put(uint32_t(h.materials.size()));
    for (const Material& m : h.materials) writeMaterial(w, m);
    w.put(uint32_t(h.partNames.size()));
    for (const std::string& s : h.partNames) w.str(s);
    writeShot(w, h.shot);
    const size_t n = h.particles;
    w.bytes(h.mat.data(), n * sizeof(uint16_t));
    w.bytes(h.part.data(), n * sizeof(uint16_t));
    w.bytes(h.radius.data(), n * sizeof(float));
    w.bytes(h.initialFlags.data(), n);
}

bool readHeader(ByteReader& r, ReplayHeader& h) {
    h.version = r.get<uint32_t>();
    h.sceneName = r.str();
    h.particles = r.get<uint32_t>(); h.level = r.get<int32_t>(); h.spacing = r.get<float>(); h.groundY = r.get<float>();
    h.groundOn = r.get<uint8_t>() != 0;
    h.boundsMin = r.vec3(); h.boundsMax = r.vec3();
    h.duration = r.get<double>(); h.frameInterval = r.get<double>(); h.hasElectric = r.get<uint8_t>() != 0;
    (void)r.get<uint32_t>(); // SimStats field count (frame blocks / index carry their own sizes)
    const uint32_t nm = r.get<uint32_t>();
    if (!r.ok || nm > 65536) return false;
    h.materials.clear();
    for (uint32_t k = 0; k < nm && r.ok; ++k) h.materials.push_back(readMaterial(r));
    const uint32_t np = r.get<uint32_t>();
    if (!r.ok || np > 1000000) return false;
    h.partNames.clear();
    for (uint32_t k = 0; k < np && r.ok; ++k) h.partNames.push_back(r.str());
    h.shot = readShot(r);
    const size_t n = h.particles;
    if (!r.ok || r.o + n * 9 > r.n) return false;
    h.mat.resize(n); h.part.resize(n); h.radius.resize(n); h.initialFlags.resize(n);
    r.bytes(h.mat.data(), n * sizeof(uint16_t));
    r.bytes(h.part.data(), n * sizeof(uint16_t));
    r.bytes(h.radius.data(), n * sizeof(float));
    r.bytes(h.initialFlags.data(), n);
    return r.ok;
}

// ---------------------------------------------------------------------------
// Snapshots (captured on the simulation thread; encoded on the writer thread)
// ---------------------------------------------------------------------------
struct Snapshot {
    double time = 0;
    SimStats stats;
    std::vector<Vec3> pos;
    std::vector<float> temp, phase, damage, speed, plastic, pressure, potential, current;
    std::vector<uint8_t> flags;
};

void capture(const Simulation& sim, bool electric, Snapshot& s) {
    const ParticleStore& st = sim.store();
    const int n = (int)st.size();
    s.time = sim.time();
    s.stats = sim.stats();
    s.pos.resize(n); s.temp.resize(n); s.phase.resize(n); s.damage.resize(n); s.speed.resize(n);
    s.plastic.resize(n); s.pressure.resize(n); s.flags.resize(n);
    s.potential.resize(electric ? n : 0);
    s.current.resize(electric ? n : 0);
    const bool continuum = sim.level() > 0;
    const auto& mc = sim.matConsts();
    parallelChunks(n, 8192, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            s.pos[i] = st.pos[i];
            s.temp[i] = st.temp[i];
            s.phase[i] = st.melt[i];
            s.speed[i] = length(st.vel[i]);
            s.flags[i] = st.flags[i];
            const int ref = continuum ? st.bCount[i] : st.coord0[i];
            s.damage[i] = ref > 0 ? clampf(1.f - float(st.intact[i]) / float(ref), 0.f, 1.f) : 0.f;
            s.plastic[i] = continuum ? st.epsP[i] : 0.f;
            float p = 0.f;
            if (continuum && st.bCount[i] > 0 && st.mat[i] < mc.size()) {
                // Same EOS as the solver: Murnaghan in compression, linear in tension, thermal strain removed.
                const Simulation::MatConst& c = mc[st.mat[i]];
                const float th = st.theta[i] - 3.f * c.alpha * (st.temp[i] - st.tRef[i]);
                if (th < 0.f) {
                    const float J = std::max(0.2f, 1.f + th);
                    p = c.K / c.Kp * (std::pow(J, -c.Kp) - 1.f);
                } else {
                    p = -c.K * th;
                }
            }
            s.pressure[i] = p;
            if (electric) { s.potential[i] = st.potential[i]; s.current[i] = st.currentDensity[i]; }
        }
    });
}

#ifdef ARMOR_REPLAY_DEBUG
std::function<void(const Snapshot&, int)> g_snapshotHook; // test hook: sees every snapshot before encoding
#endif

// ---------------------------------------------------------------------------
// Encoder / decoder
// ---------------------------------------------------------------------------
struct Box { float lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0}; };

inline uint16_t posCode(float p, float lo, float hi) {
    const float ext = hi - lo;
    if (!(ext > 0.f)) return 0;
    return uint16_t(clampf(std::round((p - lo) * (65535.f / ext)), 0.f, 65535.f));
}
inline float posValue(uint16_t c, float lo, float hi) { return lo + (hi - lo) * (float(c) / 65535.f); }
inline bool insideBox(const Vec3& p, const Box& b) {
    for (int a = 0; a < 3; ++a) {
        const float tol = 0.5f * (b.hi[a] - b.lo[a]) / 65535.f;
        if (!(p[a] >= b.lo[a] - tol && p[a] <= b.hi[a] + tol)) return false;
    }
    return true;
}

// Robust per-axis box: the full range unless a few outliers stretch it far beyond
// the 0.5%..99.5% quantile range, in which case the outliers become exceptions.
Box robustBox(const Vec3* pos, const uint32_t* idx, size_t m, float minExtent, std::vector<float>& scratch) {
    Box b;
    if (m == 0) return b;
    scratch.resize(m);
    for (int a = 0; a < 3; ++a) {
        float mn = 1e30f, mx = -1e30f;
        for (size_t k = 0; k < m; ++k) {
            const float v = pos[idx[k]][a];
            scratch[k] = v;
            mn = std::min(mn, v);
            mx = std::max(mx, v);
        }
        float lo = mn, hi = mx;
        if (m >= 64) {
            const size_t ql = m / 200, qh = m - 1 - m / 200;
            std::nth_element(scratch.begin(), scratch.begin() + ql, scratch.end());
            const float qlo = scratch[ql];
            std::nth_element(scratch.begin() + ql, scratch.begin() + qh, scratch.end());
            const float qhi = scratch[qh];
            const float qext = qhi - qlo;
            if (mx - mn > std::max(4.f * qext, minExtent)) {
                const float margin = std::max(0.25f * qext, 0.5f * minExtent);
                lo = std::max(mn, qlo - margin);
                hi = std::min(mx, qhi + margin);
            }
        }
        b.lo[a] = lo;
        b.hi[a] = hi;
    }
    return b;
}

// Encodes the channels of the particles in `idx` (ascending). Positions use boxes
// per particle block computed over these particles only.
struct ChannelCodes {
    std::vector<uint16_t> px, py, pz, temp, speed, plastic, pressure, potential, current;
    std::vector<uint8_t> phase, damage, flags, exception;
};

struct Encoder {
    uint32_t n = 0;
    bool electric = false;
    float minExtent = 1e-6f;
    // keyframe state (for change detection)
    int keyIndex = -1, sinceKey = 0;
    std::vector<Box> keyBox;          // per particle block
    std::vector<uint8_t> keyHasBox;
    ChannelCodes key;                 // per particle
    std::vector<Vec3> keyExceptionPos;// raw positions of keyframe exceptions (others unused)
    float keyScale[5] = {1, 1, 1, 1, 1}; // speed, plastic, pressure, potential, current
    // scratch
    std::vector<uint32_t> all, changed;
    std::vector<uint8_t> mask;
    std::vector<float> scratch;
    ChannelCodes tmp;

    void init(uint32_t count, bool elec, float sceneExtent) {
        n = count;
        electric = elec;
        minExtent = std::max(1e-12f, 1e-3f * sceneExtent);
        all.resize(n);
        for (uint32_t i = 0; i < n; ++i) all[i] = i;
    }

    // Writes the channel section for list `idx`; fills `codes` (indexed by list position).
    void encodeList(ByteWriter& w, const Snapshot& s, const std::vector<uint32_t>& idx, ChannelCodes& codes,
                    std::vector<Box>* boxesOut, std::vector<uint8_t>* hasBoxOut, float scalesOut[5]) {
        const size_t m = idx.size();
        auto rs = [&](auto& v) { v.resize(m); };
        rs(codes.px); rs(codes.py); rs(codes.pz); rs(codes.temp); rs(codes.speed); rs(codes.plastic); rs(codes.pressure);
        rs(codes.phase); rs(codes.damage); rs(codes.flags); rs(codes.exception);
        codes.potential.resize(electric ? m : 0);
        codes.current.resize(electric ? m : 0);

        // ---- positions: boxes per particle block over the listed live particles ----
        const uint32_t nBlocks = (n + kBlock - 1) / kBlock;
        if (boxesOut) { boxesOut->assign(nBlocks, Box{}); hasBoxOut->assign(nBlocks, 0); }
        std::vector<uint32_t> live;
        struct BlockRec { uint32_t block; Box box; };
        std::vector<BlockRec> blocks;
        std::vector<std::pair<uint32_t, Vec3>> exceptions;
        size_t k = 0;
        while (k < m) {
            const uint32_t blk = idx[k] / kBlock;
            size_t e = k;
            live.clear();
            while (e < m && idx[e] / kBlock == blk) {
                if (!(s.flags[idx[e]] & PF_DEAD)) live.push_back(idx[e]);
                ++e;
            }
            Box box = robustBox(s.pos.data(), live.data(), live.size(), minExtent, scratch);
            if (live.empty()) { // all dead: any box; positions of dead particles are unspecified
                const Vec3& p = s.pos[idx[k]];
                for (int a = 0; a < 3; ++a) box.lo[a] = box.hi[a] = isBad(p[a]) ? 0.f : p[a];
            }
            blocks.push_back({blk, box});
            if (boxesOut) { (*boxesOut)[blk] = box; (*hasBoxOut)[blk] = 1; }
            for (size_t q = k; q < e; ++q) {
                const uint32_t i = idx[q];
                const Vec3 p = s.pos[i];
                const bool dead = (s.flags[i] & PF_DEAD) != 0;
                const bool exc = !dead && !insideBox(p, box);
                codes.exception[q] = exc ? 1 : 0;
                codes.px[q] = exc ? 0 : posCode(isBad(p.x) ? box.lo[0] : p.x, box.lo[0], box.hi[0]);
                codes.py[q] = exc ? 0 : posCode(isBad(p.y) ? box.lo[1] : p.y, box.lo[1], box.hi[1]);
                codes.pz[q] = exc ? 0 : posCode(isBad(p.z) ? box.lo[2] : p.z, box.lo[2], box.hi[2]);
                if (exc) exceptions.push_back({uint32_t(q), p});
            }
            k = e;
        }
        w.put(uint32_t(blocks.size()));
        for (const BlockRec& b : blocks) {
            w.put(b.block);
            for (int a = 0; a < 3; ++a) w.put(b.box.lo[a]);
            for (int a = 0; a < 3; ++a) w.put(b.box.hi[a]);
        }
        putU16(w, codes.px.data(), m, true);
        putU16(w, codes.py.data(), m, true);
        putU16(w, codes.pz.data(), m, true);
        w.put(uint32_t(exceptions.size()));
        for (const auto& ex : exceptions) { w.put(ex.first); w.vec3(ex.second); }

        // ---- scalar channels ----
        for (size_t q = 0; q < m; ++q) {
            const uint32_t i = idx[q];
            codes.temp[q] = tempCode(s.temp[i]);
            codes.phase[q] = phaseCode(s.phase[i]);
            codes.damage[q] = damageCode(s.damage[i]);
            codes.flags[q] = s.flags[i];
        }
        putU16(w, codes.temp.data(), m, true);
        putU8(w, codes.phase.data(), m);
        putU8(w, codes.damage.data(), m);
        putU8(w, codes.flags.data(), m);
        const std::vector<float>* src[5] = {&s.speed, &s.plastic, &s.pressure, &s.potential, &s.current};
        std::vector<uint16_t>* dst[5] = {&codes.speed, &codes.plastic, &codes.pressure, &codes.potential, &codes.current};
        const int channels = electric ? 5 : 3;
        for (int c = 0; c < channels; ++c) {
            const float scale = halfScale(src[c]->data(), idx.data(), m);
            const float inv = 1.f / scale;
            for (size_t q = 0; q < m; ++q) (*dst[c])[q] = halfCode((*src[c])[idx[q]], inv);
            w.put(scale);
            putU16(w, dst[c]->data(), m, false);
            if (scalesOut) scalesOut[c] = scale;
        }
    }

    // Does particle i's quantised state differ from the keyframe's?
    bool changedFromKey(const Snapshot& s, uint32_t i) const {
        const uint8_t f = s.flags[i];
        if (f != key.flags[i]) return true;
        if (f & PF_DEAD) return false; // both dead: nothing visible changes
        if (key.exception[i]) {
            const Vec3& a = s.pos[i];
            const Vec3& b = keyExceptionPos[i];
            if (a.x != b.x || a.y != b.y || a.z != b.z) return true;
        } else {
            const uint32_t blk = i / kBlock;
            const Box& box = keyBox[blk];
            const Vec3 p = s.pos[i];
            if (!insideBox(p, box)) return true;
            if (posCode(p.x, box.lo[0], box.hi[0]) != key.px[i] || posCode(p.y, box.lo[1], box.hi[1]) != key.py[i] ||
                posCode(p.z, box.lo[2], box.hi[2]) != key.pz[i])
                return true;
        }
        if (tempCode(s.temp[i]) != key.temp[i] || phaseCode(s.phase[i]) != key.phase[i] ||
            damageCode(s.damage[i]) != key.damage[i])
            return true;
        if (halfCode(s.speed[i], 1.f / keyScale[0]) != key.speed[i]) return true;
        if (halfCode(s.plastic[i], 1.f / keyScale[1]) != key.plastic[i]) return true;
        if (halfCode(s.pressure[i], 1.f / keyScale[2]) != key.pressure[i]) return true;
        if (electric) {
            if (halfCode(s.potential[i], 1.f / keyScale[3]) != key.potential[i]) return true;
            if (halfCode(s.current[i], 1.f / keyScale[4]) != key.current[i]) return true;
        }
        return false;
    }

    // Particle i is alive and no longer representable in its keyframe's position box.
    bool leftKeyBox(const Snapshot& s, uint32_t i) const {
        if (s.flags[i] & PF_DEAD) return false;
        return key.exception[i] || !insideBox(s.pos[i], keyBox[i / kBlock]);
    }

    // Delta frame: changed particles only, as code differences against the keyframe's
    // quantisers (boxes, scales). Moving-but-coherent material yields tiny, highly
    // compressible differences; particles that left the keyframe box are exceptions.
    void encodeDelta(ByteWriter& w, const Snapshot& s) {
        const size_t m = changed.size();
        auto rs = [&](auto& v) { v.resize(m); };
        rs(tmp.px); rs(tmp.py); rs(tmp.pz); rs(tmp.temp); rs(tmp.phase); rs(tmp.damage); rs(tmp.flags);
        std::vector<std::pair<uint32_t, Vec3>> exceptions;
        for (size_t q = 0; q < m; ++q) {
            const uint32_t i = changed[q];
            const Vec3 p = s.pos[i];
            if (leftKeyBox(s, i)) {
                tmp.px[q] = tmp.py[q] = tmp.pz[q] = 0;
                exceptions.push_back({uint32_t(q), p});
            } else if (s.flags[i] & PF_DEAD) {
                tmp.px[q] = tmp.py[q] = tmp.pz[q] = 0; // dead: keep the keyframe position
            } else {
                const Box& b = keyBox[i / kBlock];
                tmp.px[q] = uint16_t(posCode(p.x, b.lo[0], b.hi[0]) - key.px[i]);
                tmp.py[q] = uint16_t(posCode(p.y, b.lo[1], b.hi[1]) - key.py[i]);
                tmp.pz[q] = uint16_t(posCode(p.z, b.lo[2], b.hi[2]) - key.pz[i]);
            }
            tmp.temp[q] = uint16_t(tempCode(s.temp[i]) - key.temp[i]);
            tmp.phase[q] = uint8_t(phaseCode(s.phase[i]) - key.phase[i]);
            tmp.damage[q] = uint8_t(damageCode(s.damage[i]) - key.damage[i]);
            tmp.flags[q] = uint8_t(s.flags[i] - key.flags[i]);
        }
        putU16(w, tmp.px.data(), m, true);
        putU16(w, tmp.py.data(), m, true);
        putU16(w, tmp.pz.data(), m, true);
        w.put(uint32_t(exceptions.size()));
        for (const auto& ex : exceptions) { w.put(ex.first); w.vec3(ex.second); }
        putU16(w, tmp.temp.data(), m, true);
        putU8(w, tmp.phase.data(), m);
        putU8(w, tmp.damage.data(), m);
        putU8(w, tmp.flags.data(), m);
        const std::vector<float>* src[5] = {&s.speed, &s.plastic, &s.pressure, &s.potential, &s.current};
        const std::vector<uint16_t>* keyCodes[5] = {&key.speed, &key.plastic, &key.pressure, &key.potential, &key.current};
        const int channels = electric ? 5 : 3;
        std::vector<uint16_t>& codes = tmp.speed;
        codes.resize(m);
        for (int c = 0; c < channels; ++c) {
            float mx = 0.f;
            for (size_t q = 0; q < m; ++q) {
                const float a = std::fabs((*src[c])[changed[q]]);
                if (!isBad(a)) mx = std::max(mx, a);
            }
            const float inv = 1.f / keyScale[c];
            if (mx * inv < 60000.f) { // fits the keyframe scale: store differences of half codes
                w.put(uint8_t(0));
                for (size_t q = 0; q < m; ++q)
                    codes[q] = uint16_t(halfCode((*src[c])[changed[q]], inv) - (*keyCodes[c])[changed[q]]);
            } else {                  // outgrew it: own scale, absolute codes
                const float scale = halfScale(src[c]->data(), changed.data(), m);
                w.put(uint8_t(1));
                w.put(scale);
                for (size_t q = 0; q < m; ++q) codes[q] = halfCode((*src[c])[changed[q]], 1.f / scale);
            }
            putU16(w, codes.data(), m, false);
        }
    }

    // Encodes one frame; returns kind (0 key / 1 delta) and its keyframe index.
    void encode(const Snapshot& s, int frameIndex, ByteWriter& w, uint8_t& kind, uint32_t& keyOut) {
        w.b.clear();
        bool makeKey = keyIndex < 0 || sinceKey >= kMaxKeyInterval;
        if (!makeKey) {
            mask.assign((n + 7) / 8, 0);
            changed.clear();
            // Change detection is cheap, branchy and per particle: chunk it across threads.
            const int nChunks = int((n + 65535) / 65536);
            std::vector<std::vector<uint32_t>> parts(nChunks);
            std::vector<size_t> leavers(nChunks, 0);
#pragma omp parallel for schedule(dynamic, 1)
            for (int c = 0; c < nChunks; ++c) {
                const uint32_t b = uint32_t(c) * 65536u, e = std::min(n, b + 65536u);
                for (uint32_t i = b; i < e; ++i)
                    if (changedFromKey(s, i)) {
                        parts[c].push_back(i);
                        if (leftKeyBox(s, i)) ++leavers[c];
                    }
            }
            size_t left = 0;
            for (int c = 0; c < nChunks; ++c) {
                changed.insert(changed.end(), parts[c].begin(), parts[c].end());
                left += leavers[c];
            }
            if (double(left) > kKeyLeaveFraction * n) makeKey = true;
        }
        w.put(uint8_t(makeKey ? 0 : 1));
        w.put(uint8_t(electric));
        w.put(uint16_t(0));
        w.put(n);
        w.put(kBlock);
        if (makeKey) {
            encodeList(w, s, all, key, &keyBox, &keyHasBox, keyScale);
            keyExceptionPos.resize(n);
            for (uint32_t i = 0; i < n; ++i)
                if (key.exception[i]) keyExceptionPos[i] = s.pos[i];
            keyIndex = frameIndex;
            sinceKey = 1;
            kind = 0;
            keyOut = uint32_t(frameIndex);
            return;
        }
        w.put(uint32_t(keyIndex));
        for (uint32_t i : changed) mask[i >> 3] |= uint8_t(1u << (i & 7));
        w.bytes(mask.data(), mask.size());
        w.put(uint32_t(changed.size()));
        encodeDelta(w, s);
        ++sinceKey;
        kind = 1;
        keyOut = uint32_t(keyIndex);
    }
};

// Decoded keyframe plus its quantiser state (delta frames are relative to it).
struct KeyCache {
    int index = -1;
    bool electric = false;
    ReplayFrame frame;
    std::vector<Box> boxes;                 // per particle block
    std::vector<uint16_t> px, py, pz, temp; // per particle codes
    std::vector<uint8_t> phase, damage, flags, exception;
    std::vector<uint16_t> half[5];          // speed, plastic, pressure, potential, current
    float scale[5] = {1, 1, 1, 1, 1};
};

void sizeFrame(ReplayFrame& fr, uint32_t n, bool electric) {
    fr.pos.resize(n); fr.temp.resize(n); fr.phase.resize(n); fr.damage.resize(n); fr.speed.resize(n);
    fr.plasticStrain.resize(n); fr.pressure.resize(n); fr.flags.resize(n);
    fr.potential.resize(electric ? n : 0);
    fr.currentDensity.resize(electric ? n : 0);
}

bool decodeKey(ByteReader& r, uint32_t n, bool electric, KeyCache& k) {
    ReplayFrame& out = k.frame;
    sizeFrame(out, n, electric);
    k.electric = electric;
    const uint32_t nBlocks = (n + kBlock - 1) / kBlock;
    const uint32_t nb = r.get<uint32_t>();
    if (!r.ok || nb != nBlocks) return false;
    k.boxes.assign(nBlocks, Box{});
    for (uint32_t b = 0; b < nb; ++b) {
        if (r.get<uint32_t>() != b) return false;
        for (int a = 0; a < 3; ++a) k.boxes[b].lo[a] = r.get<float>();
        for (int a = 0; a < 3; ++a) k.boxes[b].hi[a] = r.get<float>();
    }
    k.px.resize(n); k.py.resize(n); k.pz.resize(n); k.temp.resize(n);
    k.phase.resize(n); k.damage.resize(n); k.flags.resize(n); k.exception.assign(n, 0);
    if (!getU16(r, k.px.data(), n, true) || !getU16(r, k.py.data(), n, true) || !getU16(r, k.pz.data(), n, true)) return false;
    for (uint32_t i = 0; i < n; ++i) {
        const Box& box = k.boxes[i / kBlock];
        out.pos[i] = Vec3(posValue(k.px[i], box.lo[0], box.hi[0]), posValue(k.py[i], box.lo[1], box.hi[1]),
                          posValue(k.pz[i], box.lo[2], box.hi[2]));
    }
    const uint32_t ne = r.get<uint32_t>();
    if (!r.ok || ne > n) return false;
    for (uint32_t e = 0; e < ne; ++e) {
        const uint32_t i = r.get<uint32_t>();
        const Vec3 p = r.vec3();
        if (!r.ok || i >= n) return false;
        out.pos[i] = p;
        k.exception[i] = 1;
    }
    if (!getU16(r, k.temp.data(), n, true) || !getU8(r, k.phase.data(), n) || !getU8(r, k.damage.data(), n) ||
        !getU8(r, k.flags.data(), n))
        return false;
    for (uint32_t i = 0; i < n; ++i) {
        out.temp[i] = tempValue(k.temp[i]);
        out.phase[i] = phaseValue(k.phase[i]);
        out.damage[i] = damageValue(k.damage[i]);
        out.flags[i] = k.flags[i];
    }
    std::vector<float>* dst[5] = {&out.speed, &out.plasticStrain, &out.pressure, &out.potential, &out.currentDensity};
    const int channels = electric ? 5 : 3;
    for (int c = 0; c < channels; ++c) {
        k.scale[c] = r.get<float>();
        k.half[c].resize(n);
        if (!getU16(r, k.half[c].data(), n, false)) return false;
        for (uint32_t i = 0; i < n; ++i) (*dst[c])[i] = halfToFloat(k.half[c][i]) * k.scale[c];
    }
    return r.ok;
}

// Applies a delta section (changed particles) on top of a copy of the keyframe.
bool decodeDelta(ByteReader& r, uint32_t n, bool electric, const std::vector<uint32_t>& changed, const KeyCache& k,
                 ReplayFrame& out) {
    if (electric != k.electric || k.px.size() != n) return false;
    const size_t m = changed.size();
    out = k.frame;
    std::vector<uint16_t> d[3], u16(m);
    std::vector<uint8_t> u8(m);
    for (int a = 0; a < 3; ++a) {
        d[a].resize(m);
        if (!getU16(r, d[a].data(), m, true)) return false;
    }
    for (size_t q = 0; q < m; ++q) {
        const uint32_t i = changed[q];
        if (k.exception[i]) continue; // keyframe exception: exact value, overwritten below if it moved
        const Box& box = k.boxes[i / kBlock];
        out.pos[i] = Vec3(posValue(uint16_t(k.px[i] + d[0][q]), box.lo[0], box.hi[0]),
                          posValue(uint16_t(k.py[i] + d[1][q]), box.lo[1], box.hi[1]),
                          posValue(uint16_t(k.pz[i] + d[2][q]), box.lo[2], box.hi[2]));
    }
    const uint32_t ne = r.get<uint32_t>();
    if (!r.ok || ne > m) return false;
    for (uint32_t e = 0; e < ne; ++e) {
        const uint32_t q = r.get<uint32_t>();
        const Vec3 p = r.vec3();
        if (!r.ok || q >= m) return false;
        out.pos[changed[q]] = p;
    }
    if (!getU16(r, u16.data(), m, true)) return false;
    for (size_t q = 0; q < m; ++q) out.temp[changed[q]] = tempValue(uint16_t(k.temp[changed[q]] + u16[q]));
    if (!getU8(r, u8.data(), m)) return false;
    for (size_t q = 0; q < m; ++q) out.phase[changed[q]] = phaseValue(uint8_t(k.phase[changed[q]] + u8[q]));
    if (!getU8(r, u8.data(), m)) return false;
    for (size_t q = 0; q < m; ++q) out.damage[changed[q]] = damageValue(uint8_t(k.damage[changed[q]] + u8[q]));
    if (!getU8(r, u8.data(), m)) return false;
    for (size_t q = 0; q < m; ++q) out.flags[changed[q]] = uint8_t(k.flags[changed[q]] + u8[q]);
    std::vector<float>* dst[5] = {&out.speed, &out.plasticStrain, &out.pressure, &out.potential, &out.currentDensity};
    const int channels = electric ? 5 : 3;
    for (int c = 0; c < channels; ++c) {
        const uint8_t mode = r.get<uint8_t>();
        const float scale = mode == 1 ? r.get<float>() : k.scale[c];
        if (!r.ok || mode > 1 || !getU16(r, u16.data(), m, false)) return false;
        std::vector<float>& dv = *dst[c];
        for (size_t q = 0; q < m; ++q) {
            const uint32_t i = changed[q];
            const uint16_t code = mode == 0 ? uint16_t(k.half[c][i] + u16[q]) : u16[q];
            dv[i] = halfToFloat(code) * scale;
        }
    }
    return r.ok;
}

// SimStats is stored field by field as float64 values in this fixed order (append
// new fields at the end only): files written with fewer fields read with the
// rest defaulted, and newer files' extra fields are ignored by older readers.
template <class F>
void visitStats(SimStats& s, F&& f) {
    f(s.time); f(s.dt); f(s.steps);
    f(s.particles); f(s.awake); f(s.dead); f(s.molten); f(s.projectileParticles);
    f(s.bonds); f(s.brokenBonds);
    f(s.maxTemp); f(s.maxTempProjectile); f(s.maxTempTarget);
    f(s.penetration); f(s.projectileVelocity); f(s.projectileMassFraction);
    f(s.perforated); f(s.behindArmorDebris);
    f(s.kineticEnergy); f(s.heatEnergy); f(s.projectileKE);
    f(s.detonated); f(s.settling); f(s.stepMs);
    f(s.elasticEnergy); f(s.plasticHeat); f(s.viscousHeat); f(s.contactHeat); f(s.frictionHeat);
    f(s.conductionNet); f(s.thermalWork); f(s.radiated); f(s.initialEnergy);
}

uint32_t statsFieldCount() {
    SimStats s;
    uint32_t k = 0;
    visitStats(s, [&](auto&) { ++k; });
    return k;
}

void writeStatsBytes(ByteWriter& w, const SimStats& stats) {
    SimStats s = stats;
    visitStats(s, [&](auto& v) { w.put(double(v)); });
}

SimStats statsFromBytes(const uint8_t* p, uint32_t size) {
    SimStats s;
    if (!p) return s;
    ByteReader r{p, size};
    const uint32_t count = size / 8;
    uint32_t k = 0;
    visitStats(s, [&](auto& v) {
        if (k++ >= count) return;
        const double d = r.get<double>();
        v = static_cast<std::decay_t<decltype(v)>>(d);
    });
    return s;
}

struct IndexEntry {
    uint64_t offset = 0;
    double time = 0;
    uint32_t kind = 0, key = 0;
    SimStats stats;
};

} // namespace

// ===========================================================================
// ReplayWriter
// ===========================================================================
struct ReplayWriter::Impl {
    std::FILE* f = nullptr;
    std::string path;
    uint32_t n = 0;
    bool electric = false;
    bool open = false;
    std::atomic<uint64_t> bytes{0};
    std::atomic<int> written{0};
    int submitted = 0;
    // pipeline
    std::thread th;
    std::mutex m;
    std::condition_variable cv;
    std::deque<std::unique_ptr<Snapshot>> queue, pool;
    bool stop = false;
    bool failed = false;
    std::string asyncError;
    // encoder (writer thread only)
    Encoder enc;
    Compressor comp;
    std::vector<IndexEntry> index;

    bool writeRaw(const void* p, size_t k, std::string& err) {
        if (k && std::fwrite(p, 1, k, f) != k) { err = ioError("Write failed for", path, errno); return false; }
        bytes += k;
        return true;
    }

    void fail(const std::string& e) {
        std::lock_guard<std::mutex> lock(m);
        if (!failed) { failed = true; asyncError = e; }
        cv.notify_all();
    }

    void threadMain() {
        ByteWriter raw, block;
        std::vector<uint8_t> packed;
        for (;;) {
            std::unique_ptr<Snapshot> s;
            {
                std::unique_lock<std::mutex> lock(m);
                cv.wait(lock, [&] { return stop || !queue.empty(); });
                if (queue.empty()) return;
                s = std::move(queue.front());
                queue.pop_front();
            }
            cv.notify_all();
            bool ok;
            {
                std::lock_guard<std::mutex> lock(m);
                ok = !failed;
            }
            if (ok) {
                const int frameIndex = written.load();
#ifdef ARMOR_REPLAY_DEBUG
                if (g_snapshotHook) g_snapshotHook(*s, frameIndex);
#endif
                uint8_t kind = 0;
                uint32_t keyIdx = 0;
                auto t0 = std::chrono::steady_clock::now();
                enc.encode(*s, frameIndex, raw, kind, keyIdx);
                g_encodeNs += nsSince(t0);
                if (kind == 0) ++g_keyframes;
                g_rawBytes += raw.b.size();
                t0 = std::chrono::steady_clock::now();
                const bool packedOk = comp.run(kFrameCodec, raw.b, packed);
                g_compressNs += nsSince(t0);
                if (!packedOk) { fail("Compression failed (Windows Compression API)"); }
                else {
                    block.b.clear();
                    ByteWriter statsBytes;
                    writeStatsBytes(statsBytes, s->stats);
                    const uint32_t statsSize = uint32_t(statsBytes.b.size());
                    block.put(kFrameMagic);
                    block.put(uint32_t(frameIndex));
                    block.put(s->time);
                    block.put(kind);
                    block.put(uint8_t(kFrameCodec));
                    block.put(uint16_t(0));
                    block.put(keyIdx);
                    block.put(uint32_t(raw.b.size()));
                    block.put(uint32_t(packed.size()));
                    block.put(statsSize);
                    const uint32_t sum = fnv1a(packed.data(), packed.size(), fnv1a(statsBytes.b.data(), statsSize));
                    block.put(sum);
                    block.bytes(statsBytes.b.data(), statsSize);
                    IndexEntry e;
                    e.offset = uint64_t(_ftelli64(f));
                    e.time = s->time;
                    e.kind = kind;
                    e.key = keyIdx;
                    e.stats = s->stats;
                    std::string err;
                    t0 = std::chrono::steady_clock::now();
                    const bool wrote = writeRaw(block.b.data(), block.b.size(), err) && writeRaw(packed.data(), packed.size(), err);
                    g_writeNs += nsSince(t0);
                    if (!wrote) fail(err);
                    else { index.push_back(e); ++written; }
                }
            }
            std::lock_guard<std::mutex> lock(m);
            pool.push_back(std::move(s));
        }
    }

    bool finishImpl(std::string& error) {
        if (!open) { error = "Replay writer is not open"; return false; }
        {
            std::lock_guard<std::mutex> lock(m);
            stop = true;
        }
        cv.notify_all();
        if (th.joinable()) th.join();
        open = false;
        bool ok = !failed;
        if (!ok) error = asyncError;
        // Index + footer (also after a failure, so the frames already written stay usable).
        ByteWriter w;
        const uint64_t indexOffset = uint64_t(_ftelli64(f));
        w.put(kIndexMagic);
        w.put(uint32_t(index.size()));
        for (const IndexEntry& e : index) {
            w.put(e.offset); w.put(e.time); w.put(e.kind); w.put(e.key);
            writeStatsBytes(w, e.stats);
        }
        w.put(indexOffset);
        w.put(uint32_t(index.size()));
        w.put(uint32_t(statsFieldCount() * 8));
        w.put(kVersion);
        w.put(kFooterMagic);
        std::string err;
        if (!writeRaw(w.b.data(), w.b.size(), err)) { if (ok) error = err; ok = false; }
        if (std::fflush(f) != 0) { if (ok) error = ioError("Flush failed for", path, errno); ok = false; }
        if (std::fclose(f) != 0) { if (ok) error = ioError("Close failed for", path, errno); ok = false; }
        f = nullptr;
        return ok;
    }

    ~Impl() {
        if (open) { std::string e; finishImpl(e); }
        if (f) std::fclose(f);
    }
};

ReplayWriter::ReplayWriter() : impl_(std::make_unique<Impl>()) {}
ReplayWriter::~ReplayWriter() = default;

bool ReplayWriter::begin(const std::string& path, const Simulation& sim, double duration, double frameInterval,
                         std::string& error) {
    Impl& I = *impl_;
    if (I.open) { error = "Replay writer already open"; return false; }
    const ParticleStore& st = sim.store();
    if (st.size() == 0) { error = "Nothing to record: the simulation has no particles"; return false; }
    if (st.size() > 0xFFFFFFFFull) { error = "Too many particles for a replay file"; return false; }

    ReplayHeader h;
    h.version = kVersion;
    {
        size_t a = path.find_last_of("/\\");
        std::string stem = a == std::string::npos ? path : path.substr(a + 1);
        const size_t dot = stem.find_last_of('.');
        h.sceneName = dot == std::string::npos ? stem : stem.substr(0, dot);
    }
    h.particles = uint32_t(st.size());
    h.level = sim.level();
    h.spacing = sim.spacing();
    h.groundY = sim.groundY();
    h.groundOn = sim.settings().groundPlane && sim.level() > 0;
    h.boundsMin = sim.boundsMin();
    h.boundsMax = sim.boundsMax();
    h.materials = sim.materials();
    h.mat = st.mat;
    h.part = st.part;
    h.radius = st.radius;
    h.initialFlags = st.flags;
    for (size_t i = 0; i < sim.partCount(); ++i) h.partNames.push_back(sim.partName(i));
    h.shot = sim.shot();
    h.duration = duration;
    h.frameInterval = frameInterval;
    ElectricSolver* el = const_cast<Simulation&>(sim).electric();
    h.hasElectric = el != nullptr && el->active();

    ByteWriter payload;
    writeHeader(payload, h);
    std::vector<uint8_t> packed;
    Compressor comp;
    if (!comp.run(kHeaderCodec, payload.b, packed)) { error = "Compression failed (Windows Compression API)"; return false; }

    I.f = openFile(path, L"wb");
    if (!I.f) { error = ioError("Cannot create replay file", path, errno); return false; }
    I.path = path;
    I.bytes = 0;
    I.written = 0;
    I.submitted = 0;
    I.index.clear();
    I.failed = false;
    I.stop = false;
    I.asyncError.clear();
    ByteWriter start;
    start.bytes(kFileMagic, 8);
    start.put(kVersion);
    start.put(uint32_t(kHeaderCodec));
    start.put(uint64_t(payload.b.size()));
    start.put(uint64_t(packed.size()));
    start.put(fnv1a(packed.data(), packed.size()));
    if (!I.writeRaw(start.b.data(), start.b.size(), error) || !I.writeRaw(packed.data(), packed.size(), error)) {
        std::fclose(I.f);
        I.f = nullptr;
        return false;
    }
    I.n = h.particles;
    I.electric = h.hasElectric;
    const Vec3 ext = h.boundsMax - h.boundsMin;
    I.enc = Encoder{};
    I.enc.init(I.n, I.electric, std::max({ext.x, ext.y, ext.z, 1e-12f}));
    I.open = true;
    I.th = std::thread([&I] { I.threadMain(); });
    return true;
}

bool ReplayWriter::addFrame(const Simulation& sim, std::string& error) {
    Impl& I = *impl_;
    if (!I.open) { error = "Replay writer is not open"; return false; }
    if (sim.store().size() != I.n) { error = "Particle count changed during recording"; return false; }
    std::unique_ptr<Snapshot> s;
    {
        std::unique_lock<std::mutex> lock(I.m);
        if (I.failed) { error = I.asyncError; return false; }
        // Bounded pipeline: wait until the encoder has room.
        I.cv.wait(lock, [&] { return I.failed || I.queue.size() < kQueueDepth; });
        if (I.failed) { error = I.asyncError; return false; }
        if (!I.pool.empty()) { s = std::move(I.pool.front()); I.pool.pop_front(); }
    }
    if (!s) s = std::make_unique<Snapshot>();
    capture(sim, I.electric, *s);
    {
        std::lock_guard<std::mutex> lock(I.m);
        I.queue.push_back(std::move(s));
    }
    I.cv.notify_all();
    ++I.submitted;
    return true;
}

bool ReplayWriter::finish(std::string& error) { return impl_->finishImpl(error); }
int ReplayWriter::framesWritten() const { return impl_->written.load(); }
uint64_t ReplayWriter::bytesWritten() const { return impl_->bytes.load(); }

// ===========================================================================
// ReplayReader
// ===========================================================================
struct ReplayReader::Impl {
    std::FILE* f = nullptr;
    std::string path;
    ReplayHeader header;
    std::vector<IndexEntry> index;
    uint32_t statsSize = 0;
    int64_t fileSize = 0;
    bool recovered = false;
    SimStats emptyStats;
    Decompressor dec;
    std::vector<uint8_t> comp;
    KeyCache key;                      // most recently decoded keyframe

    void closeFile() { if (f) std::fclose(f); f = nullptr; }

    bool readAt(int64_t off, void* dst, size_t k) {
        if (off < 0 || off + int64_t(k) > fileSize) return false;
        if (_fseeki64(f, off, SEEK_SET) != 0) return false;
        return std::fread(dst, 1, k, f) == k;
    }

    // Reads the fixed frame-block header at `off`.
    struct BlockHead {
        uint32_t magic, index; double time; uint8_t kind, codec; uint32_t key, rawSize, compSize, statsSize, checksum;
    };
    bool readBlockHead(int64_t off, BlockHead& b) {
        uint8_t buf[kFrameHeaderBytes];
        if (!readAt(off, buf, sizeof buf)) return false;
        ByteReader r{buf, sizeof buf};
        b.magic = r.get<uint32_t>(); b.index = r.get<uint32_t>(); b.time = r.get<double>();
        b.kind = r.get<uint8_t>(); b.codec = r.get<uint8_t>(); (void)r.get<uint16_t>();
        b.key = r.get<uint32_t>(); b.rawSize = r.get<uint32_t>(); b.compSize = r.get<uint32_t>();
        b.statsSize = r.get<uint32_t>(); b.checksum = r.get<uint32_t>();
        return r.ok && b.magic == kFrameMagic;
    }

    // Scans frame blocks from `off` (index missing or damaged); keeps verified frames.
    void scan(int64_t off) {
        index.clear();
        std::vector<uint8_t> payload;
        for (;;) {
            BlockHead b;
            if (!readBlockHead(off, b)) break;
            const int64_t statsOff = off + int64_t(kFrameHeaderBytes);
            const int64_t end = statsOff + int64_t(b.statsSize) + int64_t(b.compSize);
            if (b.index != index.size() || b.statsSize > 65536 || end > fileSize) break;
            if (b.kind == 1 && b.key >= index.size()) break;
            payload.resize(size_t(b.statsSize) + b.compSize);
            if (!readAt(statsOff, payload.data(), payload.size())) break;
            const uint32_t sum = fnv1a(payload.data() + b.statsSize, b.compSize, fnv1a(payload.data(), b.statsSize));
            if (sum != b.checksum) break;
            IndexEntry e;
            e.offset = uint64_t(off);
            e.time = b.time;
            e.kind = b.kind;
            e.key = b.key;
            e.stats = statsFromBytes(payload.data(), b.statsSize);
            index.push_back(e);
            off = end;
        }
        recovered = true;
    }

    bool decodeFrame(int i, ReplayFrame& out, std::string& error) {
        const IndexEntry& e = index[i];
        BlockHead b;
        if (!readBlockHead(int64_t(e.offset), b) || b.index != uint32_t(i)) { error = "Replay frame header is damaged"; return false; }
        if (b.statsSize > 65536) { error = "Replay frame header is damaged"; return false; }
        comp.resize(size_t(b.statsSize) + b.compSize);
        if (!readAt(int64_t(e.offset) + int64_t(kFrameHeaderBytes), comp.data(), comp.size())) {
            error = "Replay frame is truncated";
            return false;
        }
        if (fnv1a(comp.data() + b.statsSize, b.compSize, fnv1a(comp.data(), b.statsSize)) != b.checksum) {
            error = "Replay frame checksum mismatch (file damaged)";
            return false;
        }
        // Local buffer: decoding a delta frame decodes its keyframe recursively.
        std::vector<uint8_t> raw;
        if (!dec.run(b.codec, comp.data() + b.statsSize, b.compSize, raw, b.rawSize)) {
            error = "Replay frame failed to decompress";
            return false;
        }
        ByteReader r{raw.data(), raw.size()};
        const uint8_t kind = r.get<uint8_t>();
        const bool electric = r.get<uint8_t>() != 0;
        (void)r.get<uint16_t>();
        const uint32_t n = r.get<uint32_t>();
        const uint32_t block = r.get<uint32_t>();
        if (!r.ok || n != header.particles || block != kBlock) { error = "Replay frame does not match the header"; return false; }
        if (kind == 0) {
            if (!decodeKey(r, n, electric, key)) { key.index = -1; error = "Replay keyframe is corrupt"; return false; }
            key.index = i;
            key.frame.time = e.time;
            key.frame.stats = e.stats;
            if (&out != &key.frame) out = key.frame;
            return true;
        }
        const uint32_t keyIdx = r.get<uint32_t>();
        if (!r.ok || int(keyIdx) >= i || index[keyIdx].kind != 0) { error = "Replay delta frame has no keyframe"; return false; }
        if (key.index != int(keyIdx) && !decodeFrame(int(keyIdx), key.frame, error)) return false;
        const uint8_t* mask = r.take((n + 7) / 8);
        const uint32_t m = r.get<uint32_t>();
        if (!mask || !r.ok || m > n) { error = "Replay delta frame is corrupt"; return false; }
        std::vector<uint32_t> changed;
        changed.reserve(m);
        for (uint32_t k = 0; k < n; ++k)
            if (mask[k >> 3] & (1u << (k & 7))) changed.push_back(k);
        if (changed.size() != m || !decodeDelta(r, n, electric, changed, key, out)) {
            error = "Replay delta frame is corrupt";
            return false;
        }
        out.time = e.time;
        out.stats = e.stats;
        return true;
    }
};

ReplayReader::ReplayReader() : impl_(std::make_unique<Impl>()) {}
ReplayReader::~ReplayReader() { close(); }

bool ReplayReader::open(const std::string& path, std::string& error) {
    close();
    Impl& I = *impl_;
    I.f = openFile(path, L"rb");
    if (!I.f) { error = ioError("Cannot open replay file", path, errno); return false; }
    I.path = path;
    _fseeki64(I.f, 0, SEEK_END);
    I.fileSize = _ftelli64(I.f);
    uint8_t start[kStartBytes];
    if (!I.readAt(0, start, sizeof start) || std::memcmp(start, kFileMagic, 8) != 0) {
        error = "'" + path + "' is not an ArmorSim replay file";
        close();
        return false;
    }
    ByteReader sr{start, sizeof start, 8};
    const uint32_t version = sr.get<uint32_t>();
    const uint32_t codec = sr.get<uint32_t>();
    const uint64_t rawSize = sr.get<uint64_t>(), compSize = sr.get<uint64_t>();
    const uint32_t sum = sr.get<uint32_t>();
    if (version != kVersion) { error = "Unsupported replay version " + std::to_string(version); close(); return false; }
    if (int64_t(kStartBytes + compSize) > I.fileSize || rawSize > (uint64_t(1) << 34)) {
        error = "Replay header is truncated";
        close();
        return false;
    }
    std::vector<uint8_t> packed(compSize), payload;
    if (!I.readAt(int64_t(kStartBytes), packed.data(), packed.size()) || fnv1a(packed.data(), packed.size()) != sum ||
        !I.dec.run(codec, packed.data(), packed.size(), payload, size_t(rawSize))) {
        error = "Replay header is damaged";
        close();
        return false;
    }
    ByteReader hr{payload.data(), payload.size()};
    if (!readHeader(hr, I.header)) { error = "Replay header is damaged"; close(); return false; }
    const int64_t firstFrame = int64_t(kStartBytes + compSize);

    // Index via the footer; fall back to scanning when it is missing or inconsistent.
    bool indexOk = false;
    if (I.fileSize >= firstFrame + int64_t(kFooterBytes)) {
        uint8_t foot[kFooterBytes];
        if (I.readAt(I.fileSize - int64_t(kFooterBytes), foot, sizeof foot)) {
            ByteReader fr{foot, sizeof foot};
            const uint64_t indexOffset = fr.get<uint64_t>();
            const uint32_t count = fr.get<uint32_t>();
            const uint32_t statsSize = fr.get<uint32_t>();
            (void)fr.get<uint32_t>();
            const uint32_t magic = fr.get<uint32_t>();
            const uint64_t entryBytes = 8 + 8 + 4 + 4 + uint64_t(statsSize);
            if (magic == kFooterMagic && statsSize <= 65536 && int64_t(indexOffset) >= firstFrame &&
                int64_t(indexOffset + 8 + count * entryBytes + kFooterBytes) == I.fileSize) {
                std::vector<uint8_t> ib(size_t(8 + count * entryBytes));
                if (I.readAt(int64_t(indexOffset), ib.data(), ib.size())) {
                    ByteReader ir{ib.data(), ib.size()};
                    if (ir.get<uint32_t>() == kIndexMagic && ir.get<uint32_t>() == count) {
                        I.index.resize(count);
                        for (uint32_t k = 0; k < count && ir.ok; ++k) {
                            IndexEntry& e = I.index[k];
                            e.offset = ir.get<uint64_t>(); e.time = ir.get<double>();
                            e.kind = ir.get<uint32_t>(); e.key = ir.get<uint32_t>();
                            e.stats = statsFromBytes(ir.take(statsSize), statsSize);
                        }
                        indexOk = ir.ok;
                        I.statsSize = statsSize;
                    }
                }
            }
        }
    }
    if (!indexOk) I.scan(firstFrame);
    return true;
}

void ReplayReader::close() {
    Impl& I = *impl_;
    I.closeFile();
    I.index.clear();
    I.header = ReplayHeader{};
    I.key = KeyCache{};
    I.recovered = false;
    I.path.clear();
}

bool ReplayReader::isOpen() const { return impl_->f != nullptr; }
const ReplayHeader& ReplayReader::header() const { return impl_->header; }
int ReplayReader::frameCount() const { return (int)impl_->index.size(); }
double ReplayReader::frameTime(int i) const {
    return i >= 0 && i < frameCount() ? impl_->index[i].time : 0.0;
}
const SimStats& ReplayReader::frameStats(int i) const {
    return i >= 0 && i < frameCount() ? impl_->index[i].stats : impl_->emptyStats;
}
bool ReplayReader::readFrame(int i, ReplayFrame& out, std::string& error) {
    if (!isOpen()) { error = "No replay open"; return false; }
    if (i < 0 || i >= frameCount()) { error = "Frame index out of range"; return false; }
    return impl_->decodeFrame(i, out, error);
}
const std::string& ReplayReader::path() const { return impl_->path; }

// ===========================================================================
// PrecomputeJob
// ===========================================================================
struct PrecomputeJob::Impl {
    std::unique_ptr<Simulation> sim;
    Params params;
    std::thread worker;
    std::atomic<bool> cancelRequested{false}, runningFlag{false}, finishedFlag{false}, success{false};
    std::atomic<float> progress{0.f};
    std::atomic<double> simTime{0.0}, elapsed{0.0};
    std::atomic<int> frames{0};
    std::chrono::steady_clock::time_point startTime;
    mutable std::mutex mtx;
    std::string error;
    ReplayWriter writer;

    void setError(const std::string& e) {
        std::lock_guard<std::mutex> lock(mtx);
        if (error.empty()) error = e;
    }

    void run() {
        Simulation& s = *sim;
        const double t0 = s.time();
        const double duration = params.duration;
        const double interval = duration / params.frames;
        std::string err;
        bool ok = true;
        s.computeStats();
        s.recordHistory();
        if (!writer.addFrame(s, err)) { setError(err); ok = false; }
        else frames = 1;
        int k = 1;
        double lastT = 0;
        uint64_t stalled = 0;
        while (ok && k <= params.frames) {
            if (cancelRequested.load(std::memory_order_relaxed)) { setError("Cancelled"); ok = false; break; }
            s.step();
            const double t = s.time() - t0;
            if (!std::isfinite(t)) { setError("Simulation time became invalid"); ok = false; break; }
            if (t > lastT) { stalled = 0; lastT = t; }
            else if (++stalled > 100000) { setError("Simulation stalled (time step is zero)"); ok = false; break; }
            simTime = s.time();
            progress = float(std::min(1.0, t / duration));
            elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
            if (t >= k * interval * (1.0 - 1e-12)) {
                s.computeStats();
                s.recordHistory();
                if (!writer.addFrame(s, err)) { setError(err); ok = false; break; }
                ++frames;
                // A large step may cross several frame times; record once and move on.
                k = std::max(k + 1, int(std::floor(t / interval * (1.0 + 1e-12))) + 1);
            }
        }
        if (!writer.finish(err) && ok) { setError(err); ok = false; }
        frames = writer.framesWritten();
        elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
        if (ok) progress = 1.f;
        success = ok;
        runningFlag = false;
        finishedFlag = true;
    }
};

PrecomputeJob::PrecomputeJob() : impl_(std::make_unique<Impl>()) {}
PrecomputeJob::~PrecomputeJob() {
    cancel();
    if (impl_->worker.joinable()) impl_->worker.join();
}

bool PrecomputeJob::start(std::unique_ptr<Simulation> sim, const Params& params, std::string& error) {
    Impl& I = *impl_;
    if (I.runningFlag) { error = "A precompute job is already running"; return false; }
    if (I.worker.joinable()) I.worker.join();
    I.sim = std::move(sim);
    I.params = params;
    I.cancelRequested = false;
    I.success = false;
    I.finishedFlag = false;
    I.progress = 0.f;
    I.frames = 0;
    I.elapsed = 0.0;
    {
        std::lock_guard<std::mutex> lock(I.mtx);
        I.error.clear();
    }
    auto failNow = [&](const std::string& e) {
        error = e;
        I.setError(e);
        I.finishedFlag = true;
        return false;
    };
    if (!I.sim || I.sim->store().size() == 0) return failNow("No simulation to precompute");
    if (!(params.duration > 0.0) || !std::isfinite(params.duration)) return failNow("Duration must be positive");
    if (params.frames < 1) return failNow("At least one frame is required");
    if (params.path.empty()) return failNow("No replay file path given");
    I.simTime = I.sim->time();
    std::string err;
    if (!I.writer.begin(params.path, *I.sim, params.duration, params.duration / params.frames, err)) return failNow(err);
    I.startTime = std::chrono::steady_clock::now();
    I.runningFlag = true;
    I.worker = std::thread([&I] { I.run(); });
    return true;
}

void PrecomputeJob::cancel() { impl_->cancelRequested = true; }
bool PrecomputeJob::running() const { return impl_->runningFlag.load(); }
bool PrecomputeJob::finished() const { return impl_->finishedFlag.load(); }
bool PrecomputeJob::succeeded() const { return impl_->finishedFlag.load() && impl_->success.load(); }
float PrecomputeJob::progress() const { return impl_->progress.load(); }
double PrecomputeJob::simTime() const { return impl_->simTime.load(); }
double PrecomputeJob::elapsedSeconds() const {
    if (impl_->runningFlag) return std::chrono::duration<double>(std::chrono::steady_clock::now() - impl_->startTime).count();
    return impl_->elapsed.load();
}
double PrecomputeJob::etaSeconds() const {
    const float p = progress();
    if (!running() || p <= 0.f) return 0.0;
    return elapsedSeconds() * (1.0 - p) / p;
}
int PrecomputeJob::framesWritten() const { return impl_->frames.load(); }
std::string PrecomputeJob::error() const {
    std::lock_guard<std::mutex> lock(impl_->mtx);
    return impl_->error;
}
std::string PrecomputeJob::path() const { return impl_->params.path; }
std::unique_ptr<Simulation> PrecomputeJob::takeSimulation() {
    Impl& I = *impl_;
    if (I.runningFlag) return nullptr;
    if (I.worker.joinable()) I.worker.join();
    return std::move(I.sim);
}

} // namespace ap
