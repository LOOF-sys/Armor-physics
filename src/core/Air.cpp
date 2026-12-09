// Compressible-gas solver (see Air.h / AirGrid.h for the method summary).
#include "Air.h"
#include "AirGrid.h"
#include "Parallel.h"
#include "Simulation.h"
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace ap {

namespace {

constexpr float kRhoFloor = 1e-6f;   // kg/m^3
constexpr float kEFloor = 10.f;      // J/kg (~0.01 K)
constexpr uint64_t kNoHit = ~0ull;
constexpr size_t kMaxCellsAuto = 4000000;   // automatic cell size keeps the grid below this
constexpr size_t kMaxCellsHard = 16000000;  // explicit cell sizes are coarsened beyond this

inline void atomicAdd(float& x, float v) { std::atomic_ref<float>(x).fetch_add(v, std::memory_order_relaxed); }
inline void atomicMin64(uint64_t& x, uint64_t v) {
    std::atomic_ref<uint64_t> a(x);
    uint64_t o = a.load(std::memory_order_relaxed);
    while (v < o && !a.compare_exchange_weak(o, v, std::memory_order_relaxed)) {}
}
inline void atomicOr8(uint8_t& x, uint8_t v) { std::atomic_ref<uint8_t>(x).fetch_or(v, std::memory_order_relaxed); }

// Primitive state in the sweep frame (u normal, v / w tangential).
struct St {
    float r, u, v, w, p, Y, e, c, th; // th: thermal energy e - Y e_cold (>= 0 for a physical state)
};

inline bool okState(const St& s) {
    return s.r > kRhoFloor && s.th > 0.f && s.p > 0.f && !isBad(s.p) && !isBad(s.e) && !isBad(s.u);
}

inline St consToSt(float r, float mn, float m1, float m2, float E, float rY) {
    St s;
    s.r = r;
    const float ir = 1.f / r;
    s.u = mn * ir; s.v = m1 * ir; s.w = m2 * ir;
    s.Y = clampf(rY * ir, 0.f, 1.f);
    s.e = E * ir - 0.5f * (s.u * s.u + s.v * s.v + s.w * s.w);
    float c2 = 0.f;
    s.p = GasEos::pressure(r, s.e, s.Y, &c2, &s.th);
    s.c = std::sqrt(c2);
    return s;
}
inline void stToCons(const St& s, float U[6]) {
    U[0] = s.r; U[1] = s.r * s.u; U[2] = s.r * s.v; U[3] = s.r * s.w;
    U[4] = s.r * (s.e + 0.5f * (s.u * s.u + s.v * s.v + s.w * s.w));
    U[5] = s.r * s.Y;
}
inline void physFlux(const St& s, float F[6]) {
    const float m = s.r * s.u;
    const float E = s.r * (s.e + 0.5f * (s.u * s.u + s.v * s.v + s.w * s.w));
    F[0] = m; F[1] = m * s.u + s.p; F[2] = m * s.v; F[3] = m * s.w; F[4] = s.u * (E + s.p); F[5] = m * s.Y;
}

// HLLC with Einfeldt (HLLE) wave-speed bounds (Batten et al. 1997: positivity preserving).
inline void hllc(const St& L, const St& R, float F[6]) {
    const float sl = std::sqrt(L.r), sr = std::sqrt(R.r), isum = 1.f / (sl + sr);
    const float ub = (sl * L.u + sr * R.u) * isum;
    const float du = R.u - L.u;
    const float d2 = (sl * L.c * L.c + sr * R.c * R.c) * isum + 0.5f * sl * sr * isum * isum * du * du;
    const float db = std::sqrt(d2);
    const float SL = std::min(L.u - L.c, ub - db);
    const float SR = std::max(R.u + R.c, ub + db);
    if (SL >= 0.f) { physFlux(L, F); return; }
    if (SR <= 0.f) { physFlux(R, F); return; }
    const float dL = L.r * (SL - L.u), dR = R.r * (SR - R.u);
    const float Ss = (R.p - L.p + L.u * dL - R.u * dR) / (dL - dR);
    const St& K = Ss >= 0.f ? L : R;
    const float S = Ss >= 0.f ? SL : SR;
    physFlux(K, F);
    const float EK = K.r * (K.e + 0.5f * (K.u * K.u + K.v * K.v + K.w * K.w));
    const float fac = K.r * (S - K.u) / (S - Ss);
    const float Us[6] = {fac, fac * Ss, fac * K.v, fac * K.w,
                         fac * (EK / K.r + (Ss - K.u) * (Ss + K.p / (K.r * (S - K.u)))), fac * K.Y};
    const float Uk[6] = {K.r, K.r * K.u, K.r * K.v, K.r * K.w, EK, K.r * K.Y};
    for (int i = 0; i < 6; ++i) F[i] += S * (Us[i] - Uk[i]);
}

// Pressure on a piston (wall) moving at uw along n, gas moving at un along n (n points
// from the gas into the wall). Exact ideal-gas wall Riemann problem with the local
// effective gamma = rho c^2 / p (two-shock / rarefaction closed forms).
inline float wallPressure(const St& s, float un, float uw) {
    const float g = clampf(s.r * s.c * s.c / std::max(s.p, 1e-3f), 1.05f, 4.f);
    const float D = un - uw;
    if (D >= 0.f) {
        const float A = 2.f / ((g + 1.f) * s.r), B = (g - 1.f) / (g + 1.f) * s.p;
        return s.p + (D * D + D * std::sqrt(D * D + 4.f * A * (s.p + B))) / (2.f * A);
    }
    const float x = 1.f + 0.5f * (g - 1.f) * D / s.c;
    return x > 0.f ? s.p * std::pow(x, 2.f * g / (g - 1.f)) : 0.f;
}

inline float vanLeer(float a, float b) {
    const float ab = a * b;
    return ab > 0.f ? 2.f * ab / (a + b) : 0.f;
}
// Monotonised central (van Leer 1977): sharper than the harmonic limiter, still TVD.
inline float mcLimiter(float a, float b) {
    if (a * b <= 0.f) return 0.f;
    const float m = std::min(std::min(2.f * std::fabs(a), 2.f * std::fabs(b)), 0.5f * std::fabs(a + b));
    return a > 0.f ? m : -m;
}
inline float limitSlope(int kind, float a, float b) { return kind == 2 ? mcLimiter(a, b) : vanLeer(a, b); }

struct PencilWork {
    std::vector<St> W, L, R;
    std::vector<uint8_t> fl, wall;
    std::vector<float> uw0, uw1, pw0, pw1;
    std::vector<int> rec;
    std::vector<float> Fm, Fp, U;
    void ensure(int len) {
        const size_t n = size_t(len) + 2;
        if (W.size() >= n) return;
        W.resize(n); L.resize(n); R.resize(n);
        fl.resize(n); wall.resize(n);
        uw0.resize(n); uw1.resize(n); pw0.resize(n); pw1.resize(n); rec.resize(n);
        Fm.resize(6 * (n + 1)); Fp.resize(6 * (n + 1)); U.resize(6 * n);
    }
};

} // namespace

// ===========================================================================
// GasGrid
// ===========================================================================
void GasGrid::allocate(int nx_, int ny_, int nz_, float dx_, const Vec3& origin_, float pAmbient, float tAmbient) {
    nx = nx_; ny = ny_; nz = nz_;
    n = size_t(nx) * ny * nz;
    dx = dx_;
    origin = origin_;
    pAmb = pAmbient;
    tAmb = tAmbient;
    rhoAmb = pAmb / (GasEos::kRAir * tAmb);
    eAmb = GasEos::kCvAir * tAmb;
    const float Eamb = rhoAmb * eAmb;
    for (int v = 0; v < GV_COUNT; ++v) q[v].assign(n, 0.f);
    std::fill(q[GV_RHO].begin(), q[GV_RHO].end(), rhoAmb);
    std::fill(q[GV_E].begin(), q[GV_E].end(), Eamb);
    type.assign(n, CELL_FLUID);
    fblk.assign(n, 0);
    bx = (nx + kBrick - 1) / kBrick; by = (ny + kBrick - 1) / kBrick; bz = (nz + kBrick - 1) / kBrick;
    const size_t nb = size_t(bx) * by * bz;
    brickSlot.assign(nb, -1);
    brickActive.assign(nb, 0);
    brickRaw.assign(nb, 0);
    brickForce.assign(nb, 0);
    slots = 0;
    activityValid = false;
    led = Ledger{};
}

void GasGrid::setPrimitive(size_t c, float rho, const Vec3& u, float p, float Y) {
    const float e = GasEos::energy(rho, p, Y);
    q[GV_RHO][c] = rho;
    q[GV_MX][c] = rho * u.x; q[GV_MY][c] = rho * u.y; q[GV_MZ][c] = rho * u.z;
    q[GV_E][c] = rho * (e + 0.5f * length2(u));
    q[GV_RY][c] = rho * Y;
    activityValid = false;
}

void GasGrid::primitive(size_t c, float& rho, Vec3& u, float& p, float& Y) const {
    rho = q[GV_RHO][c];
    if (rho <= 0.f) { u = Vec3(); p = 0.f; Y = 0.f; return; }
    const St s = consToSt(rho, q[GV_MX][c], q[GV_MY][c], q[GV_MZ][c], q[GV_E][c], q[GV_RY][c]);
    u = Vec3(s.u, s.v, s.w);
    p = s.p;
    Y = s.Y;
}

float GasGrid::pressureAt(size_t c) const {
    const float r = q[GV_RHO][c];
    if (r <= 0.f) return 0.f;
    const St s = consToSt(r, q[GV_MX][c], q[GV_MY][c], q[GV_MZ][c], q[GV_E][c], q[GV_RY][c]);
    return s.p;
}

void GasGrid::setAllActive() {
    std::fill(brickActive.begin(), brickActive.end(), uint8_t(1));
    std::fill(brickRaw.begin(), brickRaw.end(), uint8_t(1));
}

void GasGrid::updateActivity(bool all) {
    const int nb = bx * by * bz;
    if (!useActivity) { setAllActive(); return; }
    if (!activityValid) all = true;
    const float rTol = activityTol * rhoAmb, ETol = activityTol * rhoAmb * eAmb;
    const float m2Tol = 1e-6f * rhoAmb * rhoAmb; // (1 mm/s)^2
    const float yTol = 1e-7f * rhoAmb;
    const float Eamb = rhoAmb * eAmb;
    parallelChunks(nb, 64, [&](int b0, int b1, int) {
        for (int b = b0; b < b1; ++b) {
            if (!all && !brickActive[b] && !brickForce[b]) { brickRaw[b] = 0; continue; }
            uint8_t raw = brickForce[b];
            brickForce[b] = 0;
            if (!raw) {
                const int bi = b % bx, bj = (b / bx) % by, bk = b / (bx * by);
                const int i0 = bi * kBrick, j0 = bj * kBrick, k0 = bk * kBrick;
                const int i1 = std::min(nx, i0 + kBrick), j1 = std::min(ny, j0 + kBrick), k1 = std::min(nz, k0 + kBrick);
                for (int k = k0; k < k1 && !raw; ++k)
                    for (int j = j0; j < j1 && !raw; ++j) {
                        const size_t base = index(0, j, k);
                        for (int i = i0; i < i1; ++i) {
                            const size_t c = base + i;
                            const uint8_t t = type[c];
                            if (t == CELL_VOID) { raw = 1; break; }
                            if (t != CELL_FLUID) continue;
                            const float mx_ = q[GV_MX][c], my_ = q[GV_MY][c], mz_ = q[GV_MZ][c];
                            if (std::fabs(q[GV_RHO][c] - rhoAmb) > rTol || std::fabs(q[GV_E][c] - Eamb) > ETol ||
                                mx_ * mx_ + my_ * my_ + mz_ * mz_ > m2Tol || q[GV_RY][c] > yTol) {
                                raw = 1;
                                break;
                            }
                        }
                    }
            }
            brickRaw[b] = raw;
        }
    });
    parallelChunks(nb, 256, [&](int b0, int b1, int) {
        for (int b = b0; b < b1; ++b) {
            const int bi = b % bx, bj = (b / bx) % by, bk = b / (bx * by);
            uint8_t a = 0;
            for (int dk = -1; dk <= 1 && !a; ++dk) {
                const int k = bk + dk;
                if (k < 0 || k >= bz) continue;
                for (int dj = -1; dj <= 1 && !a; ++dj) {
                    const int j = bj + dj;
                    if (j < 0 || j >= by) continue;
                    for (int di = -1; di <= 1; ++di) {
                        const int i = bi + di;
                        if (i < 0 || i >= bx) continue;
                        if (brickRaw[i + bx * (j + by * k)]) { a = 1; break; }
                    }
                }
            }
            brickActive[b] = a;
        }
    });
    activityValid = true;
}

float GasGrid::maxWaveSpeed() const {
    const int nb = bx * by * bz;
    std::vector<float> part(size_t(maxThreads()) + 1, 0.f);
    const float cAmb = std::sqrt(GasEos::kGammaAir * pAmb / rhoAmb);
    parallelChunks(nb, 64, [&](int b0, int b1, int t) {
        float m = cAmb;
        for (int b = b0; b < b1; ++b) {
            if (useActivity && !brickActive[b]) continue;
            const int bi = b % bx, bj = (b / bx) % by, bk = b / (bx * by);
            const int i0 = bi * kBrick, j0 = bj * kBrick, k0 = bk * kBrick;
            const int i1 = std::min(nx, i0 + kBrick), j1 = std::min(ny, j0 + kBrick), k1 = std::min(nz, k0 + kBrick);
            for (int k = k0; k < k1; ++k)
                for (int j = j0; j < j1; ++j) {
                    const size_t base = index(0, j, k);
                    for (int i = i0; i < i1; ++i) {
                        const size_t c = base + i;
                        if (type[c] != CELL_FLUID) continue;
                        const St s = consToSt(q[GV_RHO][c], q[GV_MX][c], q[GV_MY][c], q[GV_MZ][c], q[GV_E][c], q[GV_RY][c]);
                        const float um = std::max(std::fabs(s.u), std::max(std::fabs(s.v), std::fabs(s.w)));
                        if (!isBad(s.c)) m = std::max(m, um + s.c);
                    }
                }
        }
        part[t] = std::max(part[t], m);
    });
    float m = cAmb;
    for (float v : part) m = std::max(m, v);
    return m;
}

int GasGrid::advance(double dt, float cfl, float extraSpeed) {
    double remaining = dt;
    int count = 0;
    while (remaining > 1e-15) {
        updateActivity(false);
        const float smax = maxWaveSpeed() + extraSpeed;
        double sub = std::min(remaining, double(cfl) * dx / smax);
        if (remaining - sub < 0.1 * sub && remaining <= 1.1 * double(cfl) * dx / smax) sub = remaining;
        if ((substepCount & 1) == 0) { sweep(0, float(sub)); sweep(1, float(sub)); sweep(2, float(sub)); }
        else { sweep(2, float(sub)); sweep(1, float(sub)); sweep(0, float(sub)); }
        ++substepCount;
        ++count;
        remaining -= sub;
        if (count > 100000) break;
    }
    return count;
}

void GasGrid::totals(double& mass, double mom[3], double& energy, double& prodMass) const {
    const int chunks = int((n + 65535) / 65536);
    std::vector<double> acc(size_t(chunks) * 6, 0.0);
    parallelChunks(chunks, 1, [&](int c0, int c1, int) {
        for (int ch = c0; ch < c1; ++ch) {
            const size_t a = size_t(ch) * 65536, b = std::min(n, a + 65536);
            double s[6] = {0, 0, 0, 0, 0, 0};
            for (size_t c = a; c < b; ++c) {
                s[0] += q[GV_RHO][c]; s[1] += q[GV_MX][c]; s[2] += q[GV_MY][c]; s[3] += q[GV_MZ][c];
                s[4] += q[GV_E][c]; s[5] += q[GV_RY][c];
            }
            for (int v = 0; v < 6; ++v) acc[size_t(ch) * 6 + v] = s[v];
        }
    });
    double s[6] = {0, 0, 0, 0, 0, 0};
    for (int ch = 0; ch < chunks; ++ch)
        for (int v = 0; v < 6; ++v) s[v] += acc[size_t(ch) * 6 + v];
    const double V = double(dx) * dx * dx;
    mass = s[0] * V; mom[0] = s[1] * V; mom[1] = s[2] * V; mom[2] = s[3] * V; energy = s[4] * V; prodMass = s[5] * V;
}

void GasGrid::sweep(int d, float dt) {
    const int len = d == 0 ? nx : (d == 1 ? ny : nz);
    const int n1 = d == 0 ? ny : nx;       // transverse counts (n1 fastest)
    const int n2 = d == 2 ? ny : nz;
    const size_t stride = d == 0 ? 1 : (d == 1 ? size_t(nx) : size_t(nx) * ny);
    const int dn = 1 + d, d1 = 1 + (d + 1) % 3, d2 = 1 + (d + 2) % 3; // momentum components: normal, t1, t2
    const float A = dx * dx;
    const bool reflect = (reflectLow >> d) & 1;
    const int nbd = d == 0 ? bx : (d == 1 ? by : bz);
    const int nThreads = maxThreads() + 1;
    std::vector<Ledger> tl(static_cast<size_t>(nThreads));
    const float* qr = q[GV_RHO].data();
    float* Q[6] = {q[0].data(), q[1].data(), q[2].data(), q[3].data(), q[4].data(), q[5].data()};
    const int perm[6] = {0, dn, d1, d2, 4, 5};

    parallelChunks(n1 * n2, 16, [&](int b, int e, int t) {
        thread_local PencilWork w;
        w.ensure(len);
        Ledger& led_ = tl[size_t(t)];
        for (int pIdx = b; pIdx < e; ++pIdx) {
            const int a1 = pIdx % n1, a2 = pIdx / n1;
            int ci, cj, ck;
            if (d == 0) { ci = 0; cj = a1; ck = a2; }
            else if (d == 1) { ci = a1; cj = 0; ck = a2; }
            else { ci = a1; cj = a2; ck = 0; }
            const size_t base = index(ci, cj, ck);
            // ---- active range along the pencil ----
            int lo = 0, hi = len;
            if (useActivity) {
                const int tb1 = (d == 0 ? cj : ci) / kBrick, tb2 = (d == 2 ? cj : ck) / kBrick;
                int first = -1, last = -1;
                for (int bb = 0; bb < nbd; ++bb) {
                    int bi, bj, bk;
                    if (d == 0) { bi = bb; bj = tb1; bk = tb2; }
                    else if (d == 1) { bi = tb1; bj = bb; bk = tb2; }
                    else { bi = tb1; bj = tb2; bk = bb; }
                    if (brickActive[bi + bx * (bj + by * bk)]) { if (first < 0) first = bb; last = bb; }
                }
                if (first < 0) continue;
                lo = first * kBrick;
                hi = std::min(len, (last + 1) * kBrick);
            }
            const int g0 = std::max(0, lo - 2), g1 = std::min(len, hi + 2);
            // The substep dt was chosen from the state before this sweep; earlier sweeps of the
            // same substep (or a fresh detonation) can make this pencil faster, so it sub-cycles
            // on its own CFL when needed and halves its step before resorting to floors.
            double remaining = dt;
            int halvings = 0, guard = 0;
            while (remaining > 0.0 && guard++ < 512) {
            // ---- gather ----
            for (int tt = g0; tt < g1; ++tt) {
                const size_t c = base + size_t(tt) * stride;
                const bool f = type[c] == CELL_FLUID;
                w.fl[tt] = f;
                if (f) w.W[tt] = consToSt(qr[c], Q[dn][c], Q[d1][c], Q[d2][c], Q[4][c], Q[5][c]);
            }
            for (int tt = g0; tt < g1 - 1; ++tt) {
                const size_t c = base + size_t(tt) * stride;
                const bool wl = !w.fl[tt] || !w.fl[tt + 1] || ((fblk[c] >> d) & 1);
                w.wall[tt] = wl;
                w.rec[tt] = -1;
                w.uw0[tt] = 0.f; w.uw1[tt] = 0.f;
                if (wl && (w.fl[tt] || w.fl[tt + 1]) && slots > 0) {
                    const int r = recordIndex(c, 2 * d);
                    w.rec[tt] = r;
                    if (r >= 0) {
                        if (wsum[r] > 0.f) w.uw0[tt] = vsum[r] / wsum[r];
                        if (wsum[r + 1] > 0.f) w.uw1[tt] = vsum[r + 1] / wsum[r + 1];
                    }
                }
            }
            float smax = 1e-3f;
            for (int tt = g0; tt < g1; ++tt)
                if (w.fl[tt]) smax = std::max(smax, std::fabs(w.W[tt].u) + w.W[tt].c);
            for (int tt = g0; tt < g1 - 1; ++tt)
                if (w.wall[tt] && (w.fl[tt] || w.fl[tt + 1]))
                    smax = std::max(smax, 1.25f * std::max(std::fabs(w.uw0[tt]), std::fabs(w.uw1[tt])) +
                                              (w.fl[tt] ? w.W[tt].c : w.W[tt + 1].c));
            double dtp = remaining;
            if (dtp * smax > 0.8 * dx) dtp = std::min(remaining, 0.5 * dx / smax);
            for (int hv = 0; hv < halvings; ++hv) dtp *= 0.5;
            const float k = float(dtp / dx), Adt = float(double(A) * dtp);
            // ---- reconstruction + Hancock predictor (two tries: MUSCL, then first order) ----
            const int rlo = std::max(g0, lo - 1), rhi = std::min(g1, hi + 1);
            bool ok = false;
            for (int attempt = 0; attempt < 2 && !ok; ++attempt) {
                const bool firstOrder = attempt == 1;
                if (firstOrder) ++led_.firstOrderPencils;
                for (int tt = rlo; tt < rhi; ++tt) {
                    if (!w.fl[tt]) continue;
                    const St& C = w.W[tt];
                    if (firstOrder) { w.L[tt] = C; w.R[tt] = C; continue; }
                    St Ls, Rs;
                    if (tt == 0) { Ls = C; if (reflect) Ls.u = -C.u; }
                    else if (w.wall[tt - 1]) { Ls = C; Ls.u = 2.f * w.uw1[tt - 1] - C.u; }
                    else Ls = w.W[tt - 1];
                    if (tt == len - 1) Rs = C;
                    else if (w.wall[tt]) { Rs = C; Rs.u = 2.f * w.uw0[tt] - C.u; }
                    else Rs = w.W[tt + 1];
                    const int lk = limiter;
                    const float sr = limitSlope(lk, C.r - Ls.r, Rs.r - C.r), su = limitSlope(lk, C.u - Ls.u, Rs.u - C.u),
                                sv = limitSlope(lk, C.v - Ls.v, Rs.v - C.v), sw = limitSlope(lk, C.w - Ls.w, Rs.w - C.w),
                                sp = limitSlope(lk, C.p - Ls.p, Rs.p - C.p), sy = limitSlope(lk, C.Y - Ls.Y, Rs.Y - C.Y);
                    St a = C, bS = C;
                    a.r -= 0.5f * sr; bS.r += 0.5f * sr;
                    a.u -= 0.5f * su; bS.u += 0.5f * su;
                    a.v -= 0.5f * sv; bS.v += 0.5f * sv;
                    a.w -= 0.5f * sw; bS.w += 0.5f * sw;
                    a.p -= 0.5f * sp; bS.p += 0.5f * sp;
                    a.Y = clampf(a.Y - 0.5f * sy, 0.f, 1.f); bS.Y = clampf(bS.Y + 0.5f * sy, 0.f, 1.f);
                    bool good = a.r > kRhoFloor && bS.r > kRhoFloor && a.p > 0.f && bS.p > 0.f;
                    if (good) {
                        a.e = GasEos::energy(a.r, a.p, a.Y, &a.th);
                        bS.e = GasEos::energy(bS.r, bS.p, bS.Y, &bS.th);
                        good = a.th > 0.f && bS.th > 0.f;
                    }
                    if (good) {
                        float Fa[6], Fb[6], Ua[6], Ub[6];
                        physFlux(a, Fa); physFlux(bS, Fb);
                        stToCons(a, Ua); stToCons(bS, Ub);
                        const float hk = 0.5f * k;
                        for (int v = 0; v < 6; ++v) {
                            const float df = hk * (Fa[v] - Fb[v]);
                            Ua[v] += df; Ub[v] += df;
                        }
                        if (Ua[0] > kRhoFloor && Ub[0] > kRhoFloor) {
                            a = consToSt(Ua[0], Ua[1], Ua[2], Ua[3], Ua[4], Ua[5]);
                            bS = consToSt(Ub[0], Ub[1], Ub[2], Ub[3], Ub[4], Ub[5]);
                            good = okState(a) && okState(bS);
                        } else good = false;
                    }
                    if (!good) { w.L[tt] = C; w.R[tt] = C; }
                    else { w.L[tt] = a; w.R[tt] = bS; }
                }
                // ---- face fluxes for faces tt+1/2, tt in [lo-1, hi-1] ----
                for (int tt = lo - 1; tt <= hi - 1; ++tt) {
                    float* Fm = &w.Fm[6 * size_t(tt + 1)];
                    float* Fp = &w.Fp[6 * size_t(tt + 1)];
                    for (int v = 0; v < 6; ++v) { Fm[v] = 0.f; Fp[v] = 0.f; }
                    if (tt == -1) {
                        if (!w.fl[0]) continue;
                        if (reflect) {
                            Fp[1] = wallPressure(w.L[0], -w.L[0].u, 0.f);
                        } else {
                            hllc(w.W[0], w.L[0], Fp);
                        }
                        continue;
                    }
                    if (tt == len - 1) {
                        if (w.fl[tt]) hllc(w.R[tt], w.W[tt], Fm);
                        continue;
                    }
                    if (w.wall[tt]) {
                        if (w.fl[tt]) {
                            const float pw = wallPressure(w.R[tt], w.R[tt].u, w.uw0[tt]);
                            w.pw0[tt] = pw;
                            Fm[1] = pw; Fm[4] = pw * w.uw0[tt];
                        }
                        if (w.fl[tt + 1]) {
                            const float pw = wallPressure(w.L[tt + 1], -w.L[tt + 1].u, -w.uw1[tt]);
                            w.pw1[tt] = pw;
                            Fp[1] = pw; Fp[4] = pw * w.uw1[tt];
                        }
                        continue;
                    }
                    hllc(w.R[tt], w.L[tt + 1], Fm);
                    for (int v = 0; v < 6; ++v) Fp[v] = Fm[v];
                }
                // ---- update ----
                ok = true;
                for (int tt = lo; tt < hi; ++tt) {
                    if (!w.fl[tt]) continue;
                    const size_t c = base + size_t(tt) * stride;
                    const float* Fr = &w.Fm[6 * size_t(tt + 1)];
                    const float* Fl = &w.Fp[6 * size_t(tt)];
                    float* U = &w.U[6 * size_t(tt)];
                    for (int v = 0; v < 6; ++v) U[v] = Q[perm[v]][c] - k * (Fr[v] - Fl[v]);
                    if (!(U[0] > kRhoFloor) || isBad(U[0]) || isBad(U[4])) { ok = false; break; }
                    const float ir = 1.f / U[0];
                    const float ei = U[4] * ir - 0.5f * (U[1] * U[1] + U[2] * U[2] + U[3] * U[3]) * ir * ir;
                    if (!(GasEos::thermal(U[0], ei, clampf(U[5] * ir, 0.f, 1.f)) > 0.f)) { ok = false; break; }
                }
                if (!ok && !firstOrder) continue;
            }
            if (!ok && halvings < 5) { ++halvings; continue; } // retry this piece with half the step
            halvings = 0;
            // ---- commit (floors if even first order failed) ----
            for (int tt = lo; tt < hi; ++tt) {
                if (!w.fl[tt]) continue;
                const size_t c = base + size_t(tt) * stride;
                float* U = &w.U[6 * size_t(tt)];
                if (!ok) {
                    // recompute this cell's first-order update (the loop above may have stopped early)
                    const float* Fr = &w.Fm[6 * size_t(tt + 1)];
                    const float* Fl = &w.Fp[6 * size_t(tt)];
                    for (int v = 0; v < 6; ++v) U[v] = Q[perm[v]][c] - k * (Fr[v] - Fl[v]);
                    const double V = double(dx) * dx * dx;
                    if (!(U[0] > kRhoFloor) || isBad(U[0])) {
                        led_.floorMass += (double(kRhoFloor) - (isBad(U[0]) ? 0.0 : U[0])) * V;
                        U[0] = kRhoFloor; U[1] = U[2] = U[3] = 0.f;
                        U[5] = clampf(U[5], 0.f, U[0]);
                        ++led_.flooredCells;
                    }
                    for (int v = 1; v < 6; ++v) if (isBad(U[v])) U[v] = 0.f;
                    const float ir = 1.f / U[0];
                    const float ke = 0.5f * (U[1] * U[1] + U[2] * U[2] + U[3] * U[3]) * ir;
                    const float ecold = GasEos::coldEnergy(U[0], clampf(U[5] * ir, 0.f, 1.f));
                    if (!(U[4] - ke > U[0] * (ecold + kEFloor))) {
                        const float En = ke + U[0] * (ecold + kEFloor);
                        led_.floorEnergy += double(En - U[4]) * V;
                        if (std::getenv("AIR_DEBUG_FLOORS") && double(En - U[4]) * V > 1e3) {
                            const St s0 = consToSt(Q[0][c], Q[perm[1]][c], Q[perm[2]][c], Q[perm[3]][c], Q[4][c], Q[5][c]);
                            std::fprintf(stderr, "floor d%d cell %zu dE %.3g J  before: rho %.4g u %.4g v %.4g w %.4g e %.4g p %.4g Y %.3f  len %d tt %d\n",
                                         d, c, double(En - U[4]) * V, s0.r, s0.u, s0.v, s0.w, s0.e, s0.p, s0.Y, len, tt);
                        }
                        U[4] = En;
                        ++led_.flooredCells;
                    }
                    U[5] = clampf(U[5], 0.f, U[0]);
                }
                for (int v = 0; v < 6; ++v) Q[perm[v]][c] = U[v];
            }
            // ---- ledgers: domain boundary, walls ----
            // The ends of the updated range are either domain faces or activity cuts; a cut
            // carries (to tolerance) the ambient flux that the skipped cells would have passed on
            // to the domain face, so it is booked as boundary flux. This keeps the ledger exactly
            // consistent with the update.
            const bool lowEnd = lo == 0 ? (w.fl[0] && !reflect) : (w.fl[lo] && !w.wall[lo - 1]);
            const bool highEnd = hi == len ? w.fl[len - 1] != 0 : (w.fl[hi - 1] && !w.wall[hi - 1]);
            if (lowEnd) {
                const float* F = &w.Fp[6 * size_t(lo)];
                led_.outMass -= double(F[0]) * Adt;
                led_.outMom[d] -= double(F[1]) * Adt;
                led_.outMom[(d + 1) % 3] -= double(F[2]) * Adt;
                led_.outMom[(d + 2) % 3] -= double(F[3]) * Adt;
                led_.outEnergy -= double(F[4]) * Adt;
                led_.outY -= double(F[5]) * Adt;
            }
            if (highEnd) {
                const float* F = &w.Fm[6 * size_t(hi)];
                led_.outMass += double(F[0]) * Adt;
                led_.outMom[d] += double(F[1]) * Adt;
                led_.outMom[(d + 1) % 3] += double(F[2]) * Adt;
                led_.outMom[(d + 2) % 3] += double(F[3]) * Adt;
                led_.outEnergy += double(F[4]) * Adt;
                led_.outY += double(F[5]) * Adt;
            }
            const float pA = pAmb;
            for (int tt = std::max(lo - 1, 0); tt < std::min(hi, len - 1); ++tt) {
                if (!w.wall[tt]) continue;
                const int r = w.rec[tt];
                if (w.fl[tt] && tt >= lo) {
                    const float pw = w.pw0[tt], uw = w.uw0[tt];
                    led_.wallMom[d] += double(pw) * Adt;
                    led_.wallEnergy += double(pw) * uw * Adt;
                    if (r >= 0 && wsum[r] > 0.f) {
                        const float J = (pw - pA) * Adt;
                        imp[r] += J;
                        wrk[r] += J * uw;
                        led_.unassignedMom[d] += double(pA) * Adt;
                        led_.unassignedEnergy += double(pA) * uw * Adt;
                    } else {
                        led_.unassignedMom[d] += double(pw) * Adt;
                        led_.unassignedEnergy += double(pw) * uw * Adt;
                    }
                }
                if (w.fl[tt + 1] && tt + 1 < hi) {
                    const float pw = w.pw1[tt], uw = w.uw1[tt];
                    led_.wallMom[d] -= double(pw) * Adt;
                    led_.wallEnergy -= double(pw) * uw * Adt;
                    if (r >= 0 && wsum[r + 1] > 0.f) {
                        const float J = -(pw - pA) * Adt;
                        imp[r + 1] += J;
                        wrk[r + 1] += J * uw;
                        led_.unassignedMom[d] -= double(pA) * Adt;
                        led_.unassignedEnergy -= double(pA) * uw * Adt;
                    } else {
                        led_.unassignedMom[d] -= double(pw) * Adt;
                        led_.unassignedEnergy -= double(pw) * uw * Adt;
                    }
                }
            }
            remaining -= dtp;
            } // sub-cycle loop
        }
    });
    for (const Ledger& l : tl) {
        led.outMass += l.outMass; led.outEnergy += l.outEnergy; led.outY += l.outY;
        led.wallEnergy += l.wallEnergy; led.unassignedEnergy += l.unassignedEnergy;
        for (int a = 0; a < 3; ++a) {
            led.outMom[a] += l.outMom[a]; led.wallMom[a] += l.wallMom[a]; led.unassignedMom[a] += l.unassignedMom[a];
        }
        led.floorMass += l.floorMass; led.floorEnergy += l.floorEnergy;
        led.firstOrderPencils += l.firstOrderPencils; led.flooredCells += l.flooredCells;
    }
}

// ===========================================================================
// AirSolver: coupling to the particles
// ===========================================================================
struct AirSolver::Impl {
    GasGrid g;
    bool on = false;
    float h = 0.f;               // particle spacing
    float cfl = 0.5f;
    // multi-rate bookkeeping
    double tau = 0.0;            // particle time accumulated since the last gas update
    double rem = 0.0;            // delivery time left for the pending impulses
    float dtPrev = 0.f;
    float dtGasMax = 1e30f;
    bool forceUpdate = false;
    // per particle
    std::vector<Vec3> pendJ;
    std::vector<float> pendE;
    std::vector<int32_t> srcCell;
    std::vector<float> bHalf;    // blocking half-size in grid units
    std::vector<uint8_t> role;   // 1 receiver, 2 point coupled, 4 woken this update (no delivery this step)
    std::vector<uint32_t> pendList;
    std::vector<Vec3> cumJ;      // cumulative delivered impulse (diagnostic)
    std::vector<Vec3> lastF;     // air force applied in the last particle step (work booking)
    std::vector<uint32_t> workList;
    float workDt = 0.f;
    // per cell
    std::vector<int32_t> cover;
    std::vector<uint8_t> prevType;
    std::vector<uint8_t> brickTouched, brickFluid;
    std::vector<uint32_t> voids;
    // detonation
    struct Burn { uint32_t i; double t; };
    std::vector<Burn> burns;
    size_t burnNext = 0;
    bool detonated = false;
    std::vector<uint32_t> burnedNow;
    float maxRecvSpeed = 0.f;
    mutable AirSolver::Stats st;
    mutable bool totalsDirty = true;

    // ---------------------------------------------------------------- helpers
    bool cellOf(const Vec3& x, int& i, int& j, int& k) const {
        const float fx = (x.x - g.origin.x) / g.dx, fy = (x.y - g.origin.y) / g.dx, fz = (x.z - g.origin.z) / g.dx;
        if (!(fx >= 0.f && fy >= 0.f && fz >= 0.f)) return false;
        i = int(fx); j = int(fy); k = int(fz);
        return i < g.nx && j < g.ny && k < g.nz;
    }
    bool fluidCell(size_t c) const { return g.type[c] == GasGrid::CELL_FLUID; }
    int brickOf(int i, int j, int k) const {
        return (i / GasGrid::kBrick) + g.bx * ((j / GasGrid::kBrick) + g.by * (k / GasGrid::kBrick));
    }
    void shareContent(size_t a, size_t b) {
        for (int v = 0; v < GV_COUNT; ++v) {
            const float m = 0.5f * (g.q[v][a] + g.q[v][b]);
            g.q[v][a] = m; g.q[v][b] = m;
        }
    }
    void forceBrick(size_t c) {
        const int i = int(c % size_t(g.nx)), j = int((c / size_t(g.nx)) % size_t(g.ny)), k = int(c / (size_t(g.nx) * g.ny));
        g.brickForce[brickOf(i, j, k)] = 1;
    }

    // ---------------------------------------------------------------- rasterisation
    // Per particle blocking half-size: 0.6 x the particle's cell edge (cubes of an intact
    // lattice overlap by 20%, so rotated lattices stay watertight), scaled by the largest
    // stretch of its intact nearest-neighbour bonds so a stretched casing does not leak.
    void computeBlocking(const Simulation& sim) {
        const ParticleStore& s = sim.store();
        const int n = (int)s.size();
        const float invDx = 1.f / g.dx;
        parallelChunks(n, 2048, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) {
                if (s.flags[i] & PF_DEAD) { bHalf[i] = 0.f; continue; }
                const float side = std::max(h, std::cbrt(std::max(1e-30f, s.vol[i])));
                float stretch = 1.f;
                if (!(s.flags[i] & PF_NOBOND) && !s.bCount.empty()) {
                    const Vec3 xi = s.pos[i];
                    for (uint32_t kk = s.bStart[i], k1 = kk + s.bCount[i]; kk < k1; ++kk) {
                        const uint32_t j = s.bJ[kk];
                        if (j & kBondBroken) continue;
                        const float xi0 = s.bXi[kk];
                        if (xi0 > 1.2f * side) continue;
                        stretch = std::max(stretch, length(s.pos[j] - xi) / xi0);
                    }
                }
                bHalf[i] = 0.6f * side * std::min(stretch, 1.8f) * invDx;
            }
        });
    }

    void rasterize(Simulation& sim) {
        ParticleStore& s = sim.store();
        const int n = (int)s.size();
        const int nx = g.nx, ny = g.ny, nz = g.nz;
        prevType = g.type;
        // reset solids
        parallelChunks(int((g.n + 65535) / 65536), 1, [&](int c0, int c1, int) {
            for (int ch = c0; ch < c1; ++ch) {
                const size_t a = size_t(ch) * 65536, b = std::min(g.n, a + 65536);
                for (size_t c = a; c < b; ++c) {
                    if (g.type[c] == GasGrid::CELL_SOLID) g.type[c] = GasGrid::CELL_FLUID;
                    g.fblk[c] = 0;
                }
            }
        });
        std::fill(brickTouched.begin(), brickTouched.end(), uint8_t(0));
        computeBlocking(sim);
        // ---- A1: covered cell centres, touched bricks, moving-solid activity ----
        parallelChunks(n, 1024, [&](int b, int e, int) {
            for (int p = b; p < e; ++p) {
                if (s.flags[p] & PF_DEAD) continue;
                const float bg = bHalf[p];
                const float px = (s.pos[p].x - g.origin.x) / g.dx, py = (s.pos[p].y - g.origin.y) / g.dx,
                            pz = (s.pos[p].z - g.origin.z) / g.dx;
                if (px + bg + 1.f < 0.f || py + bg + 1.f < 0.f || pz + bg + 1.f < 0.f || px - bg - 1.f > nx ||
                    py - bg - 1.f > ny || pz - bg - 1.f > nz)
                    continue;
                const int i0 = std::max(0, (int)std::floor(px - bg - 0.5f) + 1), i1 = std::min(nx - 1, (int)std::ceil(px + bg - 0.5f) - 1);
                const int j0 = std::max(0, (int)std::floor(py - bg - 0.5f) + 1), j1 = std::min(ny - 1, (int)std::ceil(py + bg - 0.5f) - 1);
                const int k0 = std::max(0, (int)std::floor(pz - bg - 0.5f) + 1), k1 = std::min(nz - 1, (int)std::ceil(pz + bg - 0.5f) - 1);
                for (int kk = k0; kk <= k1; ++kk)
                    for (int jj = j0; jj <= j1; ++jj)
                        for (int ii = i0; ii <= i1; ++ii) {
                            const size_t c = g.index(ii, jj, kk);
                            if (g.type[c] == GasGrid::CELL_WALL) continue;
                            g.type[c] = GasGrid::CELL_SOLID;
                            cover[c] = p;
                        }
                // touched bricks: cube expanded by one cell on the low side (face records live in the low cell)
                const int bi0 = std::max(0, (int)std::floor(px - bg - 1.f)) / GasGrid::kBrick,
                          bi1 = std::min(nx - 1, (int)std::floor(px + bg)) / GasGrid::kBrick;
                const int bj0 = std::max(0, (int)std::floor(py - bg - 1.f)) / GasGrid::kBrick,
                          bj1 = std::min(ny - 1, (int)std::floor(py + bg)) / GasGrid::kBrick;
                const int bk0 = std::max(0, (int)std::floor(pz - bg - 1.f)) / GasGrid::kBrick,
                          bk1 = std::min(nz - 1, (int)std::floor(pz + bg)) / GasGrid::kBrick;
                const bool moving = length2(s.vel[p]) > 1e-6f;
                for (int bk = bk0; bk <= bk1; ++bk)
                    for (int bj = bj0; bj <= bj1; ++bj)
                        for (int bi = bi0; bi <= bi1; ++bi) {
                            const int bb = bi + g.bx * (bj + g.by * bk);
                            brickTouched[bb] = 1;
                            if (moving) g.brickForce[bb] = 1;
                        }
            }
        });
    }

    // Solid moved into / out of cells: move the gas so mass, momentum and energy are conserved.
    void transitions(Simulation& sim) {
        const ParticleStore& s = sim.store();
        const int nT = maxThreads() + 1;
        std::vector<std::vector<uint32_t>> cov(nT), unc(nT);
        const int chunks = int((g.n + 65535) / 65536);
        parallelChunks(chunks, 1, [&](int c0, int c1, int t) {
            for (int ch = c0; ch < c1; ++ch) {
                const size_t a = size_t(ch) * 65536, b = std::min(g.n, a + 65536);
                for (size_t c = a; c < b; ++c) {
                    const uint8_t now = g.type[c], was = prevType[c];
                    if (now == was) continue;
                    if (now == GasGrid::CELL_SOLID && was == GasGrid::CELL_FLUID) cov[t].push_back(uint32_t(c));
                    else if (was == GasGrid::CELL_SOLID && now == GasGrid::CELL_FLUID) unc[t].push_back(uint32_t(c));
                    else if (was == GasGrid::CELL_VOID && now == GasGrid::CELL_FLUID) g.type[c] = GasGrid::CELL_VOID;
                }
            }
        });
        const int nx = g.nx, ny = g.ny, nz = g.nz;
        const int off[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
        auto neighbour = [&](size_t c, int dir, size_t& out) {
            const int i = int(c % size_t(nx)), j = int((c / size_t(nx)) % size_t(ny)), k = int(c / (size_t(nx) * ny));
            const int a = i + off[dir][0], b = j + off[dir][1], cc = k + off[dir][2];
            if (a < 0 || b < 0 || cc < 0 || a >= nx || b >= ny || cc >= nz) return false;
            out = g.index(a, b, cc);
            return true;
        };
        // covered: push the content ahead of the solid
        for (auto& lst : cov)
            for (uint32_t c : lst) {
                forceBrick(c);
                if (g.q[GV_RHO][c] <= 0.f) continue;
                const int p = cover[c];
                const Vec3 v = (p >= 0 && size_t(p) < s.size()) ? s.vel[p] : Vec3();
                // spread over the fluid face neighbours, favouring the direction the solid moves in
                const float vl = length(v);
                const Vec3 vh = vl > 1e-6f ? v * (1.f / vl) : Vec3();
                size_t nbs[6];
                float wts[6], wsumN = 0.f;
                int nn = 0;
                for (int dir = 0; dir < 6; ++dir) {
                    size_t nb;
                    if (!neighbour(c, dir, nb) || g.type[nb] != GasGrid::CELL_FLUID) continue;
                    const float al = float(off[dir][0]) * vh.x + float(off[dir][1]) * vh.y + float(off[dir][2]) * vh.z;
                    nbs[nn] = nb;
                    wts[nn] = 0.25f + std::max(0.f, al);
                    wsumN += wts[nn];
                    ++nn;
                }
                if (nn > 0) {
                    for (int a = 0; a < nn; ++a) {
                        const float f = wts[a] / wsumN;
                        for (int vv = 0; vv < GV_COUNT; ++vv) g.q[vv][nbs[a]] += f * g.q[vv][c];
                        forceBrick(nbs[a]);
                    }
                    for (int vv = 0; vv < GV_COUNT; ++vv) g.q[vv][c] = 0.f;
                }
            }
        // uncovered: a cell that kept substantial gas of its own (e.g. detonation products released
        // as the explosive around them burns) simply becomes fluid again; an empty or stale one
        // (swept by a moving solid, or holding only the ambient air it had at build time while its
        // neighbour is much denser) shares with the fullest fluid neighbour, i.e. that gas expands
        // into the volume the solid vacated.
        for (auto& lst : unc)
            for (uint32_t c : lst) {
                forceBrick(c);
                size_t bestN = 0;
                float bestM = 0.f;
                for (int dir = 0; dir < 6; ++dir) {
                    size_t nb;
                    if (!neighbour(c, dir, nb) || g.type[nb] != GasGrid::CELL_FLUID || prevType[nb] != GasGrid::CELL_FLUID)
                        continue;
                    if (g.q[GV_RHO][nb] > bestM) { bestM = g.q[GV_RHO][nb]; bestN = nb; }
                }
                const float own = g.q[GV_RHO][c];
                if (bestM > 0.f && !(own > 0.25f * bestM)) shareContent(c, bestN);
                else if (!(own > kRhoFloor)) { g.type[c] = GasGrid::CELL_VOID; voids.push_back(c); }
            }
    }

    void fillVoids() {
        if (voids.empty()) return;
        const int nx = g.nx, ny = g.ny, nz = g.nz;
        const int off[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
        for (int pass = 0; pass < 4 && !voids.empty(); ++pass) {
            std::vector<uint32_t> left;
            for (uint32_t c : voids) {
                if (g.type[c] != GasGrid::CELL_VOID) continue; // covered again or filled
                if (g.q[GV_RHO][c] > kRhoFloor) { g.type[c] = GasGrid::CELL_FLUID; forceBrick(c); continue; }
                const int i = int(c % size_t(nx)), j = int((c / size_t(nx)) % size_t(ny)), k = int(c / (size_t(nx) * ny));
                size_t bestN = 0;
                float bestM = 0.f;
                for (int dir = 0; dir < 6; ++dir) {
                    const int a = i + off[dir][0], b = j + off[dir][1], cc = k + off[dir][2];
                    if (a < 0 || b < 0 || cc < 0 || a >= nx || b >= ny || cc >= nz) continue;
                    const size_t nb = g.index(a, b, cc);
                    if (g.type[nb] != GasGrid::CELL_FLUID) continue;
                    if (g.q[GV_RHO][nb] > bestM) { bestM = g.q[GV_RHO][nb]; bestN = nb; }
                }
                if (bestM > 0.f) {
                    shareContent(c, bestN);
                    g.type[c] = GasGrid::CELL_FLUID;
                    forceBrick(c);
                } else {
                    left.push_back(c);
                }
            }
            voids.swap(left);
        }
    }

    // Face-record bricks: touched by particles and with gas nearby.
    void allocateRecords() {
        const int nb = g.bx * g.by * g.bz;
        std::fill(brickFluid.begin(), brickFluid.end(), uint8_t(0));
        parallelChunks(nb, 64, [&](int b0, int b1, int) {
            for (int b = b0; b < b1; ++b) {
                const int bi = b % g.bx, bj = (b / g.bx) % g.by, bk = b / (g.bx * g.by);
                const int i0 = bi * GasGrid::kBrick, j0 = bj * GasGrid::kBrick, k0 = bk * GasGrid::kBrick;
                const int i1 = std::min(g.nx, i0 + GasGrid::kBrick), j1 = std::min(g.ny, j0 + GasGrid::kBrick),
                          k1 = std::min(g.nz, k0 + GasGrid::kBrick);
                uint8_t f = 0;
                for (int k = k0; k < k1 && !f; ++k)
                    for (int j = j0; j < j1 && !f; ++j)
                        for (int i = i0; i < i1; ++i) {
                            const uint8_t t = g.type[g.index(i, j, k)];
                            if (t == GasGrid::CELL_FLUID || t == GasGrid::CELL_VOID) { f = 1; break; }
                        }
                brickFluid[b] = f;
            }
        });
        g.slots = 0;
        for (int b = 0; b < nb; ++b) {
            g.brickSlot[b] = -1;
            if (!brickTouched[b]) continue;
            const int bi = b % g.bx, bj = (b / g.bx) % g.by, bk = b / (g.bx * g.by);
            bool near = false;
            for (int dk = -1; dk <= 1 && !near; ++dk)
                for (int dj = -1; dj <= 1 && !near; ++dj)
                    for (int di = -1; di <= 1; ++di) {
                        const int a = bi + di, c = bj + dj, e = bk + dk;
                        if (a < 0 || c < 0 || e < 0 || a >= g.bx || c >= g.by || e >= g.bz) continue;
                        if (brickFluid[a + g.bx * (c + g.by * e)]) { near = true; break; }
                    }
            if (near) g.brickSlot[b] = g.slots++;
        }
        const size_t nr = size_t(g.slots) * GasGrid::kBrick * GasGrid::kBrick * GasGrid::kBrick * 6;
        g.hit.assign(nr, kNoHit);
        g.wsum.assign(nr, 0.f);
        g.vsum.assign(nr, 0.f);
        g.imp.assign(nr, 0.f);
        g.wrk.assign(nr, 0.f);
    }

    static uint64_t pack(float t, uint32_t p) {
        const uint32_t ti = uint32_t(std::min(t, 15.f) * 268435456.f);
        return (uint64_t(ti) << 32) | p;
    }
    static float unpackT(uint64_t v) { return float(uint32_t(v >> 32)) / 268435456.f; }

    // A2: faces whose centre-to-centre segment crosses a particle cube.
    void crossings(Simulation& sim) {
        const ParticleStore& s = sim.store();
        const int n = (int)s.size();
        const int N[3] = {g.nx, g.ny, g.nz};
        parallelChunks(n, 1024, [&](int b, int e, int) {
            for (int p = b; p < e; ++p) {
                if (s.flags[p] & PF_DEAD) continue;
                const float bg = bHalf[p];
                const float P[3] = {(s.pos[p].x - g.origin.x) / g.dx, (s.pos[p].y - g.origin.y) / g.dx,
                                    (s.pos[p].z - g.origin.z) / g.dx};
                if (P[0] + bg + 1.f < 0.f || P[1] + bg + 1.f < 0.f || P[2] + bg + 1.f < 0.f || P[0] - bg - 1.f > N[0] ||
                    P[1] - bg - 1.f > N[1] || P[2] - bg - 1.f > N[2])
                    continue;
                for (int d = 0; d < 3; ++d) {
                    const int a1 = (d + 1) % 3, a2 = (d + 2) % 3;
                    const int f0 = std::max(0, (int)std::floor(P[d] - bg - 1.5f) + 1);
                    const int f1 = std::min(N[d] - 2, (int)std::ceil(P[d] + bg - 0.5f) - 1);
                    const int r0 = std::max(0, (int)std::floor(P[a1] - bg - 0.5f) + 1);
                    const int r1 = std::min(N[a1] - 1, (int)std::ceil(P[a1] + bg - 0.5f) - 1);
                    const int s0 = std::max(0, (int)std::floor(P[a2] - bg - 0.5f) + 1);
                    const int s1 = std::min(N[a2] - 1, (int)std::ceil(P[a2] + bg - 0.5f) - 1);
                    for (int r = r0; r <= r1; ++r)
                        for (int sIdx = s0; sIdx <= s1; ++sIdx)
                            for (int f = f0; f <= f1; ++f) {
                                int c3[3];
                                c3[d] = f; c3[a1] = r; c3[a2] = sIdx;
                                const size_t L = g.index(c3[0], c3[1], c3[2]);
                                c3[d] = f + 1;
                                const size_t H = g.index(c3[0], c3[1], c3[2]);
                                const bool fL = fluidCell(L), fH = fluidCell(H);
                                if (!fL && !fH) continue;
                                atomicOr8(g.fblk[L], uint8_t(1u << d));
                                const int rec = g.recordIndex(L, 2 * d);
                                if (rec < 0) continue;
                                if (fL) atomicMin64(g.hit[rec], pack(std::max(0.f, (P[d] - bg) - (f + 0.5f)), uint32_t(p)));
                                if (fH) atomicMin64(g.hit[rec + 1], pack(std::max(0.f, (f + 1.5f) - (P[d] + bg)), uint32_t(p)));
                            }
                }
            }
        });
    }

    // Enumerates the wall-face windows a particle's cube overlaps whose depth from the
    // viewing (fluid) cell is within one particle layer of the first hit:
    // fn(record index, weight (transverse overlap area, grid units^2), dir, side, fluid cell).
    template <class F>
    void forReceiverWindows(const Simulation& sim, int p, float margin, F&& fn) const {
        const ParticleStore& s = sim.store();
        const float bg = bHalf[p];
        const int N[3] = {g.nx, g.ny, g.nz};
        const float P[3] = {(s.pos[p].x - g.origin.x) / g.dx, (s.pos[p].y - g.origin.y) / g.dx,
                            (s.pos[p].z - g.origin.z) / g.dx};
        for (int d = 0; d < 3; ++d) {
            const int a1 = (d + 1) % 3, a2 = (d + 2) % 3;
            const int f0 = std::max(0, (int)std::floor(P[d] - bg - 1.5f) + 1);
            const int f1 = std::min(N[d] - 2, (int)std::ceil(P[d] + bg - 0.5f) - 1);
            const int r0 = std::max(0, (int)std::floor(P[a1] - bg)), r1 = std::min(N[a1] - 1, (int)std::floor(P[a1] + bg));
            const int s0 = std::max(0, (int)std::floor(P[a2] - bg)), s1 = std::min(N[a2] - 1, (int)std::floor(P[a2] + bg));
            for (int r = r0; r <= r1; ++r) {
                const float o1 = std::min(r + 1.f, P[a1] + bg) - std::max(float(r), P[a1] - bg);
                if (o1 <= 0.f) continue;
                for (int sIdx = s0; sIdx <= s1; ++sIdx) {
                    const float o2 = std::min(sIdx + 1.f, P[a2] + bg) - std::max(float(sIdx), P[a2] - bg);
                    if (o2 <= 0.f) continue;
                    for (int f = f0; f <= f1; ++f) {
                        int c3[3];
                        c3[d] = f; c3[a1] = r; c3[a2] = sIdx;
                        const size_t L = g.index(c3[0], c3[1], c3[2]);
                        c3[d] = f + 1;
                        const size_t H = g.index(c3[0], c3[1], c3[2]);
                        const bool fL = fluidCell(L), fH = fluidCell(H);
                        if (!fL && !fH) continue;
                        const bool wall = !fL || !fH || ((g.fblk[L] >> d) & 1);
                        if (!wall) continue;
                        const int rec = g.recordIndex(L, 2 * d);
                        if (rec < 0) continue;
                        if (fL && g.hit[rec] != kNoHit) {
                            const float t = std::max(0.f, (P[d] - bg) - (f + 0.5f));
                            if (t <= unpackT(g.hit[rec]) + margin) fn(rec, o1 * o2, d, 0, L);
                        }
                        if (fH && g.hit[rec + 1] != kNoHit) {
                            const float t = std::max(0.f, (f + 1.5f) - (P[d] + bg));
                            if (t <= unpackT(g.hit[rec + 1]) + margin) fn(rec + 1, o1 * o2, d, 1, H);
                        }
                    }
                }
            }
        }
    }

    bool nearFluid(const ParticleStore& s, int p) const {
        int i, j, k;
        if (!cellOf(s.pos[p], i, j, k)) return false;
        for (int dk = -1; dk <= 1; ++dk)
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di) {
                    const int a = i + di, b = j + dj, c = k + dk;
                    if (a < 0 || b < 0 || c < 0 || a >= g.nx || b >= g.ny || c >= g.nz) continue;
                    if (g.type[g.index(a, b, c)] == GasGrid::CELL_FLUID) return true;
                }
        return false;
    }

    // B: receivers' weights and wall velocities.
    void receivers(Simulation& sim) {
        const ParticleStore& s = sim.store();
        const int n = (int)s.size();
        const float margin = 1.0f * h / g.dx + 1e-4f;
        std::vector<float> vmax(size_t(maxThreads()) + 1, 0.f);
        parallelChunks(n, 1024, [&](int b, int e, int t) {
            for (int p = b; p < e; ++p) {
                role[p] = 0;
                if (s.flags[p] & PF_DEAD) continue;
                if (!nearFluid(s, p)) continue;
                const Vec3 v = s.vel[p];
                bool any = false;
                forReceiverWindows(sim, p, margin, [&](int rec, float w, int d, int, size_t) {
                    atomicAdd(g.wsum[rec], w);
                    atomicAdd(g.vsum[rec], w * v[d]);
                    any = true;
                });
                if (any) {
                    role[p] = 1;
                    vmax[t] = std::max(vmax[t], length(v));
                }
            }
        });
        maxRecvSpeed = 0.f;
        for (float v : vmax) maxRecvSpeed = std::max(maxRecvSpeed, v);
    }

    // C: hand the wall impulses / work to the receivers.
    void distribute(Simulation& sim) {
        const ParticleStore& s = sim.store();
        const int n = (int)s.size();
        const float margin = 1.0f * h / g.dx + 1e-4f;
        parallelChunks(n, 1024, [&](int b, int e, int) {
            for (int p = b; p < e; ++p) {
                if (!(role[p] & 1)) continue;
                Vec3 J(0, 0, 0);
                float E = 0.f, best = 0.f;
                int32_t src = srcCell[p];
                forReceiverWindows(sim, p, margin, [&](int rec, float w, int d, int, size_t cell) {
                    const float ws = g.wsum[rec];
                    if (ws <= 0.f) return;
                    const float f = w / ws;
                    const float jj = g.imp[rec] * f;
                    J[d] += jj;
                    E += g.wrk[rec] * f;
                    if (std::fabs(jj) > best) { best = std::fabs(jj); src = int32_t(cell); }
                });
                pendJ[p] += J;
                pendE[p] += E;
                srcCell[p] = src;
            }
        });
    }

    // D: sub-cell particles (fragments clear of any resolved solid) - drag + pressure gradient.
    void pointCoupling(Simulation& sim, double dtU, size_t& count) {
        ParticleStore& s = sim.store();
        const int n = (int)s.size();
        const float V = g.dx * g.dx * g.dx;
        const float cAmb = std::sqrt(GasEos::kGammaAir * g.pAmb / g.rhoAmb);
        std::vector<double> outM(size_t(maxThreads() + 1) * 4, 0.0);
        std::atomic<size_t> cnt{0};
        parallelChunks(n, 1024, [&](int b, int e, int t) {
            size_t local = 0;
            for (int p = b; p < e; ++p) {
                if ((s.flags[p] & PF_DEAD) || (role[p] & 1)) continue;
                const Vec3 v = s.vel[p];
                const float m = s.mass[p];
                if (m <= 0.f) continue;
                const float side = std::cbrt(std::max(1e-30f, s.vol[p]));
                float expo = 1.f;
                if (!(s.flags[p] & PF_NOBOND) && s.bCount[p] > 0 && s.bulkBonds[p] > 0)
                    expo = clampf(1.f - float(s.intact[p]) / float(s.bulkBonds[p]), 0.f, 1.f);
                if (expo <= 0.f) continue;
                const float area = 0.785398f * side * side * expo;
                int i, j, k;
                if (!cellOf(s.pos[p], i, j, k)) {
                    // outside the grid: still air at ambient
                    const float sp = length(v);
                    if (sp < 1.f || (s.flags[p] & PF_FIXED)) continue;
                    const float M = sp / cAmb;
                    const float cd = 0.42f + 0.5f * clampf((M - 0.5f) / 0.7f, 0.f, 1.f);
                    const float kd = 0.5f * g.rhoAmb * cd * area * sp;
                    const float frac = 1.f - std::exp(-kd * float(dtU) / m);
                    const Vec3 J = v * (-m * frac);
                    pendJ[p] += J;
                    const float W = dot(J, v) + 0.5f * length2(J) / m;
                    pendE[p] += W;
                    double* o = &outM[size_t(t) * 4];
                    o[0] -= J.x; o[1] -= J.y; o[2] -= J.z; o[3] -= W;
                    role[p] |= 2;
                    ++local;
                    continue;
                }
                const size_t c = g.index(i, j, k);
                if (g.type[c] != GasGrid::CELL_FLUID) continue;
                // clear of resolved solids?
                bool clear = true;
                for (int dk = -1; dk <= 1 && clear; ++dk)
                    for (int dj = -1; dj <= 1 && clear; ++dj)
                        for (int di = -1; di <= 1; ++di) {
                            const int a = i + di, bb = j + dj, cc = k + dk;
                            if (a < 0 || bb < 0 || cc < 0 || a >= g.nx || bb >= g.ny || cc >= g.nz) continue;
                            if (g.type[g.index(a, bb, cc)] == GasGrid::CELL_SOLID) { clear = false; break; }
                        }
                if (!clear) continue;
                const float rho = g.q[GV_RHO][c];
                if (rho <= kRhoFloor) continue;
                const St gs = consToSt(rho, g.q[GV_MX][c], g.q[GV_MY][c], g.q[GV_MZ][c], g.q[GV_E][c], g.q[GV_RY][c]);
                const Vec3 ug(gs.u, gs.v, gs.w);
                const Vec3 du = ug - v;
                const float dus = length(du);
                Vec3 J(0, 0, 0);
                if (dus > 1e-3f) {
                    const float M = dus / std::max(1.f, gs.c);
                    const float cd = 0.42f + 0.5f * clampf((M - 0.5f) / 0.7f, 0.f, 1.f);
                    const float kd = 0.5f * rho * cd * area * dus;
                    const float mg = rho * V;
                    const float mu = m * mg / (m + mg);
                    J = du * (mu * (1.f - std::exp(-kd * float(dtU) / mu)));
                }
                // pressure gradient (buoyancy / shock loading) on the particle volume
                Vec3 grad(0, 0, 0);
                const int ii[3] = {i, j, k};
                const int NN[3] = {g.nx, g.ny, g.nz};
                for (int a = 0; a < 3; ++a) {
                    float pp = gs.p, pm = gs.p;
                    float span = 0.f;
                    int c3[3] = {i, j, k};
                    if (ii[a] + 1 < NN[a]) {
                        c3[a] = ii[a] + 1;
                        const size_t nb = g.index(c3[0], c3[1], c3[2]);
                        if (g.type[nb] == GasGrid::CELL_FLUID) { pp = g.pressureAt(nb); span += 1.f; }
                    }
                    if (ii[a] > 0) {
                        c3[a] = ii[a] - 1;
                        const size_t nb = g.index(c3[0], c3[1], c3[2]);
                        if (g.type[nb] == GasGrid::CELL_FLUID) { pm = g.pressureAt(nb); span += 1.f; }
                    }
                    if (span > 0.f) grad[a] = (pp - pm) / (span * g.dx);
                }
                J -= grad * (std::max(1e-30f, s.vol[p]) * float(dtU));
                if (length2(J) <= 0.f) continue;
                {
                    // The gas cell must survive the exchange: cap the impulse at a fraction of the
                    // cell's momentum scale and keep its internal energy above 75 %.
                    const float mg = rho * V;
                    const float mu = m * mg / (m + mg);
                    const float jcap = 0.25f * mg * (gs.c + length(ug));
                    const float jl = length(J);
                    if (jl > jcap) J *= jcap / jl;
                    const float eint = rho * gs.th * V;
                    for (int it = 0; it < 12; ++it) {
                        const float dEi = dot(J, du) - 0.5f * length2(J) / mu;
                        if (dEi >= -0.25f * eint) break;
                        J *= 0.5f;
                    }
                }
                const float W = dot(J, v) + 0.5f * length2(J) / m;
                pendJ[p] += J;
                pendE[p] += W;
                srcCell[p] = int32_t(c);
                atomicAdd(g.q[GV_MX][c], -J.x / V);
                atomicAdd(g.q[GV_MY][c], -J.y / V);
                atomicAdd(g.q[GV_MZ][c], -J.z / V);
                atomicAdd(g.q[GV_E][c], -W / V);
                g.brickForce[brickOf(i, j, k)] = 1;
                role[p] |= 2;
                ++local;
            }
            cnt += local;
        });
        count = cnt;
        for (size_t t = 0; t < outM.size() / 4; ++t) {
            st.outsideMom[0] += outM[t * 4 + 0]; st.outsideMom[1] += outM[t * 4 + 1]; st.outsideMom[2] += outM[t * 4 + 2];
            st.outsideEnergy += outM[t * 4 + 3];
        }
    }

    // Returns energy to (or takes it from) a gas cell's internal energy; returns the part not absorbed.
    double returnEnergy(int32_t cell, double E) {
        if (cell < 0 || size_t(cell) >= g.n || g.type[cell] != GasGrid::CELL_FLUID || g.q[GV_RHO][cell] <= kRhoFloor) return E;
        const double V = double(g.dx) * g.dx * g.dx;
        double dE = E / V;
        if (dE < 0) {
            const double r = g.q[GV_RHO][cell];
            const double ke = 0.5 * (double(g.q[GV_MX][cell]) * g.q[GV_MX][cell] + double(g.q[GV_MY][cell]) * g.q[GV_MY][cell] +
                                     double(g.q[GV_MZ][cell]) * g.q[GV_MZ][cell]) / r;
            const double internal =
                g.q[GV_E][cell] - ke - r * GasEos::coldEnergy(float(r), clampf(float(g.q[GV_RY][cell] / r), 0.f, 1.f));
            dE = std::max(dE, -0.5 * std::max(0.0, internal));
        }
        g.q[GV_E][cell] += float(dE);
        forceBrick(size_t(cell));
        return E - dE * V;
    }

    void depositBurned(Simulation& sim) {
        ParticleStore& s = sim.store();
        const double V = double(g.dx) * g.dx * g.dx;
        const auto& mc = sim.matConsts();
        for (uint32_t p : burnedNow) {
            const double m = s.mass[p];
            const Vec3 v = s.vel[p];
            const double gur = mc[s.mat[p]].gurney;
            const double Q = GasEos::kQ * (gur > 0 ? gur / 2.98e6 : 1.0);
            st.released += m * Q;
            st.depositMass += m;
            st.depositMom[0] += m * v.x; st.depositMom[1] += m * v.y; st.depositMom[2] += m * v.z;
            st.depositKE += 0.5 * m * length2(v);
            // The products push the unreacted explosive ahead of the front (as the leading shock of a
            // detonation does, giving the products their outward flow); any impulse not yet delivered
            // when the particle burns is returned with its products, the extra kinetic energy that
            // implies paid from the particle's chemical energy (at most half of it); a remainder of
            // the impulse would go to the immovable ledger.
            Vec3 J = pendJ[p];
            const double Etot = m * (Q + 0.5 * length2(v)) + pendE[p];
            for (int it = 0; it < 20; ++it) {
                const Vec3 P = v * float(m) + J;
                const double internal = Etot - 0.5 * double(length2(P)) / m;
                if (internal >= 0.5 * m * Q) break;
                J *= 0.5f;
            }
            for (int a = 0; a < 3; ++a) st.impulseToImmovable[a] += pendJ[p][a] - J[a];
            const Vec3 P = v * float(m) + J;
            pendJ[p] = Vec3(); pendE[p] = 0.f;
            int i, j, k;
            if (!cellOf(s.pos[p], i, j, k)) {
                st.outEnergy += Etot; st.outMass += m;
                for (int a = 0; a < 3; ++a) st.outMom[a] += P[a];
                continue;
            }
            // Products go into the particle's own cell (as gas trapped in the solid if a casing
            // particle still covers its centre; it is released when the cell uncovers). Moving them
            // to a neighbour instead would pack several cells' worth of products into one.
            const size_t target = g.index(i, j, k);
            g.q[GV_RHO][target] += float(m / V);
            g.q[GV_MX][target] += float(P.x / V);
            g.q[GV_MY][target] += float(P.y / V);
            g.q[GV_MZ][target] += float(P.z / V);
            g.q[GV_E][target] += float(Etot / V);
            g.q[GV_RY][target] += float(m / V);
            if (g.type[target] == GasGrid::CELL_VOID) g.type[target] = GasGrid::CELL_FLUID;
            forceBrick(target);
        }
        burnedNow.clear();
    }

    void burnDue(Simulation& sim) {
        ParticleStore& s = sim.store();
        const double tNow = sim.time();
        while (burnNext < burns.size() && burns[burnNext].t <= tNow + 1e-12) {
            const uint32_t p = burns[burnNext++].i;
            if (s.flags[p] & PF_DEAD) continue;
            s.flags[p] = uint8_t(s.flags[p] | PF_DEAD); // keeps PF_EXPLOSIVE: Simulation books it as converted to gas
            burnedNow.push_back(p);
            ++st.burned;
        }
        st.pendingBurn = burns.size() - burnNext;
    }

    // Residual work-ledger energy and undelivered impulses of removed particles go back to the gas.
    void settleLedger(Simulation& sim) {
        ParticleStore& s = sim.store();
        for (uint32_t p : pendList) {
            if (s.flags[p] & PF_DEAD) {
                // removed (left the arena / killed): its undelivered impulse returns to the gas
                const int32_t c = srcCell[p];
                if (c >= 0 && size_t(c) < g.n && g.type[c] == GasGrid::CELL_FLUID) {
                    const float V = g.dx * g.dx * g.dx;
                    g.q[GV_MX][c] += pendJ[p].x / V; g.q[GV_MY][c] += pendJ[p].y / V; g.q[GV_MZ][c] += pendJ[p].z / V;
                    st.energyUnreturned += returnEnergy(c, pendE[p]);
                } else {
                    for (int a = 0; a < 3; ++a) st.unassignedMom[a] += pendJ[p][a]; // left the gas, never delivered
                    st.energyUnreturned += pendE[p];
                }
                pendJ[p] = Vec3(); pendE[p] = 0.f;
                continue;
            }
            // energy still owed for the impulse that is carried over
            const float m = s.mass[p];
            const float owed = m > 0.f ? dot(pendJ[p], s.vel[p]) : 0.f;
            const double residual = double(pendE[p]) - owed;
            if (std::fabs(residual) > 0.0) {
                const double left = returnEnergy(srcCell[p], residual);
                st.energyReturned += residual - left;
                st.energyUnreturned += left;
            }
            pendE[p] = owed;
        }
    }

    // Fixed / sleeping receivers: impulse goes to the immovable world (or wakes the particle).
    void finishPending(Simulation& sim) {
        ParticleStore& s = sim.store();
        const int n = (int)s.size();
        const float wakeDv = 0.01f * std::max(0.1f, sim.settings().wakeSpeed);
        pendList.clear();
        for (int p = 0; p < n; ++p) {
            if (length2(pendJ[p]) <= 0.f && pendE[p] == 0.f) continue;
            if (s.flags[p] & PF_DEAD) { pendList.push_back(uint32_t(p)); continue; }
            if (s.flags[p] & PF_FIXED) {
                for (int a = 0; a < 3; ++a) st.impulseToImmovable[a] += pendJ[p][a];
                st.energyUnreturned += returnEnergy(srcCell[p], pendE[p]);
                pendJ[p] = Vec3(); pendE[p] = 0.f;
                continue;
            }
            if (!s.awake[p]) {
                const float m = s.mass[p];
                if (m > 0.f && length(pendJ[p]) / m > wakeDv) {
                    s.awake[p] = 1;
                    s.force[p] = Vec3();
                    role[p] |= 4;
                } else {
                    for (int a = 0; a < 3; ++a) st.impulseToImmovable[a] += pendJ[p][a];
                    st.energyUnreturned += returnEnergy(srcCell[p], pendE[p]);
                    pendJ[p] = Vec3(); pendE[p] = 0.f;
                    continue;
                }
            }
            pendList.push_back(uint32_t(p));
        }
    }

    // Full-grid totals are only summed when somebody asks for them.
    void ensureTotals() const {
        if (!totalsDirty) return;
        g.totals(st.mass, st.momentum, st.energy, st.productsMass);
        totalsDirty = false;
    }

    float peakOver() const {
        std::vector<float> part(size_t(maxThreads()) + 1, 0.f);
        const int nb = g.bx * g.by * g.bz;
        parallelChunks(nb, 64, [&](int b0, int b1, int t) {
            float m = 0.f;
            for (int b = b0; b < b1; ++b) {
                if (g.useActivity && !g.brickActive[b]) continue;
                const int bi = b % g.bx, bj = (b / g.bx) % g.by, bk = b / (g.bx * g.by);
                const int i0 = bi * GasGrid::kBrick, j0 = bj * GasGrid::kBrick, k0 = bk * GasGrid::kBrick;
                const int i1 = std::min(g.nx, i0 + GasGrid::kBrick), j1 = std::min(g.ny, j0 + GasGrid::kBrick),
                          k1 = std::min(g.nz, k0 + GasGrid::kBrick);
                for (int k = k0; k < k1; ++k)
                    for (int j = j0; j < j1; ++j)
                        for (int i = i0; i < i1; ++i) {
                            const size_t c = g.index(i, j, k);
                            if (g.type[c] != GasGrid::CELL_FLUID) continue;
                            m = std::max(m, g.pressureAt(c) - g.pAmb);
                        }
            }
            part[t] = std::max(part[t], m);
        });
        float m = 0.f;
        for (float v : part) m = std::max(m, v);
        return m;
    }

    // ---------------------------------------------------------------- one gas update over dtU
    void update(Simulation& sim, double dtU) {
        const auto t0 = std::chrono::steady_clock::now();
        ParticleStore& s = sim.store();
        const size_t n = s.size();
        if (pendJ.size() != n) {
            pendJ.resize(n, Vec3()); pendE.resize(n, 0.f); srcCell.resize(n, -1); bHalf.resize(n, 0.f); role.resize(n, 0);
            cumJ.resize(n, Vec3());
        }
        settleLedger(sim);
        burnDue(sim);
        rasterize(sim);
        transitions(sim);
        depositBurned(sim);
        fillVoids();
        allocateRecords();
        crossings(sim);
        receivers(sim);
        const auto t1 = std::chrono::steady_clock::now();
        // gas
        g.led = GasGrid::Ledger{};
        const float extra = 1.25f * maxRecvSpeed;
        const int subs = g.advance(dtU, cfl, extra);
        const auto t2 = std::chrono::steady_clock::now();
        // exchange
        distribute(sim);
        size_t pc = 0;
        pointCoupling(sim, dtU, pc);
        finishPending(sim);
        // ledgers
        st.outMass += g.led.outMass; st.outEnergy += g.led.outEnergy;
        for (int a = 0; a < 3; ++a) {
            st.outMom[a] += g.led.outMom[a];
            st.unassignedMom[a] += g.led.unassignedMom[a];
        }
        st.unassignedEnergy += g.led.unassignedEnergy;
        st.floorMass += g.led.floorMass; st.floorEnergy += g.led.floorEnergy;
        // next stable step
        g.updateActivity(false);
        const float smax = g.maxWaveSpeed() + extra;
        dtGasMax = cfl * g.dx / smax;
        rem = dtU;
        totalsDirty = true;
        double pj[3] = {0, 0, 0}, pw = 0;
        for (uint32_t p : pendList) { pj[0] += pendJ[p].x; pj[1] += pendJ[p].y; pj[2] += pendJ[p].z; pw += pendE[p]; }
        for (int a = 0; a < 3; ++a) st.pendingImpulse[a] = pj[a];
        st.pendingWork = pw;
        st.peakOverpressure = peakOver();
        size_t solid = 0, recv = 0;
        for (uint8_t t : g.type) solid += t == GasGrid::CELL_SOLID;
        for (size_t p = 0; p < n; ++p) recv += role[p] & 1;
        st.solidCells = solid;
        st.receivers = recv;
        st.pointCoupled = pc;
        st.dtGas = dtGasMax;
        st.lastInterval = float(dtU);
        ++st.updates;
        st.substeps += subs;
        const auto t3 = std::chrono::steady_clock::now();
        st.couplingMs += std::chrono::duration<double, std::milli>((t1 - t0) + (t3 - t2)).count();
        st.gasMs += std::chrono::duration<double, std::milli>(t2 - t1).count();
    }

    // Work done by the air forces, booked on the actual leapfrog trajectory:
    //   W_n = F_n . (x_{n+1} - x_{n-1}) / 2 = F_n . (v_{n-1/2} dt_{n-1} + v_{n+1/2} dt_n) / 2.
    // The first half is known when F_n is applied, the second half once the particle step has
    // integrated (next call). For a free particle this equals its kinetic-energy gain; for a
    // particle held by its bonds under pressure it correctly gives ~0.
    void bookWork(double W, uint32_t p, double* a) {
        pendE[p] -= float(W);
        a[3] += W;
    }
    void finishWork(Simulation& sim) {
        if (workList.empty()) return;
        ParticleStore& s = sim.store();
        const int nl = (int)workList.size();
        const float half = 0.5f * workDt;
        std::vector<double> acc(size_t(maxThreads() + 1) * 4, 0.0);
        parallelChunks(nl, 1024, [&](int b, int e, int t) {
            double* a = &acc[size_t(t) * 4];
            for (int ii = b; ii < e; ++ii) {
                const uint32_t p = workList[ii];
                const Vec3 F = lastF[p];
                lastF[p] = Vec3();
                if (s.flags[p] & PF_DEAD) continue;
                bookWork(double(dot(F, s.vel[p])) * half, p, a);
            }
        });
        for (size_t t = 0; t < acc.size() / 4; ++t) { st.workToParticles += acc[t * 4 + 3]; st.pendingWork -= acc[t * 4 + 3]; }
        workList.clear();
    }

    // Delivers the pending impulses as forces for this particle step (dtLast = previous step).
    void deliver(Simulation& sim, float kick, float dtLast, float dt) {
        workDt = dt;
        if (pendList.empty() || kick <= 0.f) return;
        ParticleStore& s = sim.store();
        const float frac = rem > 0.0 ? float(std::min(1.0, double(kick) / rem)) : 1.f;
        rem -= kick;
        const float halfPrev = 0.5f * (dtLast > 0.f ? dtLast : dt);
        if (lastF.size() != s.size()) lastF.assign(s.size(), Vec3());
        const int nl = (int)pendList.size();
        std::vector<double> acc(size_t(maxThreads() + 1) * 4, 0.0);
        parallelChunks(nl, 1024, [&](int b, int e, int t) {
            double* a = &acc[size_t(t) * 4];
            for (int ii = b; ii < e; ++ii) {
                const uint32_t p = pendList[ii];
                if ((s.flags[p] & (PF_DEAD | PF_FIXED)) || !s.awake[p] || (role[p] & 4)) continue;
                const Vec3 dJ = pendJ[p] * frac;
                const Vec3 F = dJ * (1.f / kick);
                s.force[p] += F;
                lastF[p] = F;
                bookWork(double(dot(F, s.vel[p])) * halfPrev, p, a);
                pendJ[p] -= dJ;
                cumJ[p] += dJ;
                a[0] += dJ.x; a[1] += dJ.y; a[2] += dJ.z;
            }
        });
        for (size_t t = 0; t < acc.size() / 4; ++t) {
            st.impulseToParticles[0] += acc[t * 4 + 0]; st.impulseToParticles[1] += acc[t * 4 + 1];
            st.impulseToParticles[2] += acc[t * 4 + 2]; st.workToParticles += acc[t * 4 + 3];
            for (int a = 0; a < 3; ++a) st.pendingImpulse[a] -= acc[t * 4 + a];
            st.pendingWork -= acc[t * 4 + 3];
        }
        workList = pendList; // second half of the work is booked after the particles have moved
        for (uint32_t p : pendList) role[p] &= uint8_t(~4);
    }
};

// ---------------------------------------------------------------------------
AirSolver::AirSolver() : impl_(std::make_unique<Impl>()) {}
AirSolver::~AirSolver() = default;

bool AirSolver::build(const Scene& scene, Simulation& sim, std::string& error) {
    Impl& I = *impl_;
    I = Impl{};
    const ParticleStore& s = sim.store();
    if (s.size() == 0) { error = "no particles"; return false; }
    I.h = sim.spacing();
    if (!(I.h > 0.f)) { error = "air needs a continuum precision level"; return false; }
    const Vec3 bmin = sim.boundsMin(), bmax = sim.boundsMax();
    const Vec3 ext = bmax - bmin;
    const float extent = std::max(ext.x, std::max(ext.y, ext.z));
    const float pad = std::max(2.f * I.h, std::min(scene.air.padding, std::max(extent, 20.f * I.h)));
    Vec3 lo = bmin - Vec3(pad, pad, pad), hi = bmax + Vec3(pad, pad, pad);
    float dx = scene.air.cellSize > 0.f ? scene.air.cellSize : 2.f * I.h;
    const bool ground = sim.groundOn();
    auto counts = [&](float c, int& a, int& b, int& d) {
        Vec3 l = lo;
        if (ground) l.y = std::max(l.y, sim.groundY() - 2.f * c);
        a = std::max(4, (int)std::ceil((hi.x - l.x) / c));
        b = std::max(4, (int)std::ceil((hi.y - l.y) / c));
        d = std::max(4, (int)std::ceil((hi.z - l.z) / c));
        return size_t(a) * b * d;
    };
    int nx, ny, nz;
    const size_t cap = scene.air.cellSize > 0.f ? kMaxCellsHard : kMaxCellsAuto;
    for (int it = 0; it < 50; ++it) {
        const size_t cells = counts(dx, nx, ny, nz);
        if (cells <= cap) break;
        dx *= float(std::cbrt(double(cells) / double(cap))) * 1.002f;
    }
    if (ground) lo.y = std::max(lo.y, sim.groundY() - 2.f * dx);
    const Vec3 mid = (Vec3(lo.x, lo.y, lo.z) + hi) * 0.5f;
    Vec3 origin(mid.x - 0.5f * nx * dx, mid.y - 0.5f * ny * dx, mid.z - 0.5f * nz * dx);
    if (ground) origin.y = lo.y;
    I.g.allocate(nx, ny, nz, dx, origin, scene.air.pressure, scene.air.temperature);
    I.cover.assign(I.g.n, -1);
    const size_t nb = size_t(I.g.bx) * I.g.by * I.g.bz;
    I.brickTouched.assign(nb, 0);
    I.brickFluid.assign(nb, 0);
    if (ground) {
        const float gy = sim.groundY();
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j) {
                if (I.g.center(0, j, k).y >= gy) continue;
                for (int i = 0; i < nx; ++i) {
                    const size_t c = I.g.index(i, j, k);
                    I.g.type[c] = GasGrid::CELL_WALL;
                    for (int v = 0; v < GV_COUNT; ++v) I.g.q[v][c] = 0.f;
                }
            }
    }
    const size_t n = s.size();
    I.cumJ.assign(n, Vec3());
    I.pendJ.assign(n, Vec3()); I.pendE.assign(n, 0.f); I.srcCell.assign(n, -1); I.bHalf.assign(n, 0.f); I.role.assign(n, 0);
    // Initial solids: gas inside them is kept as dormant ambient content (released if the solid moves away).
    I.rasterize(sim);
    I.prevType = I.g.type;
    float vmax = 0.f;
    for (size_t i = 0; i < n; ++i) if (!(s.flags[i] & PF_DEAD)) vmax = std::max(vmax, length(s.vel[i]));
    const float cAmb = std::sqrt(GasEos::kGammaAir * I.g.pAmb / I.g.rhoAmb);
    I.dtGasMax = I.cfl * dx / (cAmb + 1.25f * vmax);
    I.g.activityValid = false;
    I.st.nx = nx; I.st.ny = ny; I.st.nz = nz; I.st.cell = dx; I.st.origin = origin;
    I.st.dtGas = I.dtGasMax;
    I.totalsDirty = true;
    I.on = true;
    return true;
}

bool AirSolver::active() const { return impl_->on; }

float AirSolver::maxStableDt() const { return impl_->on ? impl_->dtGasMax : 1e30f; }

void AirSolver::step(Simulation& sim, float dt) {
    Impl& I = *impl_;
    if (!I.on || dt <= 0.f) return;
    const auto tStart = std::chrono::steady_clock::now();
    const float dtLast = I.dtPrev;
    const float kick = dtLast > 0.f ? 0.5f * (dtLast + dt) : dt;
    I.dtPrev = dt;
    I.finishWork(sim); // second half of last step's air work, now that the particles have moved
    // The gas catches up to the particles' current time whenever one more particle step
    // would take it past its stable step (or a detonation is pending).
    if (I.tau > 0.0 && (I.tau + dt > I.dtGasMax || I.forceUpdate)) {
        I.update(sim, I.tau);
        I.tau = 0.0;
        I.forceUpdate = false;
    }
    I.tau += dt;
    I.deliver(sim, kick, dtLast, dt);
    I.st.stepMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tStart).count();
}

void AirSolver::detonate(Simulation& sim) {
    Impl& I = *impl_;
    if (!I.on || I.detonated) return;
    ParticleStore& s = sim.store();
    const size_t n = s.size();
    bool anyProj = false;
    for (size_t i = 0; i < n; ++i)
        if ((s.flags[i] & PF_EXPLOSIVE) && !(s.flags[i] & PF_DEAD) && (s.flags[i] & PF_PROJECTILE)) { anyProj = true; break; }
    std::vector<uint32_t> ex;
    Vec3 c(0, 0, 0);
    double m = 0;
    for (size_t i = 0; i < n; ++i) {
        const uint8_t f = s.flags[i];
        if (!(f & PF_EXPLOSIVE) || (f & PF_DEAD)) continue;
        if (anyProj && !(f & PF_PROJECTILE)) continue;
        if (sim.reactiveChargeOf(i) >= 0) continue; // reactive armour detonates on its own (Simulation::planCharge)
        ex.push_back(uint32_t(i));
        c += s.pos[i] * s.mass[i];
        m += s.mass[i];
    }
    if (ex.empty()) return;
    I.detonated = true;
    Vec3 init = c / float(m);
    if (anyProj && sim.shot().valid) {
        // point-detonating fuze: the explosive particle nearest the nose
        const Vec3 dir = sim.shot().dir;
        float best = -1e30f;
        for (uint32_t i : ex) {
            const float sAlong = dot(s.pos[i], dir);
            if (sAlong > best) { best = sAlong; init = s.pos[i]; }
        }
    }
    const double t0 = sim.time();
    I.burns.clear();
    for (uint32_t i : ex) I.burns.push_back({i, t0 + double(length(s.pos[i] - init)) / GasEos::kDetVel});
    std::sort(I.burns.begin(), I.burns.end(), [](const Impl::Burn& a, const Impl::Burn& b) { return a.t < b.t; });
    I.burnNext = 0;
    I.st.pendingBurn = I.burns.size();
    I.forceUpdate = true;
    // The detonation products are far faster than the air: cap the next particle step.
    const float cCV = 4100.f;
    float vmax = 0.f;
    for (uint32_t i : ex) vmax = std::max(vmax, length(s.vel[i]));
    I.dtGasMax = std::min(I.dtGasMax, I.cfl * I.g.dx / (cCV + 1.25f * vmax + 2000.f));
}

AirSolver::Slice AirSolver::slice(float worldY) const {
    Slice sl;
    const Impl& I = *impl_;
    if (!I.on) return sl;
    const GasGrid& g = I.g;
    const int j = std::clamp(int((worldY - g.origin.y) / g.dx), 0, g.ny - 1);
    sl.nx = g.nx; sl.nz = g.nz; sl.cell = g.dx;
    sl.origin = Vec3(g.origin.x, g.origin.y + (j + 0.5f) * g.dx, g.origin.z);
    sl.pressure.resize(size_t(g.nx) * g.nz);
    for (int k = 0; k < g.nz; ++k)
        for (int i = 0; i < g.nx; ++i) {
            const size_t c = g.index(i, j, k);
            sl.pressure[size_t(k) * g.nx + i] = g.type[c] == GasGrid::CELL_FLUID ? g.pressureAt(c) : -1.f;
        }
    return sl;
}

double AirSolver::gasEnergy() const {
    if (!impl_->on) return 0.0;
    impl_->ensureTotals();
    return impl_->st.energy;
}
float AirSolver::peakOverpressure() const { return impl_->on ? impl_->st.peakOverpressure : 0.f; }
const AirSolver::Stats& AirSolver::stats() const {
    if (impl_->on) impl_->ensureTotals();
    return impl_->st;
}
const GasGrid* AirSolver::grid() const { return impl_->on ? &impl_->g : nullptr; }

bool AirSolver::probe(const Vec3& p, float& pressure, float& density, Vec3& velocity, float& Y) const {
    const Impl& I = *impl_;
    int i, j, k;
    if (!I.on || !I.cellOf(p, i, j, k)) return false;
    const size_t c = I.g.index(i, j, k);
    if (I.g.type[c] != GasGrid::CELL_FLUID) return false;
    I.g.primitive(c, density, velocity, pressure, Y);
    return true;
}

const std::vector<Vec3>& AirSolver::particleImpulse() const { return impl_->cumJ; }

float AirSolver::probePressure(const Vec3& p) const {
    float pr, r, Y;
    Vec3 u;
    return probe(p, pr, r, u, Y) ? pr : -1.f;
}

} // namespace ap
