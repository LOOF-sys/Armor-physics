// ShellGen: turns a closed surface (e.g. the outer skin of a game/visual tank model) into
// closed armour solids of prescribed thickness, one OBJ object per armour region.
//
//   ShellGen <input.txt> <output.obj> [threads]
//
// Pipeline
//   1. Nodes of a regular grid (spacing h) are classified "solid" by the winding number of the
//      closed surface (exact scanline crossings along z). In "fill" mode the solid is instead
//      everything not reachable from the grid boundary (cavities are filled; "plug" triangles
//      block the flood, e.g. across a gun port), and only triangles on the outer boundary count
//      as armour faces. In "sheet" mode every node is solid and depth = unsigned distance, which
//      thickens open surfaces.
//   2. Each solid node takes the exact Euclidean distance to the nearest armour triangle and that
//      triangle's region. A region is a list of layers (depthEnd, label): the node belongs to the
//      first layer whose depthEnd exceeds its depth (label 0 = hollow / opening). So every point
//      of the solid within the plate thickness of its nearest outer face is armour of that face's
//      plate, which partitions corners along the bisector with no gaps or overlaps.
//   3. Multi-label surface nets: a vertex per grid cell with a label change (mean of the edge
//      crossings, placed with the distance field, so flat plates come out exactly flat), one quad
//      per grid edge whose end labels differ. Interfaces are shared, so neighbouring plates have
//      identical boundary vertices and every object is closed.
//   4. Quadric half-edge-collapse simplification of the joint mesh, slab by slab (bounded memory),
//      keeping region boundaries as feature lines and their junctions fixed, with link-condition
//      and normal-flip checks. Flat plates collapse to a few triangles; curved castings keep the
//      triangles needed for the given tolerance.
//
// Input (text, whitespace separated, indices 0-based):
//   h <spacing m>                mode solid|fill|sheet      tol <QEM tolerance m>   slab <cell layers per QEM slab>
//   label <id>=1.. <name> <material with _ for spaces>
//   region <id> <nLayers> <depthEnd label>...        (layers in increasing depthEnd)
//   v <x> <y> <z>
//   f <a> <b> <c> <region> <role>                  role 0 = surface, 1 = plug (blocks flood, armour face),
//                                                  2 = winding only (closes the solid, never an armour face)
//   end
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <queue>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

struct V3 {
    double x = 0, y = 0, z = 0;
    V3() = default;
    V3(double a, double b, double c) : x(a), y(b), z(c) {}
    double operator[](int i) const { return i == 0 ? x : (i == 1 ? y : z); }
    double& operator[](int i) { return i == 0 ? x : (i == 1 ? y : z); }
};
inline V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V3 operator*(V3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double len(V3 a) { return std::sqrt(dot(a, a)); }

struct Layer { double depthEnd; int label; };
struct Tri { int v[3]; int region; int role; };

enum class Mode { Solid, Fill, Sheet };

struct Input {
    double h = 0.01, tol = 5e-4;
    int slab = 48;
    std::string debugDir;          // writes flood-fill slice images (PGM) when set
    double closeR = 0;             // fill mode: walls are dilated by this radius for the flood (seals small gaps)
    Mode mode = Mode::Solid;
    std::map<int, std::pair<std::string, std::string>> labels; // id -> (name, material)
    std::map<int, std::vector<Layer>> regions;
    std::vector<V3> verts;
    std::vector<Tri> tris;
};

bool parse(const char* path, Input& in) {
    std::ifstream f(path);
    if (!f) { std::fprintf(stderr, "cannot open %s\n", path); return false; }
    std::string tok;
    while (f >> tok) {
        if (tok == "h") f >> in.h;
        else if (tok == "tol") f >> in.tol;
        else if (tok == "slab") f >> in.slab;
        else if (tok == "debug") f >> in.debugDir;
        else if (tok == "close") f >> in.closeR;
        else if (tok == "mode") {
            std::string m; f >> m;
            in.mode = m == "fill" ? Mode::Fill : (m == "sheet" ? Mode::Sheet : Mode::Solid);
        } else if (tok == "label") {
            int id; std::string name, mat; f >> id >> name >> mat;
            for (char& c : mat) if (c == '_') c = ' ';
            in.labels[id] = {name, mat};
        } else if (tok == "region") {
            int id, n; f >> id >> n;
            std::vector<Layer> L(n);
            for (auto& l : L) f >> l.depthEnd >> l.label;
            in.regions[id] = L;
        } else if (tok == "v") {
            V3 p; f >> p.x >> p.y >> p.z; in.verts.push_back(p);
        } else if (tok == "f") {
            Tri t; f >> t.v[0] >> t.v[1] >> t.v[2] >> t.region >> t.role; in.tris.push_back(t);
        } else if (tok == "end") break;
        else if (tok[0] == '#') std::getline(f, tok);
        else { std::fprintf(stderr, "unknown token %s\n", tok.c_str()); return false; }
    }
    return true;
}

// Closest distance from p to triangle abc (Ericson, Real-Time Collision Detection 5.1.5).
double pointTriDist2(V3 p, V3 a, V3 b, V3 c) {
    const V3 ab = b - a, ac = c - a, ap = p - a;
    const double d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return dot(ap, ap);
    const V3 bp = p - b;
    const double d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return dot(bp, bp);
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) { const V3 q = a + ab * (d1 / (d1 - d3)); return dot(p - q, p - q); }
    const V3 cp = p - c;
    const double d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return dot(cp, cp);
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) { const V3 q = a + ac * (d2 / (d2 - d6)); return dot(p - q, p - q); }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
        const V3 q = b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
        return dot(p - q, p - q);
    }
    const double den = 1.0 / (va + vb + vc);
    const V3 q = a + ab * (vb * den) + ac * (vc * den);
    return dot(p - q, p - q);
}

struct Bits {
    std::vector<uint64_t> w;
    void resize(size_t n) { w.assign((n + 63) / 64, 0); }
    bool get(size_t i) const { return (w[i >> 6] >> (i & 63)) & 1; }
    void set(size_t i) { w[i >> 6] |= uint64_t(1) << (i & 63); }
};

double secondsSince(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

// ------------------------------------------------------------------------------------------------
struct Gen {
    Input& in;
    int threads;
    V3 o;                      // grid origin (node 0,0,0)
    int nx = 0, ny = 0, nz = 0;
    double band = 0;           // distances are exact up to this value
    std::vector<V3> tn;        // unit triangle normals
    std::vector<int> distTris; // triangles that are armour faces
    // winding columns (Solid / Fill)
    std::vector<uint32_t> colStart; // CSR, size nx*ny+1
    std::vector<float> colZ;
    std::vector<int> colPrefix;     // winding just above crossing k (sorted per column)
    Bits outside;                   // Fill mode
    std::vector<std::vector<int>> layerTris;

    // output of surface nets
    std::vector<V3> P;              // all vertices
    struct Face { int v[3]; int a, b; };
    std::vector<Face> finalFaces;

    explicit Gen(Input& i, int t) : in(i), threads(t) {}

    size_t nid(int i, int j, int k) const { return (size_t(k) * ny + j) * nx + i; }

    int layerIndexOf(int region, double d) const {
        auto it = in.regions.find(region);
        if (it == in.regions.end()) return -1;
        const auto& L = it->second;
        for (int li = 0; li < (int)L.size(); ++li)
            if (d < L[li].depthEnd) return li;
        return (int)L.size(); // deeper than all layers
    }
    int labelOf(int region, double d) const {
        auto it = in.regions.find(region);
        if (it == in.regions.end()) return 0;
        const auto& L = it->second;
        for (const Layer& l : L)
            if (d < l.depthEnd) return l.label;
        return 0;
    }
    double layerEnd(int region, int li) const {
        const auto& L = in.regions.at(region);
        if (li < 0) return 0;
        if (li >= (int)L.size()) return 1e30;
        return L[li].depthEnd;
    }

    void setupGrid() {
        V3 lo(1e30, 1e30, 1e30), hi(-1e30, -1e30, -1e30);
        for (const Tri& t : in.tris)
            for (int k = 0; k < 3; ++k) {
                const V3& p = in.verts[t.v[k]];
                for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], p[a]); hi[a] = std::max(hi[a], p[a]); }
            }
        double maxDepth = 0;
        for (auto& [id, L] : in.regions)
            for (const Layer& l : L)
                if (l.depthEnd < 1e9) maxDepth = std::max(maxDepth, l.depthEnd);
        band = maxDepth + 2.5 * in.h;
        const double margin = 3 * in.h + (in.mode == Mode::Sheet ? maxDepth : 0.0);
        o = lo - V3(margin, margin, margin);
        nx = int(std::ceil((hi.x - lo.x + 2 * margin) / in.h)) + 1;
        ny = int(std::ceil((hi.y - lo.y + 2 * margin) / in.h)) + 1;
        nz = int(std::ceil((hi.z - lo.z + 2 * margin) / in.h)) + 1;
        std::printf("grid %d x %d x %d = %.1f M nodes, h = %.4f m, band %.4f m\n", nx, ny, nz,
                    double(nx) * ny * nz * 1e-6, in.h, band);
        tn.resize(in.tris.size());
        for (size_t t = 0; t < in.tris.size(); ++t) {
            const V3 a = in.verts[in.tris[t].v[0]], b = in.verts[in.tris[t].v[1]], c = in.verts[in.tris[t].v[2]];
            const V3 n = cross(b - a, c - a);
            const double l = len(n);
            tn[t] = l > 0 ? n * (1.0 / l) : V3(0, 0, 0);
        }
    }

    // Scanline crossings of the closed surface (roles 0 and 2) with every vertical node column.
    void buildColumns() {
        const size_t ncol = size_t(nx) * ny;
        std::vector<uint32_t> cnt(ncol + 1, 0);
        const double jx = 1.234567e-4 * in.h, jy = 2.718281e-4 * in.h; // tie breaking
        auto forEachHit = [&](auto&& fn) {
            for (size_t t = 0; t < in.tris.size(); ++t) {
                const Tri& T = in.tris[t];
                if (T.role == 1) continue;
                const V3 A = in.verts[T.v[0]], B = in.verts[T.v[1]], C = in.verts[T.v[2]];
                const double d = (B.x - A.x) * (C.y - A.y) - (C.x - A.x) * (B.y - A.y);
                if (std::fabs(d) < 1e-18) continue;
                const int i0 = std::max(0, (int)std::ceil((std::min({A.x, B.x, C.x}) - o.x - jx) / in.h));
                const int i1 = std::min(nx - 1, (int)std::floor((std::max({A.x, B.x, C.x}) - o.x - jx) / in.h));
                const int j0 = std::max(0, (int)std::ceil((std::min({A.y, B.y, C.y}) - o.y - jy) / in.h));
                const int j1 = std::min(ny - 1, (int)std::floor((std::max({A.y, B.y, C.y}) - o.y - jy) / in.h));
                for (int j = j0; j <= j1; ++j)
                    for (int i = i0; i <= i1; ++i) {
                        const double px = o.x + i * in.h + jx, py = o.y + j * in.h + jy;
                        const double l1 = ((px - A.x) * (C.y - A.y) - (C.x - A.x) * (py - A.y)) / d;
                        const double l2 = ((B.x - A.x) * (py - A.y) - (px - A.x) * (B.y - A.y)) / d;
                        if (l1 < 0 || l2 < 0 || l1 + l2 > 1) continue;
                        const double z = A.z + l1 * (B.z - A.z) + l2 * (C.z - A.z);
                        // going up through a face whose normal points down = entering
                        fn(size_t(j) * nx + i, float(z), d > 0 ? -1 : +1);
                    }
            }
        };
        forEachHit([&](size_t col, float, int) { cnt[col + 1]++; });
        colStart.assign(ncol + 1, 0);
        for (size_t c = 0; c < ncol; ++c) colStart[c + 1] = colStart[c] + cnt[c + 1];
        colZ.assign(colStart[ncol], 0.f);
        std::vector<int8_t> colS(colStart[ncol], 0);
        std::vector<uint32_t> fill(colStart.begin(), colStart.end() - 1);
        forEachHit([&](size_t col, float z, int s) { colZ[fill[col]] = z; colS[fill[col]] = int8_t(s); fill[col]++; });
        colPrefix.assign(colZ.size(), 0);
        long bad = 0;
        for (size_t c = 0; c < ncol; ++c) {
            const uint32_t b = colStart[c], e = colStart[c + 1];
            std::vector<std::pair<float, int8_t>> v;
            for (uint32_t k = b; k < e; ++k) v.push_back({colZ[k], colS[k]});
            std::sort(v.begin(), v.end(), [](auto& p, auto& q) { return p.first < q.first; });
            int w = 0;
            for (uint32_t k = b; k < e; ++k) { colZ[k] = v[k - b].first; w += v[k - b].second; colPrefix[k] = w; }
            if (w != 0) ++bad;
        }
        std::printf("columns: %zu crossings, %ld columns with non-zero net winding (open surface)\n", colZ.size(), bad);
    }

    bool insideWinding(int i, int j, double z) const {
        const size_t c = size_t(j) * nx + i;
        const uint32_t b = colStart[c], e = colStart[c + 1];
        if (b == e) return false;
        const float* z0 = colZ.data() + b;
        const int n = int(std::upper_bound(z0, z0 + (e - b), float(z)) - z0);
        return n > 0 && colPrefix[b + n - 1] > 0;
    }

    void floodFill() {
        const size_t N = size_t(nx) * ny * nz;
        Bits blocked; blocked.resize(N);
        outside.resize(N);
        // inside0 + plugs -> blocked
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i)
                    if (insideWinding(i, j, o.z + k * in.h)) blocked.set(nid(i, j, k));
        long plugNodes = 0;
        for (size_t t = 0; t < in.tris.size(); ++t) {
            if (in.tris[t].role != 1) continue;
            const V3 A = in.verts[in.tris[t].v[0]], B = in.verts[in.tris[t].v[1]], C = in.verts[in.tris[t].v[2]];
            const double r = 0.6 * in.h;
            int lo[3], hi[3];
            for (int a = 0; a < 3; ++a) {
                lo[a] = std::max(0, (int)std::floor((std::min({A[a], B[a], C[a]}) - r - o[a]) / in.h));
                hi[a] = std::min((a == 0 ? nx : a == 1 ? ny : nz) - 1, (int)std::ceil((std::max({A[a], B[a], C[a]}) + r - o[a]) / in.h));
            }
            for (int k = lo[2]; k <= hi[2]; ++k)
                for (int j = lo[1]; j <= hi[1]; ++j)
                    for (int i = lo[0]; i <= hi[0]; ++i) {
                        const V3 p(o.x + i * in.h, o.y + j * in.h, o.z + k * in.h);
                        if (pointTriDist2(p, A, B, C) <= r * r && !blocked.get(nid(i, j, k))) { blocked.set(nid(i, j, k)); ++plugNodes; }
                    }
        }
        // Morphological closing: the flood runs against walls dilated by closeR, so gaps narrower
        // than ~2 closeR (vision slots, pistol ports, seams) can't let it into the casting; the
        // outside is then grown back by the same distance against the real walls.
        const int nClose = in.closeR > 0 ? (int)std::ceil(in.closeR / in.h) : 0;
        Bits wall = blocked;
        auto dilate = [&](Bits& b) {
            Bits nb = b;
            for (int k = 1; k < nz - 1; ++k)
                for (int j = 1; j < ny - 1; ++j)
                    for (int i = 1; i < nx - 1; ++i) {
                        const size_t n = nid(i, j, k);
                        if (b.get(n)) continue;
                        if (b.get(n - 1) || b.get(n + 1) || b.get(n - nx) || b.get(n + nx) || b.get(n - size_t(nx) * ny) ||
                            b.get(n + size_t(nx) * ny))
                            nb.set(n);
                    }
            b = nb;
        };
        for (int s = 0; s < nClose; ++s) dilate(wall);
        // seed: boundary nodes
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i)
                    if ((i == 0 || j == 0 || k == 0 || i == nx - 1 || j == ny - 1 || k == nz - 1) && !wall.get(nid(i, j, k)))
                        outside.set(nid(i, j, k));
        int pass = 0;
        for (bool changed = true; changed && pass < 400; ++pass) {
            changed = false;
            for (int k = 1; k < nz - 1; ++k)
                for (int j = 1; j < ny - 1; ++j)
                    for (int i = 1; i < nx - 1; ++i) {
                        const size_t n = nid(i, j, k);
                        if (outside.get(n) || wall.get(n)) continue;
                        if (outside.get(n - 1) || outside.get(n - nx) || outside.get(n - size_t(nx) * ny)) { outside.set(n); changed = true; }
                    }
            for (int k = nz - 2; k >= 1; --k)
                for (int j = ny - 2; j >= 1; --j)
                    for (int i = nx - 2; i >= 1; --i) {
                        const size_t n = nid(i, j, k);
                        if (outside.get(n) || wall.get(n)) continue;
                        if (outside.get(n + 1) || outside.get(n + nx) || outside.get(n + size_t(nx) * ny)) { outside.set(n); changed = true; }
                    }
        }
        for (int s = 0; s < nClose; ++s) { // grow back against the real walls
            Bits grown = outside;
            dilate(grown);
            for (size_t w = 0; w < outside.w.size(); ++w) outside.w[w] = grown.w[w] & ~blocked.w[w];
        }
        size_t solid = 0;
        for (size_t n = 0; n < N; ++n) solid += !outside.get(n);
        if (!in.debugDir.empty()) { // 0 outside, 128 skin/plug, 255 filled
            auto val = [&](int i, int j, int k) -> unsigned char {
                const size_t n = nid(i, j, k);
                return outside.get(n) ? 0 : (blocked.get(n) ? 128 : 255);
            };
            for (int k = 0; k < nz; k += std::max(1, nz / 12)) {
                char fn[512]; std::snprintf(fn, sizeof fn, "%s/z_%03d.pgm", in.debugDir.c_str(), k);
                std::FILE* f = std::fopen(fn, "wb"); if (!f) continue;
                std::fprintf(f, "P5 %d %d 255\n", nx, ny);
                for (int j = ny - 1; j >= 0; --j) for (int i = 0; i < nx; ++i) std::fputc(val(i, j, k), f);
                std::fclose(f);
            }
            {
                char fn[512]; std::snprintf(fn, sizeof fn, "%s/grid_%dx%dx%d.raw", in.debugDir.c_str(), nx, ny, nz);
                std::FILE* f = std::fopen(fn, "wb");
                if (f) {
                    for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) std::fputc(val(i, j, k), f);
                    std::fclose(f);
                }
            }
            for (int i = 0; i < nx; i += std::max(1, nx / 8)) {
                char fn[512]; std::snprintf(fn, sizeof fn, "%s/x_%03d.pgm", in.debugDir.c_str(), i);
                std::FILE* f = std::fopen(fn, "wb"); if (!f) continue;
                std::fprintf(f, "P5 %d %d 255\n", ny, nz);
                for (int k = nz - 1; k >= 0; --k) for (int j = 0; j < ny; ++j) std::fputc(val(i, j, k), f);
                std::fclose(f);
            }
        }
        std::printf("flood fill: %d passes, %ld plug nodes, %.2f M solid nodes\n", pass, plugNodes, solid * 1e-6);
    }

    bool isOutsideNode(V3 p) const {
        const int i = (int)std::lround((p.x - o.x) / in.h), j = (int)std::lround((p.y - o.y) / in.h), k = (int)std::lround((p.z - o.z) / in.h);
        if (i < 0 || j < 0 || k < 0 || i >= nx || j >= ny || k >= nz) return true;
        return outside.get(nid(i, j, k));
    }

    void pickDistanceTriangles() {
        distTris.clear();
        long inner = 0;
        for (size_t t = 0; t < in.tris.size(); ++t) {
            const Tri& T = in.tris[t];
            if (T.role == 2) continue;
            if (in.mode == Mode::Fill && T.role == 0) {
                const V3 c = (in.verts[T.v[0]] + in.verts[T.v[1]] + in.verts[T.v[2]]) * (1.0 / 3.0);
                bool outer = false;
                for (double s : {1.0, 1.5, 2.5, 3.5})
                    if (isOutsideNode(c + tn[t] * (s * in.h))) { outer = true; break; }
                if (!outer) { ++inner; continue; }
            }
            distTris.push_back(int(t));
        }
        std::printf("armour faces: %zu triangles (%ld interior triangles skipped)\n", distTris.size(), inner);
        layerTris.assign(nz, {});
        for (int t : distTris) {
            const Tri& T = in.tris[t];
            double zl = 1e30, zh = -1e30;
            for (int k = 0; k < 3; ++k) { zl = std::min(zl, in.verts[T.v[k]].z); zh = std::max(zh, in.verts[T.v[k]].z); }
            const int k0 = std::max(0, (int)std::floor((zl - band - o.z) / in.h));
            const int k1 = std::min(nz - 1, (int)std::ceil((zh + band - o.z) / in.h));
            for (int k = k0; k <= k1; ++k) layerTris[k].push_back(t);
        }
    }

    struct LayerData {
        int k = -1;
        std::vector<float> dist, dist2;     // nearest armour face, nearest face of another region
        std::vector<int16_t> region, region2;
        std::vector<uint8_t> solid, label;
    };

    void computeLayer(int k, LayerData& L) const {
        const size_t n = size_t(nx) * ny;
        L.k = k;
        L.dist.assign(n, float(band));
        L.region.assign(n, -1);
        L.dist2.assign(n, float(band));
        L.region2.assign(n, -1);
        L.solid.assign(n, 0);
        L.label.assign(n, 0);
        const double z = o.z + k * in.h;
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                bool s;
                if (in.mode == Mode::Sheet) s = true;
                else if (in.mode == Mode::Fill) s = !outside.get(nid(i, j, k));
                else s = insideWinding(i, j, z);
                L.solid[size_t(j) * nx + i] = s;
            }
        for (int t : layerTris[k]) {
            const Tri& T = in.tris[t];
            const V3 A = in.verts[T.v[0]], B = in.verts[T.v[1]], C = in.verts[T.v[2]];
            const V3 nrm = tn[t];
            const int i0 = std::max(0, (int)std::floor((std::min({A.x, B.x, C.x}) - band - o.x) / in.h));
            const int i1 = std::min(nx - 1, (int)std::ceil((std::max({A.x, B.x, C.x}) + band - o.x) / in.h));
            const int j0 = std::max(0, (int)std::floor((std::min({A.y, B.y, C.y}) - band - o.y) / in.h));
            const int j1 = std::min(ny - 1, (int)std::ceil((std::max({A.y, B.y, C.y}) + band - o.y) / in.h));
            for (int j = j0; j <= j1; ++j)
                for (int i = i0; i <= i1; ++i) {
                    const size_t q = size_t(j) * nx + i;
                    const V3 p(o.x + i * in.h, o.y + j * in.h, z);
                    // keep the nearest face (dist, region) and the nearest face of any other region (dist2, region2)
                    const double lim = T.region == L.region[q] ? L.dist[q] : L.dist2[q];
                    if (std::fabs(dot(nrm, p - A)) >= lim) continue; // plane is already farther
                    const double dd = std::sqrt(pointTriDist2(p, A, B, C));
                    if (dd >= lim) continue;
                    const int16_t r = int16_t(T.region);
                    if (r == L.region[q]) L.dist[q] = float(dd);
                    else if (dd < L.dist[q]) {
                        L.dist2[q] = L.dist[q]; L.region2[q] = L.region[q];
                        L.dist[q] = float(dd); L.region[q] = r;
                    } else { L.dist2[q] = float(dd); L.region2[q] = r; }
                }
        }
        for (size_t q = 0; q < n; ++q)
            if (L.solid[q] && L.region[q] >= 0) L.label[q] = uint8_t(labelOf(L.region[q], L.dist[q]));
    }

    // Membership of node q in layer li of region R: negative inside. It is the max of
    //   s                 signed distance to the skin (inside the solid),
    //   d_R - end, start - d_R   depth within the layer,
    //   d_R - d_other     nearer to R's faces than to any other region's (bisector between plates),
    // all exact distances, so every interface is placed on its true surface (planes stay planes).
    double membership(const LayerData& L, size_t q, int R, int li) const {
        const double s = L.solid[q] ? -double(L.dist[q]) : double(L.dist[q]);
        double dR, dO;
        if (L.region[q] == R) { dR = L.dist[q]; dO = L.region2[q] >= 0 ? L.dist2[q] : band; }
        else { dO = L.dist[q]; dR = L.region2[q] == R ? double(L.dist2[q]) : band; }
        const double e = layerEnd(R, li), b = layerEnd(R, li - 1);
        double m = std::max(dR - e, b - dR);
        m = std::max(m, dR - dO);
        if (in.mode != Mode::Sheet) m = std::max(m, s);
        return m;
    }

    // Fraction along the edge from node A to node B where the label changes.
    double crossT(const LayerData& LA, size_t qa, const LayerData& LB, size_t qb) const {
        const int la = LA.label[qa];
        const bool useA = la != 0;
        const LayerData& LK = useA ? LA : LB;
        const size_t qk = useA ? qa : qb;
        const int R = LK.region[qk];
        if (R < 0) return 0.5;
        const int li = layerIndexOf(R, LK.dist[qk]);
        const double ma = membership(LA, qa, R, li), mb = membership(LB, qb, R, li);
        if ((ma < 0) == (mb < 0) || std::fabs(ma - mb) < 1e-15) return 0.5;
        return std::min(1.0, std::max(0.0, ma / (ma - mb)));
    }

    // ---------------------------------------------------------------- QEM
    struct Quadric {
        double a[10] = {0};
        void addPlane(V3 n, double d, double w) { // n.p + d = 0
            const double v[4] = {n.x, n.y, n.z, d};
            int k = 0;
            for (int i = 0; i < 4; ++i)
                for (int j = i; j < 4; ++j) a[k++] += w * v[i] * v[j];
        }
        void add(const Quadric& q) { for (int i = 0; i < 10; ++i) a[i] += q.a[i]; }
        double eval(V3 p) const {
            const double v[4] = {p.x, p.y, p.z, 1};
            double s = 0;
            int k = 0;
            for (int i = 0; i < 4; ++i)
                for (int j = i; j < 4; ++j) s += a[k++] * v[i] * v[j] * (i == j ? 1 : 2);
            return s;
        }
    };

    void simplifySlab(std::vector<Face>& faces, const std::unordered_set<int>& lockedGlobal) {
        if (faces.empty()) return;
        // local indexing
        std::unordered_map<int, int> loc;
        std::vector<int> glob;
        for (Face& f : faces)
            for (int& v : f.v) {
                auto it = loc.find(v);
                if (it == loc.end()) { it = loc.emplace(v, (int)glob.size()).first; glob.push_back(v); }
                v = it->second;
            }
        const int nv = (int)glob.size(), nf = (int)faces.size();
        std::vector<std::vector<int>> vf(nv);
        for (int f = 0; f < nf; ++f)
            for (int v : faces[f].v) vf[v].push_back(f);
        std::vector<uint8_t> alive(nf, 1), vdead(nv, 0), locked(nv, 0);
        for (int v = 0; v < nv; ++v) locked[v] = lockedGlobal.count(glob[v]) ? 1 : 0;
        auto pos = [&](int v) -> const V3& { return P[glob[v]]; };
        auto pairKey = [&](int f) { return faces[f].a * 4096 + faces[f].b; };
        auto faceHas = [&](int f, int v) { return faces[f].v[0] == v || faces[f].v[1] == v || faces[f].v[2] == v; };

        // per-vertex feature info: 0 free, 1 line, 2 corner
        auto classify = [&](int u, std::vector<std::pair<int, uint64_t>>* featEdges) -> int {
            std::unordered_map<int, std::vector<int>> edgeFaces;
            for (int f : vf[u])
                for (int w : faces[f].v)
                    if (w != u) edgeFaces[w].push_back(f);
            int nFeat = 0;
            uint64_t sig0 = 0;
            bool same = true;
            for (auto& [w, fl] : edgeFaces) {
                bool feat = fl.size() != 2;
                if (!feat) feat = pairKey(fl[0]) != pairKey(fl[1]);
                if (feat) {
                    std::vector<int> keys;
                    for (int f : fl) keys.push_back(pairKey(f));
                    std::sort(keys.begin(), keys.end());
                    uint64_t sig = 1469598103934665603ull;
                    for (int kk : keys) sig = (sig ^ uint64_t(kk)) * 1099511628211ull;
                    if (nFeat == 0) sig0 = sig; else if (sig != sig0) same = false;
                    ++nFeat;
                    if (featEdges) featEdges->push_back({w, sig});
                }
            }
            if (nFeat == 0) return 0;
            if (nFeat == 2 && same) return 1;
            return 2;
        };

        std::vector<Quadric> Q(nv);
        std::vector<double> nPl(nv, 0);
        for (int f = 0; f < nf; ++f) {
            const V3 a = pos(faces[f].v[0]), b = pos(faces[f].v[1]), c = pos(faces[f].v[2]);
            V3 n = cross(b - a, c - a);
            const double l = len(n);
            if (l < 1e-20) continue;
            n = n * (1.0 / l);
            for (int v : faces[f].v) { Q[v].addPlane(n, -dot(n, a), 1.0); nPl[v] += 1; }
        }
        std::vector<int> vtype(nv, 0);
        for (int v = 0; v < nv; ++v) {
            std::vector<std::pair<int, uint64_t>> fe;
            vtype[v] = classify(v, &fe);
            if (vtype[v] == 1) // constraint planes keep the feature line in place
                for (auto& [w, sig] : fe) {
                    const V3 e = pos(w) - pos(v);
                    for (int f : vf[v]) {
                        if (!faceHas(f, w)) continue;
                        const V3 a = pos(faces[f].v[0]), b = pos(faces[f].v[1]), c = pos(faces[f].v[2]);
                        V3 n = cross(e, cross(b - a, c - a));
                        const double l = len(n);
                        if (l < 1e-20) continue;
                        n = n * (1.0 / l);
                        Q[v].addPlane(n, -dot(n, pos(v)), 4.0);
                        nPl[v] += 4;
                    }
                }
        }
        const double thr = in.tol * in.tol;
        const double thrLine = std::max(thr, std::pow(lineTol_ * in.h, 2));
        // plate-to-plate interfaces lie inside the metal and don't change the outer shape or any
        // plate's thickness, so their voxel-scale jitter may be straightened more freely
        const double thrInternal = std::max(thrLine, std::pow(internalTol_ * in.h, 2));
        auto internalOnly = [&](int u) {
            for (int f : vf[u])
                if (faces[f].a == 0 || faces[f].b == 0) return false;
            return !vf[u].empty();
        };
        std::vector<uint32_t> stamp(nv, 0);
        struct Cand { double cost; int u; uint32_t st; bool operator<(const Cand& o) const { return cost > o.cost; } };
        std::priority_queue<Cand> heap;

        auto candidates = [&](int u, std::vector<std::pair<double, int>>& out) {
            out.clear();
            if (vdead[u] || locked[u] || vtype[u] == 2) return;
            std::vector<std::pair<int, uint64_t>> fe;
            if (vtype[u] == 1) classify(u, &fe);
            std::unordered_set<int> nb;
            for (int f : vf[u])
                for (int w : faces[f].v)
                    if (w != u) nb.insert(w);
            for (int v : nb) {
                if (vtype[u] == 1) {
                    bool ok = false;
                    for (auto& [w, sig] : fe) if (w == v) ok = true;
                    if (!ok) continue;
                }
                const double c = Q[u].eval(pos(v)) / std::max(1.0, nPl[u]);
                // feature lines carry the voxel-scale jitter of the surface-nets vertices, so they
                // may straighten within a fraction of the grid spacing
                const double lim = internalOnly(u) ? thrInternal : (vtype[u] == 1 ? thrLine : thr);
                if (c <= lim) out.push_back({c, v});
            }
            std::sort(out.begin(), out.end());
        };
        std::vector<std::pair<double, int>> cand;
        auto push = [&](int u) {
            candidates(u, cand);
            ++stamp[u];
            if (!cand.empty()) heap.push({cand[0].first, u, stamp[u]});
        };
        for (int v = 0; v < nv; ++v) push(v);

        auto neighbours = [&](int u, std::unordered_set<int>& nb) {
            nb.clear();
            for (int f : vf[u])
                for (int w : faces[f].v)
                    if (w != u) nb.insert(w);
        };
        std::unordered_set<int> Nu, Nv;
        long collapses = 0, rejLink = 0, rejFlip = 0;
        long nType[3] = {0, 0, 0}, nLocked = 0, nNoCand = 0;
        for (int v = 0; v < nv; ++v) { nType[vtype[v]]++; nLocked += locked[v]; }
        {
            std::vector<std::pair<double, int>> cc;
            double worst = 0; long free0 = 0;
            for (int v = 0; v < nv; ++v) {
                if (vtype[v] != 0 || locked[v]) continue;
                candidates(v, cc);
                if (cc.empty()) ++nNoCand;
                ++free0;
            }
            (void)worst; (void)free0;
        }
        while (!heap.empty()) {
            const Cand c = heap.top(); heap.pop();
            const int u = c.u;
            if (vdead[u] || c.st != stamp[u]) continue;
            candidates(u, cand);
            bool done = false;
            for (auto& [cost, v] : cand) {
                // link condition
                neighbours(u, Nu); neighbours(v, Nv);
                std::unordered_set<int> opp;
                for (int f : vf[u])
                    if (faceHas(f, v))
                        for (int w : faces[f].v) if (w != u && w != v) opp.insert(w);
                bool ok = true;
                for (int w : Nu) if (w != v && Nv.count(w) && !opp.count(w)) { ok = false; break; }
                if (!ok) { ++rejLink; continue; }
                // normal flip / degeneracy
                const V3 pv = pos(v);
                for (int f : vf[u]) {
                    if (faceHas(f, v)) continue;
                    V3 q[3], r[3];
                    for (int k = 0; k < 3; ++k) { q[k] = pos(faces[f].v[k]); r[k] = faces[f].v[k] == u ? pv : q[k]; }
                    const V3 n0 = cross(q[1] - q[0], q[2] - q[0]), n1 = cross(r[1] - r[0], r[2] - r[0]);
                    const double l0 = len(n0), l1 = len(n1);
                    if (l1 < 1e-14 || dot(n0, n1) < 0.5 * l0 * l1) { ok = false; break; }
                }
                if (!ok) { ++rejFlip; continue; }
                // collapse u -> v
                for (int f : vf[u]) {
                    if (!alive[f]) continue;
                    if (faceHas(f, v)) {
                        alive[f] = 0;
                        for (int w : faces[f].v)
                            if (w != u) { auto& L = vf[w]; L.erase(std::remove(L.begin(), L.end(), f), L.end()); }
                    } else {
                        for (int& w : faces[f].v) if (w == u) w = v;
                        vf[v].push_back(f);
                    }
                }
                vf[u].clear();
                vdead[u] = 1;
                Q[v].add(Q[u]); nPl[v] += nPl[u];
                ++collapses;
                // refresh types and candidates around v
                neighbours(v, Nv);
                vtype[v] = std::max(vtype[v], classify(v, nullptr));
                for (int w : Nv) vtype[w] = std::max(vtype[w], classify(w, nullptr));
                push(v);
                for (int w : Nv) push(w);
                done = true;
                break;
            }
            (void)done;
        }
        if (debug_)
            std::printf("    qem: %d verts (free %ld line %ld corner %ld, locked %ld, free without candidate %ld), %ld collapses, "
                        "rejected link %ld flip %ld\n", nv, nType[0], nType[1], nType[2], nLocked, nNoCand, collapses, rejLink, rejFlip);
        for (int f = 0; f < nf; ++f) {
            if (!alive[f]) continue;
            Face g = faces[f];
            for (int& v : g.v) v = glob[v];
            finalFaces.push_back(g);
        }
    }

    // ---------------------------------------------------------------- surface nets (streamed)
    void run() {
        const auto t0 = std::chrono::steady_clock::now();
        setupGrid();
        if (in.mode != Mode::Sheet) buildColumns();
        if (in.mode == Mode::Fill) floodFill();
        pickDistanceTriangles();
        std::printf("setup %.1f s\n", secondsSince(t0));

        const int cx = nx - 1, cy = ny - 1;
        std::vector<int> vtxPrev(size_t(cx) * cy, -1), vtxCur(size_t(cx) * cy, -1);
        std::vector<LayerData> ring(threads + 2);
        std::map<int, int> ringOf; // layer -> ring slot
        auto getLayer = [&](int k) -> const LayerData& { return ring[ringOf.at(k)]; };
        int nextToCompute = 0;
        auto ensureLayers = [&](int upTo) { // make sure layers [.., upTo] are computed (parallel batches)
            while (nextToCompute <= std::min(upTo, nz - 1)) {
                // free slots of layers < upTo - 1
                for (auto it = ringOf.begin(); it != ringOf.end();)
                    if (it->first < upTo - 1) it = ringOf.erase(it); else ++it;
                std::vector<int> freeSlots;
                for (int s = 0; s < (int)ring.size(); ++s) {
                    bool used = false;
                    for (auto& [k, sl] : ringOf) if (sl == s) used = true;
                    if (!used) freeSlots.push_back(s);
                }
                std::vector<std::thread> th;
                int batch = 0;
                for (int s : freeSlots) {
                    if (nextToCompute > nz - 1 || batch >= threads) break;
                    const int k = nextToCompute++;
                    ringOf[k] = s;
                    th.emplace_back([this, k, s, &ring]() { computeLayer(k, ring[s]); });
                    ++batch;
                }
                for (auto& t : th) t.join();
            }
        };

        std::vector<Face> slabFaces;
        std::unordered_set<int> slabLocked;
        size_t totalQuads = 0;
        int slabStart = 0;
        static const int corner[8][3] = {{0,0,0},{1,0,0},{0,1,0},{1,1,0},{0,0,1},{1,0,1},{0,1,1},{1,1,1}};
        static const int edges[12][2] = {{0,1},{2,3},{4,5},{6,7},{0,2},{1,3},{4,6},{5,7},{0,4},{1,5},{2,6},{3,7}};
        auto emitQuad = [&](int v0, int v1, int v2, int v3, int a, int b) {
            if (v0 < 0 || v1 < 0 || v2 < 0 || v3 < 0) { std::fprintf(stderr, "missing vertex in quad\n"); return; }
            // canonical pair (a < b, normal from a to b) so one surface always carries one pair key
            if (a > b) { std::swap(a, b); std::swap(v1, v3); }
            const double d02 = dot(P[v0] - P[v2], P[v0] - P[v2]), d13 = dot(P[v1] - P[v3], P[v1] - P[v3]);
            if (d02 <= d13) { slabFaces.push_back({{v0, v1, v2}, a, b}); slabFaces.push_back({{v0, v2, v3}, a, b}); }
            else { slabFaces.push_back({{v0, v1, v3}, a, b}); slabFaces.push_back({{v1, v2, v3}, a, b}); }
            ++totalQuads;
        };
        for (int k = 0; k < nz - 1; ++k) {
            ensureLayers(k + 1);
            const LayerData& L0 = getLayer(k);
            const LayerData& L1 = getLayer(k + 1);
            std::fill(vtxCur.begin(), vtxCur.end(), -1);
            // cell vertices of cell layer k
            for (int j = 0; j < cy; ++j)
                for (int i = 0; i < cx; ++i) {
                    const LayerData* Ls[8];
                    size_t q[8];
                    int lab[8];
                    bool diff = false;
                    for (int c = 0; c < 8; ++c) {
                        Ls[c] = corner[c][2] ? &L1 : &L0;
                        q[c] = size_t(j + corner[c][1]) * nx + (i + corner[c][0]);
                        lab[c] = Ls[c]->label[q[c]];
                        if (lab[c] != lab[0]) diff = true;
                    }
                    if (!diff) continue;
                    V3 sum(0, 0, 0);
                    int cnt = 0;
                    for (auto& e : edges) {
                        const int a = e[0], b = e[1];
                        if (lab[a] == lab[b]) continue;
                        const double t = crossT(*Ls[a], q[a], *Ls[b], q[b]);
                        const V3 pa(o.x + (i + corner[a][0]) * in.h, o.y + (j + corner[a][1]) * in.h, o.z + (k + corner[a][2]) * in.h);
                        const V3 pb(o.x + (i + corner[b][0]) * in.h, o.y + (j + corner[b][1]) * in.h, o.z + (k + corner[b][2]) * in.h);
                        sum = sum + pa + (pb - pa) * t;
                        ++cnt;
                    }
                    vtxCur[size_t(j) * cx + i] = (int)P.size();
                    P.push_back(sum * (1.0 / cnt));
                }
            auto vc = [&](std::vector<int>& V, int i, int j) { return V[size_t(j) * cx + i]; };
            // z edges between node layers k and k+1 -> cells of layer k
            for (int j = 1; j < ny - 1; ++j)
                for (int i = 1; i < nx - 1; ++i) {
                    const size_t q = size_t(j) * nx + i;
                    const int a = L0.label[q], b = L1.label[q];
                    if (a == b) continue;
                    emitQuad(vc(vtxCur, i - 1, j - 1), vc(vtxCur, i, j - 1), vc(vtxCur, i, j), vc(vtxCur, i - 1, j), a, b);
                }
            // x / y edges of node layer k -> cells of layers k-1 and k
            if (k > 0) {
                for (int j = 1; j < ny - 1; ++j)
                    for (int i = 0; i < nx - 1; ++i) { // x edge (i,j)-(i+1,j)
                        const size_t q = size_t(j) * nx + i;
                        const int a = L0.label[q], b = L0.label[q + 1];
                        if (a == b) continue;
                        emitQuad(vc(vtxPrev, i, j - 1), vc(vtxPrev, i, j), vc(vtxCur, i, j), vc(vtxCur, i, j - 1), a, b);
                    }
                for (int j = 0; j < ny - 1; ++j)
                    for (int i = 1; i < nx - 1; ++i) { // y edge (i,j)-(i,j+1)
                        const size_t q = size_t(j) * nx + i;
                        const int a = L0.label[q], b = L0.label[q + nx];
                        if (a == b) continue;
                        emitQuad(vc(vtxPrev, i - 1, j), vc(vtxCur, i - 1, j), vc(vtxCur, i, j), vc(vtxPrev, i, j), a, b);
                    }
            }
            // slab boundary: simplify everything generated so far except the last cell layer's vertices
            const bool last = k == nz - 2;
            if (k - slabStart + 1 >= in.slab || last) {
                slabLocked.clear();
                if (!last)
                    for (int v : vtxCur) if (v >= 0) slabLocked.insert(v);
                // vertices of the cell layer before this slab are shared with the previous slab
                for (int v : prevSlabLast_) slabLocked.insert(v);
                const size_t before = slabFaces.size();
                simplifySlab(slabFaces, slabLocked);
                std::printf("  slab layers %d-%d: %zu -> %zu triangles (total kept %zu, %.1f s)\n", slabStart, k, before,
                            finalFaces.size() - finalBefore_, finalFaces.size(), secondsSince(t0));
                finalBefore_ = finalFaces.size();
                slabFaces.clear();
                slabFaces.shrink_to_fit();
                prevSlabLast_.clear();
                for (int v : vtxCur) if (v >= 0) prevSlabLast_.push_back(v);
                slabStart = k + 1;
            }
            std::swap(vtxPrev, vtxCur);
        }
        // final pass over the whole mesh: removes the dense seams left by the locked slab boundaries
        {
            std::vector<Face> all;
            all.swap(finalFaces);
            const size_t before = all.size();
            simplifySlab(all, {});
            std::printf("  seam pass: %zu -> %zu triangles (%.1f s)\n", before, finalFaces.size(), secondsSince(t0));
        }
        std::printf("surface nets: %zu vertices, %zu quads; after simplification %zu triangles (%.1f s)\n", P.size(), totalQuads,
                    finalFaces.size(), secondsSince(t0));
    }
    std::vector<int> prevSlabLast_;
    bool debug_ = true;
    double lineTol_ = 0.5;
    double internalTol_ = 0.75;
    size_t finalBefore_ = 0;

    bool write(const char* path) {
        std::FILE* f = std::fopen(path, "w");
        if (!f) return false;
        std::fprintf(f, "# ShellGen output: h=%.4f tol=%.5f\n", in.h, in.tol);
        int base = 1;
        std::FILE* log = stdout;
        for (auto& [label, nm] : in.labels) {
            std::vector<std::array<int, 3>> tris;
            for (const Face& fc : finalFaces) {
                if (fc.a == label) tris.push_back({fc.v[0], fc.v[1], fc.v[2]});
                else if (fc.b == label) tris.push_back({fc.v[0], fc.v[2], fc.v[1]});
            }
            if (tris.empty()) { std::fprintf(log, "label %d %s: empty\n", label, nm.first.c_str()); continue; }
            std::unordered_map<int, int> id;
            std::vector<int> order;
            for (auto& t : tris)
                for (int& v : t) {
                    auto it = id.find(v);
                    if (it == id.end()) { it = id.emplace(v, (int)order.size()).first; order.push_back(v); }
                    v = it->second;
                }
            // closedness + volume
            std::unordered_map<uint64_t, int> he;
            double vol = 0;
            for (auto& t : tris) {
                for (int e = 0; e < 3; ++e) {
                    const uint64_t a = (uint32_t)t[e], b = (uint32_t)t[(e + 1) % 3];
                    he[(a << 32) | b]++;
                }
                const V3 A = P[order[t[0]]], B = P[order[t[1]]], C = P[order[t[2]]];
                vol += dot(A, cross(B, C)) / 6.0;
            }
            long open = 0;
            for (auto& [k, c] : he) {
                const uint64_t rev = (k << 32) | (k >> 32);
                auto it = he.find(rev);
                if (it == he.end() || it->second != c) ++open;
            }
            std::fprintf(log, "label %2d %-36s %-22s %7zu tris  vol %.5f m3  open half-edges %ld\n", label, nm.first.c_str(),
                         nm.second.c_str(), tris.size(), vol, open);
            std::fprintf(f, "o %s\nusemtl %s\n", nm.first.c_str(), nm.second.c_str());
            for (int v : order) std::fprintf(f, "v %.6f %.6f %.6f\n", P[v].x, P[v].y, P[v].z);
            for (auto& t : tris) std::fprintf(f, "f %d %d %d\n", t[0] + base, t[1] + base, t[2] + base);
            base += (int)order.size();
        }
        std::fclose(f);
        return true;
    }
};

} // namespace

int main(int argc, char** argv) {
    if (argc < 3) { std::fprintf(stderr, "usage: ShellGen input.txt output.obj [threads]\n"); return 2; }
    Input in;
    if (!parse(argv[1], in)) return 1;
    int threads = argc > 3 ? std::atoi(argv[3]) : (int)std::max(1u, std::thread::hardware_concurrency());
    std::printf("ShellGen: %zu vertices, %zu triangles, %zu regions, %zu labels, mode %d\n", in.verts.size(), in.tris.size(),
                in.regions.size(), in.labels.size(), (int)in.mode);
    Gen g(in, threads);
    g.run();
    if (!g.write(argv[2])) { std::fprintf(stderr, "cannot write %s\n", argv[2]); return 1; }
    return 0;
}
