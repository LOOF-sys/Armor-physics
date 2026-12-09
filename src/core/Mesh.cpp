#include "Mesh.h"
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <map>
#include <mutex>
#include <sstream>
#include <unordered_set>

namespace ap {

namespace {

void finalizeObject(MeshObject& o) {
    TriMesh& m = o.mesh;
    if (m.verts.empty()) return;
    Vec3 bmin = m.verts[0], bmax = m.verts[0];
    for (const Vec3& v : m.verts) { bmin = vmin(bmin, v); bmax = vmax(bmax, v); }
    o.center = (bmin + bmax) * 0.5f;
    for (Vec3& v : m.verts) v -= o.center;
    m.bmin = bmin - o.center;
    m.bmax = bmax - o.center;
    double vol = 0;
    for (size_t t = 0; t + 2 < m.idx.size(); t += 3) {
        const Vec3& a = m.verts[m.idx[t]];
        const Vec3& b = m.verts[m.idx[t + 1]];
        const Vec3& c = m.verts[m.idx[t + 2]];
        vol += dot(a, cross(b, c)) / 6.0;
    }
    if (vol < 0) { // inward-facing: flip winding so normals point out
        for (size_t t = 0; t + 2 < m.idx.size(); t += 3) std::swap(m.idx[t + 1], m.idx[t + 2]);
        vol = -vol;
    }
    m.volume = vol;
}

std::shared_ptr<ObjFile> parseObj(const std::string& path) {
    auto file = std::make_shared<ObjFile>();
    file->path = path;
    std::ifstream in(path);
    if (!in) { file->error = "Cannot open " + path; return file; }

    std::vector<Vec3> global;
    std::string objName = "object", mtl = "RHA Steel";
    // Segment key = object + material; each maps to a MeshObject with local vertex remap.
    struct Seg { MeshObject obj; std::map<uint32_t, uint32_t> remap; };
    std::vector<Seg> segs;
    int current = -1;
    auto segment = [&]() -> Seg& {
        if (current < 0) {
            for (int i = 0; i < (int)segs.size(); ++i)
                if (segs[i].obj.name == objName && segs[i].obj.material == mtl) { current = i; break; }
            if (current < 0) {
                segs.push_back({});
                segs.back().obj.name = objName;
                segs.back().obj.material = mtl;
                current = (int)segs.size() - 1;
            }
        }
        return segs[current];
    };

    std::string line;
    std::vector<int> face;
    while (std::getline(in, line)) {
        if (line.size() < 2) continue;
        if (line[0] == 'v' && line[1] == ' ') {
            Vec3 v; std::sscanf(line.c_str() + 2, "%f %f %f", &v.x, &v.y, &v.z);
            global.push_back(v);
        } else if (line[0] == 'f' && line[1] == ' ') {
            face.clear();
            std::stringstream ss(line.substr(2));
            std::string tok;
            while (ss >> tok) {
                const int vi = std::atoi(tok.c_str());
                if (vi == 0) continue;
                face.push_back(vi > 0 ? vi - 1 : (int)global.size() + vi);
            }
            if (face.size() < 3) continue;
            Seg& s = segment();
            auto local = [&](int g) -> uint32_t {
                if (g < 0 || g >= (int)global.size()) return 0;
                auto it = s.remap.find(uint32_t(g));
                if (it != s.remap.end()) return it->second;
                const uint32_t id = (uint32_t)s.obj.mesh.verts.size();
                s.obj.mesh.verts.push_back(global[g]);
                s.remap[uint32_t(g)] = id;
                return id;
            };
            const uint32_t v0 = local(face[0]);
            for (size_t k = 1; k + 1 < face.size(); ++k) {
                s.obj.mesh.idx.push_back(v0);
                s.obj.mesh.idx.push_back(local(face[k]));
                s.obj.mesh.idx.push_back(local(face[k + 1]));
            }
        } else if ((line[0] == 'o' || line[0] == 'g') && line[1] == ' ') {
            objName = line.substr(2);
            while (!objName.empty() && (objName.back() == '\r' || objName.back() == ' ')) objName.pop_back();
            current = -1;
        } else if (line.rfind("usemtl ", 0) == 0) {
            mtl = line.substr(7);
            while (!mtl.empty() && (mtl.back() == '\r' || mtl.back() == ' ')) mtl.pop_back();
            current = -1;
        }
    }
    // Disambiguate objects that were split by material.
    std::map<std::string, int> nameCount;
    for (Seg& s : segs) nameCount[s.obj.name]++;
    for (Seg& s : segs) {
        if (s.obj.mesh.idx.empty()) continue;
        if (nameCount[s.obj.name] > 1) s.obj.name += " [" + s.obj.material + "]";
        finalizeObject(s.obj);
        file->objects.push_back(std::move(s.obj));
    }
    if (file->objects.empty()) file->error = "No faces found in " + path;
    return file;
}

} // namespace

std::shared_ptr<const ObjFile> loadObjCached(const std::string& path) {
    static std::mutex mtx;
    static std::map<std::string, std::shared_ptr<ObjFile>> cache;
    std::lock_guard<std::mutex> lock(mtx);
    auto it = cache.find(path);
    if (it != cache.end() && it->second->error.empty()) return it->second;
    auto f = parseObj(path);
    cache[path] = f;
    return f;
}

const MeshObject* findMeshObject(const ObjFile& f, const std::string& name) {
    for (const MeshObject& o : f.objects)
        if (o.name == name) return &o;
    return nullptr;
}

void meshLatticeSites(const TriMesh& mesh, const Vec3& scale, const LatticeDef& lat, float spacing,
                      std::vector<Vec3>& out) {
    if (mesh.idx.empty() || !lat.valid) return;
    std::vector<Vec3> v(mesh.verts.size());
    for (size_t i = 0; i < v.size(); ++i) v[i] = vmul(mesh.verts[i], scale);
    const float orient = (scale.x * scale.y * scale.z) < 0 ? -1.f : 1.f;
    Vec3 bmin = v.empty() ? Vec3() : v[0], bmax = bmin;
    for (const Vec3& p : v) { bmin = vmin(bmin, p); bmax = vmax(bmax, p); }
    const Vec3 cs = lat.cell * spacing;
    const int nb = (int)lat.basis.size();

    // Exact site key: 19 bits per cell index (biased) + 6 bits of basis index.
    auto siteKey = [](int i, int j, int k, int b) {
        const uint64_t bias = 1u << 18;
        return (uint64_t(uint32_t(i + int(bias)) & 0x7FFFFu) << 44) | (uint64_t(uint32_t(j + int(bias)) & 0x7FFFFu) << 25) |
               (uint64_t(uint32_t(k + int(bias)) & 0x7FFFFu) << 6) | uint64_t(b & 63);
    };
    std::unordered_set<uint64_t> seen;
    auto emit = [&](int idx[3], int b) {
        if (!seen.insert(siteKey(idx[0], idx[1], idx[2], b)).second) return;
        out.push_back({(idx[0] + lat.basis[b].x) * cs.x, (idx[1] + lat.basis[b].y) * cs.y, (idx[2] + lat.basis[b].z) * cs.z});
    };

    struct Hit { uint32_t col; float t; int8_t sign; };
    std::vector<Hit> hits;
    // Axis 2 (z) does the full fill; axes 0 and 1 only add sites for features thinner than the spacing.
    const int axes[3] = {2, 0, 1};
    for (int pass = 0; pass < 3; ++pass) {
        const int a = axes[pass];
        const int u = (a + 1) % 3, w = (a + 2) % 3;
        for (int b = 0; b < nb; ++b) {
            const float bu = lat.basis[b][u], bw = lat.basis[b][w], ba = lat.basis[b][a];
            const int i0 = (int)std::floor(bmin[u] / cs[u] - bu) - 1, i1 = (int)std::ceil(bmax[u] / cs[u] - bu) + 1;
            const int j0 = (int)std::floor(bmin[w] / cs[w] - bw) - 1, j1 = (int)std::ceil(bmax[w] / cs[w] - bw) + 1;
            const int ni = i1 - i0 + 1, nj = j1 - j0 + 1;
            if ((int64_t)ni * nj > 400000000ll) return; // absurd resolution guard
            const float jitU = 1.234567e-4f * cs[u], jitW = 2.718281e-4f * cs[w];
            hits.clear();
            for (size_t t = 0; t + 2 < mesh.idx.size(); t += 3) {
                const Vec3& A = v[mesh.idx[t]];
                const Vec3& B = v[mesh.idx[t + 1]];
                const Vec3& C = v[mesh.idx[t + 2]];
                const float nA = cross(B - A, C - A)[a] * orient;
                if (std::fabs(nA) < 1e-20f) continue;
                const float umin = std::min({A[u], B[u], C[u]}), umax = std::max({A[u], B[u], C[u]});
                const float wmin = std::min({A[w], B[w], C[w]}), wmax = std::max({A[w], B[w], C[w]});
                const int ci0 = std::max(i0, (int)std::ceil((umin - jitU) / cs[u] - bu));
                const int ci1 = std::min(i1, (int)std::floor((umax - jitU) / cs[u] - bu));
                const int cj0 = std::max(j0, (int)std::ceil((wmin - jitW) / cs[w] - bw));
                const int cj1 = std::min(j1, (int)std::floor((wmax - jitW) / cs[w] - bw));
                for (int j = cj0; j <= cj1; ++j)
                    for (int i = ci0; i <= ci1; ++i) {
                        const float pu = (i + bu) * cs[u] + jitU, pw = (j + bw) * cs[w] + jitW;
                        // 2D barycentric test in (u, w)
                        const float d = (B[u] - A[u]) * (C[w] - A[w]) - (C[u] - A[u]) * (B[w] - A[w]);
                        const float l1 = ((pu - A[u]) * (C[w] - A[w]) - (C[u] - A[u]) * (pw - A[w])) / d;
                        const float l2 = ((B[u] - A[u]) * (pw - A[w]) - (pu - A[u]) * (B[w] - A[w])) / d;
                        if (l1 < 0 || l2 < 0 || l1 + l2 > 1) continue;
                        const float ta = A[a] + l1 * (B[a] - A[a]) + l2 * (C[a] - A[a]);
                        hits.push_back({uint32_t((j - j0) * ni + (i - i0)), ta, int8_t(nA < 0 ? 1 : -1)});
                    }
            }
            std::sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y) {
                return x.col != y.col ? x.col < y.col : x.t < y.t;
            });
            size_t h = 0;
            while (h < hits.size()) {
                const uint32_t col = hits[h].col;
                const int ci = int(col % uint32_t(ni)) + i0, cj = int(col / uint32_t(ni)) + j0;
                int wind = 0;
                float start = 0;
                for (; h < hits.size() && hits[h].col == col; ++h) {
                    const int before = wind;
                    wind += hits[h].sign;
                    if (before <= 0 && wind > 0) start = hits[h].t;
                    else if (before > 0 && wind <= 0) {
                        const float end = hits[h].t;
                        const int k0 = (int)std::ceil(start / cs[a] - ba), k1 = (int)std::floor(end / cs[a] - ba);
                        int idx[3];
                        idx[u] = ci; idx[w] = cj;
                        if (k1 >= k0) {
                            if (pass == 0)
                                for (int k = k0; k <= k1; ++k) { idx[a] = k; emit(idx, b); }
                        } else {
                            idx[a] = (int)std::lround(0.5f * (start + end) / cs[a] - ba);
                            emit(idx, b);
                        }
                    }
                }
            }
        }
    }
}

} // namespace ap
