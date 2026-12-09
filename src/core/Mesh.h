#pragma once
#include "Lattice.h"
#include "MathUtil.h"
#include <memory>
#include <string>
#include <vector>

namespace ap {

struct TriMesh {
    std::vector<Vec3> verts;      // local coordinates (object re-centred on its bounding-box centre)
    std::vector<uint32_t> idx;    // triangle list
    Vec3 bmin{0, 0, 0}, bmax{0, 0, 0};
    double volume = 0;            // m^3 (signed volume, made positive)
};

struct MeshObject {
    std::string name;
    std::string material;         // from usemtl
    Vec3 center{0, 0, 0};         // original bounding-box centre in file coordinates
    TriMesh mesh;
};

struct ObjFile {
    std::string path;
    std::vector<MeshObject> objects;
    std::string error;
};

// Loads (and caches) an OBJ. Objects are split on `o`/`g` and `usemtl`.
std::shared_ptr<const ObjFile> loadObjCached(const std::string& path);
const MeshObject* findMeshObject(const ObjFile& f, const std::string& name);

// Inside test helper for a closed mesh, built per (mesh, scale, lattice, spacing).
// Generates all lattice sites inside the mesh, plus at least one site through any
// feature thinner than the spacing (so thin plates survive coarse precision).
void meshLatticeSites(const TriMesh& mesh, const Vec3& scale, const LatticeDef& lat, float spacing,
                      std::vector<Vec3>& outLocal);

} // namespace ap
