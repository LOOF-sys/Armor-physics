#pragma once
#include "Materials.h"
#include "MathUtil.h"
#include <cmath>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace ap {

// Peridynamic horizon in units of the nearest-neighbour distance. 1.75 bonds the
// first three shells of SC/BCC (26 neighbours) and FCC (42).
constexpr float kHorizonFactor = 1.75f;
// Molecular-dynamics cutoff in nearest-neighbour units (between shells for SC/BCC/FCC/HCP/diamond).
constexpr float kMorseCutoffFactor = 1.9f;

// A crystal lattice: orthorhombic cell plus fractional basis, normalised so that
// the nearest-neighbour distance is 1.
struct LatticeDef {
    LatticeKind kind = LatticeKind::SC;
    Vec3 cell{1, 1, 1};                      // cell edges in NN units
    std::vector<Vec3> basis;                 // fractional coordinates in [0,1)
    float volumePerSite = 1.f;               // NN units^3
    float bondsWithinHorizon = 0.f;          // average neighbour count within kHorizonFactor
    float coordination = 0.f;                // nearest-neighbour count
    std::vector<std::pair<float, float>> shells; // (distance, average count) up to 2.6 NN
    bool valid = false;
    std::string error;
};

// customBasis: "x y z; x y z; ..." fractional coordinates; customCell: relative cell edges.
LatticeDef makeLattice(LatticeKind kind, const std::string& customBasis = "", Vec3 customCell = {1, 1, 1});
// Lattice used for a part: Auto resolves to the material's crystal at the atomic
// level and to simple cubic for coarse-grained levels.
LatticeKind resolveLattice(LatticeKind requested, const Material& m, bool atomic);
// Nearest-neighbour distance of a material's real crystal (from density and atomic mass).
double atomicSpacing(const Material& m, const LatticeDef& lattice);

// Calls f(localPosition) -- or f(localPosition, basisIndex) -- for every lattice
// site whose position lies in [lo, hi] (plus half a cell of margin). The lattice
// origin sits at the local origin, so sections of one part iterate the same
// lattice and stitch seamlessly.
template <class F>
void forEachLatticeSiteRange(const LatticeDef& lat, float spacing, const Vec3& lo, const Vec3& hi, F&& f) {
    const Vec3 cs = lat.cell * spacing;
    const int i0 = (int)std::floor(lo.x / cs.x) - 1, i1 = (int)std::ceil(hi.x / cs.x) + 1;
    const int j0 = (int)std::floor(lo.y / cs.y) - 1, j1 = (int)std::ceil(hi.y / cs.y) + 1;
    const int k0 = (int)std::floor(lo.z / cs.z) - 1, k1 = (int)std::ceil(hi.z / cs.z) + 1;
    for (int k = k0; k <= k1; ++k)
        for (int j = j0; j <= j1; ++j)
            for (int i = i0; i <= i1; ++i)
                for (int bi = 0; bi < (int)lat.basis.size(); ++bi) {
                    const Vec3& b = lat.basis[bi];
                    const Vec3 p{(i + b.x) * cs.x, (j + b.y) * cs.y, (k + b.z) * cs.z};
                    if (p.x >= lo.x - 0.5f * cs.x && p.x <= hi.x + 0.5f * cs.x && p.y >= lo.y - 0.5f * cs.y &&
                        p.y <= hi.y + 0.5f * cs.y && p.z >= lo.z - 0.5f * cs.z && p.z <= hi.z + 0.5f * cs.z) {
                        if constexpr (std::is_invocable_v<F, const Vec3&, int>) f(p, bi);
                        else f(p);
                    }
                }
}

template <class F>
void forEachLatticeSite(const LatticeDef& lat, float spacing, const Vec3& he, F&& f) {
    forEachLatticeSiteRange(lat, spacing, -he, he, f);
}

} // namespace ap
