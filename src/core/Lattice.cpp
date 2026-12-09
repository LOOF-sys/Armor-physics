#include "Lattice.h"
#include "PotentialsEngine.h"
#include <algorithm>
#include <sstream>

namespace ap {

namespace {

bool parseBasis(const std::string& text, std::vector<Vec3>& out, std::string& err) {
    out.clear();
    std::string s = text;
    for (char& c : s)
        if (c == ',' || c == '(' || c == ')' || c == '\t') c = ' ';
    std::stringstream entries(s);
    std::string entry;
    while (std::getline(entries, entry, ';')) {
        std::stringstream lines(entry);
        std::string line;
        while (std::getline(lines, line, '\n')) {
            std::stringstream ss(line);
            float x, y, z;
            if (!(ss >> x)) continue;
            if (!(ss >> y >> z)) { err = "Each basis site needs 3 coordinates"; return false; }
            auto wrap = [](float v) { v = v - std::floor(v); return v >= 1.f ? 0.f : v; };
            out.push_back({wrap(x), wrap(y), wrap(z)});
        }
    }
    if (out.empty()) { err = "Custom lattice has no basis sites"; return false; }
    if (out.size() > 64) { err = "Custom lattice limited to 64 basis sites"; return false; }
    return true;
}

void rawLattice(LatticeKind k, Vec3& cell, std::vector<Vec3>& basis) {
    switch (k) {
    case LatticeKind::BCC:
        cell = {1, 1, 1};
        basis = {{0, 0, 0}, {0.5f, 0.5f, 0.5f}};
        break;
    case LatticeKind::FCC:
        cell = {1, 1, 1};
        basis = {{0, 0, 0}, {0.5f, 0.5f, 0}, {0.5f, 0, 0.5f}, {0, 0.5f, 0.5f}};
        break;
    case LatticeKind::HCP: // orthohexagonal cell a x sqrt(3)a x sqrt(8/3)a
        cell = {1.f, std::sqrt(3.f), std::sqrt(8.f / 3.f)};
        basis = {{0, 0, 0}, {0.5f, 0.5f, 0}, {0.5f, 5.f / 6.f, 0.5f}, {0, 1.f / 3.f, 0.5f}};
        break;
    case LatticeKind::Diamond:
        cell = {1, 1, 1};
        basis = {{0, 0, 0}, {0.5f, 0.5f, 0}, {0.5f, 0, 0.5f}, {0, 0.5f, 0.5f},
                 {0.25f, 0.25f, 0.25f}, {0.75f, 0.75f, 0.25f}, {0.75f, 0.25f, 0.75f}, {0.25f, 0.75f, 0.75f}};
        break;
    case LatticeKind::SC:
    default:
        cell = {1, 1, 1};
        basis = {{0, 0, 0}};
        break;
    }
}

} // namespace

LatticeKind resolveLattice(LatticeKind requested, const Material& m, bool atomic) {
    if (requested != LatticeKind::Auto) return requested;
    if (atomic) return m.crystal == LatticeKind::Auto ? LatticeKind::SC : m.crystal;
    return LatticeKind::SC;
}

LatticeDef makeLattice(LatticeKind kind, const std::string& customBasis, Vec3 customCell) {
    LatticeDef L;
    L.kind = kind == LatticeKind::Auto ? LatticeKind::SC : kind;
    if (L.kind == LatticeKind::Custom) {
        if (!parseBasis(customBasis, L.basis, L.error)) return L;
        L.cell = {std::max(0.05f, customCell.x), std::max(0.05f, customCell.y), std::max(0.05f, customCell.z)};
    } else {
        rawLattice(L.kind, L.cell, L.basis);
    }

    // Nearest-neighbour distance (in raw units) over all basis sites.
    float nn = 1e30f;
    for (size_t a = 0; a < L.basis.size(); ++a)
        for (int k = -1; k <= 1; ++k)
            for (int j = -1; j <= 1; ++j)
                for (int i = -1; i <= 1; ++i)
                    for (size_t b = 0; b < L.basis.size(); ++b) {
                        const Vec3 d = vmul(Vec3(i + L.basis[b].x - L.basis[a].x, j + L.basis[b].y - L.basis[a].y,
                                                 k + L.basis[b].z - L.basis[a].z), L.cell);
                        const float r = length(d);
                        if (r < 1e-5f) {
                            if (!(i == 0 && j == 0 && k == 0 && a == b)) { L.error = "Two basis sites coincide"; return L; }
                            continue;
                        }
                        nn = std::min(nn, r);
                    }
    if (nn >= 1e29f) { L.error = "Could not determine neighbour distance"; return L; }
    L.cell = L.cell / nn;
    L.volumePerSite = L.cell.x * L.cell.y * L.cell.z / float(L.basis.size());

    // Neighbour shells averaged over basis sites.
    const float rMax = 2.6f;
    const int range = (int)std::ceil(rMax / std::min({L.cell.x, L.cell.y, L.cell.z})) + 1;
    std::vector<float> dists;
    for (size_t a = 0; a < L.basis.size(); ++a)
        for (int k = -range; k <= range; ++k)
            for (int j = -range; j <= range; ++j)
                for (int i = -range; i <= range; ++i)
                    for (size_t b = 0; b < L.basis.size(); ++b) {
                        const Vec3 d = vmul(Vec3(i + L.basis[b].x - L.basis[a].x, j + L.basis[b].y - L.basis[a].y,
                                                 k + L.basis[b].z - L.basis[a].z), L.cell);
                        const float r = length(d);
                        if (r > 1e-4f && r < rMax) dists.push_back(r);
                    }
    std::sort(dists.begin(), dists.end());
    const float inv = 1.f / float(L.basis.size());
    for (float r : dists) {
        if (!L.shells.empty() && std::fabs(L.shells.back().first - r) < 2e-3f) L.shells.back().second += inv;
        else L.shells.push_back({r, inv});
    }
    for (const auto& s : L.shells) {
        if (s.first <= kHorizonFactor + 1e-3f) L.bondsWithinHorizon += s.second;
        if (s.first < 1.0f + 2e-3f) L.coordination += s.second;
    }
    L.valid = true;
    return L;
}

double atomicSpacing(const Material& m, const LatticeDef& lattice) {
    if (m.useCustomPotential)
        return morseEquilibriumSpacing(lattice, m.morseDepthEV * kElectronVolt, m.morseAlphaPerA * 1e10,
                                       m.morseR0A * 1e-10);
    // EAM / Tersoff materials: their own 0 K equilibrium, so the crystal starts stress-free
    // (density stays exact: particle mass = density x site volume).
    if (const double d = manyBodySpacing(m, lattice); d > 0) return d;
    return std::cbrt(m.atomVolume() / lattice.volumePerSite);
}

} // namespace ap
