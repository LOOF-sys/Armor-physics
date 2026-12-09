#include "Analysis.h"
#include <cmath>
#include <vector>

namespace ap {

PenetrationEstimate estimatePenetration(const Material& pm, const Material& tm, double v0, double L) {
    PenetrationEstimate r;
    if (v0 <= 0 || L <= 0) return r;
    const double rp = pm.density, rt = tm.density;
    const double Yp = std::max(1e6, (double)pm.yieldA);
    // Cavity-expansion target resistance R = (2/3) Y [1 + ln(2E / 3Y)] (Tate / Hill).
    const double Yt = std::max(1e5, (double)tm.yieldA);
    const double Et = std::max(1e7, (double)tm.youngsModulus());
    const double Rt = (tm.shearModulus <= 0 || tm.yieldA <= 0) ? 0.0
                                                               : (2.0 / 3.0) * Yt * (1.0 + std::log(std::max(1.0, 2.0 * Et / (3.0 * Yt))));
    r.targetResistance = Rt;
    r.penetratorStrength = Yp;
    r.hydrodynamic = L * std::sqrt(rp / rt);

    double v = v0, l = L, P = 0, t = 0;
    const double dt = L / v0 * 1e-4;
    for (int it = 0; it < 2000000 && v > 1.0 && l > L * 1e-4; ++it) {
        double u;
        if (0.5 * rt * v * v + Rt < Yp) { // rigid body: no erosion
            r.rigid = true;
            u = v;
            v -= (0.5 * rt * v * v + Rt) / (rp * l) * dt;
        } else {
            const double dR = Rt - Yp;
            if (std::fabs(rp - rt) < 1e-6) u = 0.5 * v - dR / (rp * v);
            else {
                const double disc = rp * rp * v * v - (rp - rt) * (rp * v * v - 2.0 * dR);
                u = (rp * v - std::sqrt(std::max(0.0, disc))) / (rp - rt);
            }
            u = std::clamp(u, 0.0, v);
            l -= (v - u) * dt;
            v -= Yp / (rp * std::max(l, 1e-9)) * dt;
        }
        P += u * dt;
        t += dt;
    }
    r.depth = P;
    r.valid = true;
    return r;
}

// ---------------------------------------------------------------------------
// Cauchy-Born
// ---------------------------------------------------------------------------
namespace {

struct Crystal {
    std::vector<std::vector<Vec3>> neigh; // per basis site: neighbour vectors (m)
    double D, a, r0, rc, phiC, dphiC, omega;
};

double phiShift(const Crystal& c, double r) {
    if (r >= c.rc) return 0;
    const double e = std::exp(-c.a * (r - c.r0));
    return c.D * (e * e - 2.0 * e) - c.phiC - (r - c.rc) * c.dphiC;
}

// Energy density W (J/m^3) for deformation gradient F (row-major 3x3).
double energyDensity(const Crystal& c, const double F[3][3]) {
    double U = 0;
    for (const auto& list : c.neigh)
        for (const Vec3& r : list) {
            const double x = F[0][0] * r.x + F[0][1] * r.y + F[0][2] * r.z;
            const double y = F[1][0] * r.x + F[1][1] * r.y + F[1][2] * r.z;
            const double z = F[2][0] * r.x + F[2][1] * r.y + F[2][2] * r.z;
            U += 0.5 * phiShift(c, std::sqrt(x * x + y * y + z * z));
        }
    U /= double(c.neigh.size());
    double J = F[0][0] * (F[1][1] * F[2][2] - F[1][2] * F[2][1]) - F[0][1] * (F[1][0] * F[2][2] - F[1][2] * F[2][0]) +
               F[0][2] * (F[1][0] * F[2][1] - F[1][1] * F[2][0]);
    return U / (c.omega * J);
}

// Voigt strain vector -> F = I + eps (shear components engineering).
void strainToF(const double e[6], double F[3][3]) {
    F[0][0] = 1 + e[0]; F[1][1] = 1 + e[1]; F[2][2] = 1 + e[2];
    F[1][2] = F[2][1] = 0.5 * e[3];
    F[0][2] = F[2][0] = 0.5 * e[4];
    F[0][1] = F[1][0] = 0.5 * e[5];
}

double W(const Crystal& c, const double e[6]) {
    double F[3][3];
    strainToF(e, F);
    return energyDensity(c, F);
}

} // namespace

HomogenizedProps homogenize(const Material& m, const LatticeDef& lat) {
    HomogenizedProps h;
    if (!lat.valid) { h.note = "Invalid lattice: " + lat.error; return h; }
    const MorseParams p = fitMorse(m, lat);
    if (!p.ok) { h.note = "Could not determine an interatomic potential for this lattice."; return h; }

    Crystal c;
    c.D = p.D; c.a = p.a; c.r0 = p.r0; c.rc = p.rc;
    {
        const double e = std::exp(-c.a * (c.rc - c.r0));
        c.phiC = c.D * (e * e - 2.0 * e);
        c.dphiC = 2.0 * c.a * c.D * (e - e * e);
    }
    const double rnn = p.rnn;
    c.omega = lat.volumePerSite * rnn * rnn * rnn;
    const Vec3 cell = lat.cell * float(rnn);
    const double rList = c.rc * 1.3;
    const int range = (int)std::ceil(rList / std::min({cell.x, cell.y, cell.z})) + 1;
    c.neigh.resize(lat.basis.size());
    for (size_t a = 0; a < lat.basis.size(); ++a)
        for (int k = -range; k <= range; ++k)
            for (int j = -range; j <= range; ++j)
                for (int i = -range; i <= range; ++i)
                    for (size_t b = 0; b < lat.basis.size(); ++b) {
                        const Vec3 d = vmul(Vec3(i + lat.basis[b].x - lat.basis[a].x, j + lat.basis[b].y - lat.basis[a].y,
                                                 k + lat.basis[b].z - lat.basis[a].z), cell);
                        const double r = length(d);
                        if (r > 1e-3 * rnn && r < rList) c.neigh[a].push_back(d);
                    }

    const double e0[6] = {0, 0, 0, 0, 0, 0};
    const double W0 = W(c, e0);
    const double d = 1e-4;
    for (int I = 0; I < 6; ++I) {
        double ep[6] = {0}, em[6] = {0};
        ep[I] = d; em[I] = -d;
        h.C[I][I] = (W(c, ep) - 2 * W0 + W(c, em)) / (d * d);
        for (int J = I + 1; J < 6; ++J) {
            double pp[6] = {0}, pm[6] = {0}, mp[6] = {0}, mm[6] = {0};
            pp[I] = d; pp[J] = d; pm[I] = d; pm[J] = -d; mp[I] = -d; mp[J] = d; mm[I] = -d; mm[J] = -d;
            h.C[I][J] = h.C[J][I] = (W(c, pp) - W(c, pm) - W(c, mp) + W(c, mm)) / (4 * d * d);
        }
    }
    const double (&C)[6][6] = h.C;
    h.bulk = (C[0][0] + C[1][1] + C[2][2] + 2 * (C[0][1] + C[0][2] + C[1][2])) / 9.0;
    h.shear = (C[0][0] + C[1][1] + C[2][2] - (C[0][1] + C[0][2] + C[1][2]) + 3 * (C[3][3] + C[4][4] + C[5][5])) / 15.0;
    h.youngs = 9 * h.bulk * h.shear / (3 * h.bulk + h.shear);
    h.poisson = (3 * h.bulk - 2 * h.shear) / (2 * (3 * h.bulk + h.shear));

    // K' from the isotropic equation of state: K at +-1% volume.
    auto Kat = [&](double s) {
        const double ds = 1e-4;
        auto Ws = [&](double sc) { double F[3][3] = {{sc, 0, 0}, {0, sc, 0}, {0, 0, sc}}; return energyDensity(c, F) * c.omega * sc * sc * sc; };
        // U(V) with V = omega s^3: K = V d2U/dV2 = (U'' - 2U'/s) / (9 omega s)
        const double U1 = Ws(s - ds), U2 = Ws(s), U3 = Ws(s + ds);
        const double d1 = (U3 - U1) / (2 * ds), d2 = (U3 - 2 * U2 + U1) / (ds * ds);
        const double K = (d2 - 2 * d1 / s) / (9 * c.omega * s);
        const double P = -d1 / (3 * c.omega * s * s);
        return std::make_pair(K, P);
    };
    const auto lo = Kat(0.99), hi = Kat(1.01);
    h.kPrime = (hi.second - lo.second) != 0 ? (hi.first - lo.first) / (hi.second - lo.second) : 4.0;

    // Ideal strength under uniaxial [100] strain.
    double best = 0, bestE = 0, prevW = W0, prevS = 0;
    for (int i = 1; i <= 400; ++i) {
        const double e = 0.0015 * i;
        double ev[6] = {e, 0, 0, 0, 0, 0};
        const double We = W(c, ev);
        const double sigma = (We - prevW) / 0.0015;
        if (sigma > best) { best = sigma; bestE = e; }
        if (sigma < prevS && sigma < 0.5 * best) break;
        prevW = We; prevS = sigma;
    }
    h.idealTensile = best;
    h.idealStrain = bestE;

    h.rnn = rnn;
    h.atomsPerM3 = 1.0 / c.omega;
    h.density = p.atomMass / c.omega;
    h.cohesiveEV = -W0 * c.omega / kElectronVolt;
    h.specificHeat = 3.0 * kBoltzmann / p.atomMass;
    const double rho = h.density;
    const double vl = std::sqrt(std::max(1.0, (h.bulk + 4.0 / 3.0 * h.shear) / rho));
    const double vt = std::sqrt(std::max(1.0, h.shear / rho));
    const double vm = std::pow((2.0 / (vt * vt * vt) + 1.0 / (vl * vl * vl)) / 3.0, -1.0 / 3.0);
    const double hbar = 1.054571817e-34;
    h.debyeTemp = hbar / kBoltzmann * std::cbrt(6.0 * kPi * kPi * h.atomsPerM3) * vm;
    h.meltEstimate = h.cohesiveEV * kElectronVolt / (29.0 * kBoltzmann);
    const double gamma = std::max(0.5, 0.5 * (h.kPrime - 1.0));
    h.thermalExpansion = gamma * kBoltzmann / (std::max(1e6, h.bulk) * c.omega);
    h.ok = true;
    if (lat.kind == LatticeKind::Diamond || lat.kind == LatticeKind::HCP || lat.kind == LatticeKind::Custom)
        h.note = "Unrelaxed Cauchy-Born: lattices with internal degrees of freedom overestimate shear stiffness.";
    return h;
}

void applyHomogenized(Material& m, const HomogenizedProps& h) {
    if (!h.ok) return;
    m.density = (float)h.density;
    m.bulkModulus = (float)h.bulk;
    m.shearModulus = (float)std::max(0.0, h.shear);
    m.eosKPrime = (float)std::clamp(h.kPrime, 1.0, 12.0);
    m.cohesiveEnergyEV = (float)h.cohesiveEV;
    m.specificHeat = (float)h.specificHeat;
    m.meltTemp = (float)h.meltEstimate;
    m.thermalExpansion = (float)h.thermalExpansion;
}

} // namespace ap
