// Sub-atomic level: electron force field (eFF).
//
// Model (Su & Goddard, PRL 99, 185003 (2007); Jaramillo-Botero et al., J. Comput.
// Chem. 32, 497 (2011); LAMMPS pair_style eff/cut, pair_eff_inline.h):
//  - nuclei are classical point charges; electrons are floating spherical
//    Gaussian wave packets psi ~ exp(-r^2/s^2) with position, size s and spin.
//  - E = sum_e 3/(2 s^2)                                   (electron kinetic)
//      + sum Zi Zj / R                                     (nucleus-nucleus)
//      - sum Z/r erf(sqrt2 r / s)                          (nucleus-electron)
//      + sum 1/r erf(sqrt2 r / sqrt(s1^2 + s2^2))          (electron-electron)
//      + sum E_Pauli                                       (same / opposite spin)
//    E(up,up) = [S^2/(1-S^2) + (1-rho) S^2/(1+S^2)] dT,  E(up,down) = -rho S^2/(1+S^2) dT
//    dT = 3/2 (1/sb1^2 + 1/sb2^2) - 2 (3 (sb1^2 + sb2^2) - 2 rb^2) / (sb1^2 + sb2^2)^2
//    S  = (2 / (sb1/sb2 + sb2/sb1))^(3/2) exp(-rb^2 / (sb1^2 + sb2^2))
//    with sb = 0.9 s, rb = 1.125 r, rho = -0.2.
//  - Atomic units internally (Hartree, bohr, electron mass). The size coordinate
//    carries a mass of 3/4 m_e (as in eFF / LAMMPS fix nve/eff).
//
// Elements with Z <= 10 are treated with all electrons. Heavier elements use a
// frozen-core pseudo-ion: a point charge equal to the valence electron count plus
// a repulsive Gaussian core potential A exp(-r^2/(s^2 + C)) (eFF-ECP s-type form).
// C = (0.2 r_nn)^2 and A is calibrated per material so the isolated pseudo-atom's
// valence charge has an RMS radius of half the nearest-neighbour spacing. This is
// a qualitative approximation, not a fitted eFF-ECP.
#include "SubAtomic.h"
#include "HashGrid.h"
#include "Parallel.h"
#include "Simulation.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

namespace ap {

namespace {

constexpr double kBohrM = 5.29177210903e-11;        // m
constexpr double kHartreeJ = 4.3597447222071e-18;   // J
constexpr double kMeKg = 9.1093837015e-31;          // kg
constexpr double kAuTimeS = 2.4188843265857e-17;    // s
constexpr double kAuVelMs = kBohrM / kAuTimeS;      // m/s
constexpr double kAmuInMe = 1822.888486209;
constexpr double kEChargeC = 1.602176634e-19;
constexpr double kPauliRe = 0.9, kPauliRc = 1.125, kPauliRho = -0.2;
constexpr double kSqrt2 = 1.4142135623730951;
constexpr double kTwoOverSqrtPi = 1.1283791670955126;
constexpr double kRadialMassFactor = 0.75;
// Physical electron mass. Raising this (fictitious-mass / adiabatic dynamics)
// allows sqrt(scale) larger time steps at the cost of slower electronic response.
constexpr double kElectronMassScale = 1.0;
// Coulomb is summed exactly over all pairs (cheap 1/r for far pairs, full eFF
// terms only where Gaussians overlap). A cutoff is not used: truncating Coulomb
// between separated nuclear and electronic charges breaks local neutrality and
// energy conservation. The O(N^2) cost limits the level to small structures.
constexpr long long kMaxParticles = 30000;
#ifndef ARMOR_EFF_DT_FACTOR
#define ARMOR_EFF_DT_FACTOR 0.2
#endif
constexpr double kDtFactor = ARMOR_EFF_DT_FACTOR; // fraction of the stiffest size-mode period (/2pi)
constexpr double kMinSize = 0.02;      // bohr
constexpr double kMaxSize = 40.0;      // bohr; reflecting bound so unbound packets cannot expand forever
constexpr double kIonizedDistance = 4.0; // bohr from every nucleus
constexpr float kNucleusDisplayRadius = 0.15e-10f; // m
int g_lastRelaxIterations = 0;

// erf(x)/x and its derivative.
inline void erfOverX(double x, double& f, double& df) {
    if (x < 0.05) {
        const double x2 = x * x;
        f = kTwoOverSqrtPi * (1.0 - x2 / 3.0 + x2 * x2 / 10.0 - x2 * x2 * x2 / 42.0);
        df = kTwoOverSqrtPi * x * (-2.0 / 3.0 + 0.4 * x2 - x2 * x2 / 7.0);
    } else {
        f = std::erf(x) / x;
        df = (kTwoOverSqrtPi * std::exp(-x * x) - f) / x;
    }
}

// Point charge q (> 0) and a Gaussian electron of size s: E = -q erf(sqrt2 r/s)/r.
inline void nucElec(double q, double r, double s, double& E, double& dEdr, double& dEds) {
    const double a = kSqrt2 / s;
    double f, df;
    erfOverX(a * r, f, df);
    E = -q * a * f;
    dEdr = -q * a * a * df;
    dEds = q * (a / s) * (f + a * r * df);
}

// Two Gaussian electrons: E = erf(sqrt2 r / sqrt(s1^2+s2^2)) / r.
inline void elecElec(double r, double s1, double s2, double& E, double& dEdr, double& dEds1, double& dEds2) {
    const double ss = s1 * s1 + s2 * s2;
    const double a = kSqrt2 / std::sqrt(ss);
    double f, df;
    erfOverX(a * r, f, df);
    E = a * f;
    dEdr = a * a * df;
    const double g = (f + a * r * df) * a / ss; // -dE/da * da/ds / s
    dEds1 = -g * s1;
    dEds2 = -g * s2;
}

// eFF Pauli term (port of LAMMPS PauliElecElec, returning energy derivatives).
inline void pauli(bool sameSpin, double rc, double re1, double re2, double& E, double& dEdr, double& dEds1,
                  double& dEds2) {
    re1 *= kPauliRe;
    re2 *= kPauliRe;
    rc *= kPauliRc;
    const double ree = re1 * re1 + re2 * re2, rem = re1 * re1 - re2 * re2;
    const double ratioSum = re2 / re1 + re1 / re2;
    const double S = (2.82842712474619 / (ratioSum * std::sqrt(ratioSum))) * std::exp(-rc * rc / ree);
    const double ree2 = ree * ree, ree3 = ree2 * ree, rc2 = rc * rc;
    const double t1 = 1.5 * (1.0 / (re1 * re1) + 1.0 / (re2 * re2));
    const double t2 = 2.0 * (3.0 * ree - 2.0 * rc2) / ree2;
    const double tt = t1 - t2;
    const double dSdr1 = (-1.5 / re1) * (rem / ree) + 2.0 * re1 * rc2 / ree2; // d ln S / d sb1
    const double dSdr2 = (1.5 / re2) * (rem / ree) + 2.0 * re2 * rc2 / ree2;
    const double dSdr = -2.0 * rc / ree;
    const double dTdr1 = -3.0 / (re1 * re1 * re1) - 12.0 * re1 / ree2 + 8.0 * re1 * (-2.0 * rc2 + 3.0 * ree) / ree3;
    const double dTdr2 = -3.0 / (re2 * re2 * re2) - 12.0 * re2 / ree2 + 8.0 * re2 * (-2.0 * rc2 + 3.0 * ree) / ree3;
    const double dTdr = 8.0 * rc / ree2;
    const double S2 = S * S;
    double O, dOdS;
    if (sameSpin) {
        const double om = std::max(1e-12, 1.0 - S2);
        O = S2 / om + (1.0 - kPauliRho) * S2 / (1.0 + S2);
        dOdS = 2.0 * S / (om * om) + (1.0 - kPauliRho) * 2.0 * S / ((1.0 + S2) * (1.0 + S2));
    } else {
        O = -kPauliRho * S2 / (1.0 + S2);
        dOdS = -kPauliRho * 2.0 * S / ((1.0 + S2) * (1.0 + S2));
    }
    const double ratio = tt * dOdS * S;
    E = tt * O;
    dEds1 = kPauliRe * (dTdr1 * O + ratio * dSdr1);
    dEds2 = kPauliRe * (dTdr2 * O + ratio * dSdr2);
    dEdr = kPauliRc * (dTdr * O + ratio * dSdr);
}

// Repulsive core pseudopotential for pseudo-ions: E = A exp(-r^2 / (s^2 + C)).
inline void corePotential(double A, double C, double r, double s, double& E, double& dEdr, double& dEds) {
    const double den = s * s + C;
    E = A * std::exp(-r * r / den);
    dEdr = E * (-2.0 * r / den);
    dEds = E * (2.0 * r * r * s / (den * den));
}

// A set of nuclei + electrons in atomic units.
struct EffSystem {
    int n = 0;
    std::vector<double> x, y, z, vx, vy, vz, fx, fy, fz;
    std::vector<double> s, vs, fs;   // size DOF (electrons only)
    std::vector<double> q;           // nucleus: +charge, electron: -1
    std::vector<double> mass, rmass; // translational / radial mass (a.u.)
    std::vector<double> ecpA, ecpC;  // nucleus core potential (A = 0: none)
    std::vector<double> core;        // pseudo-ion Gaussian charge width (0 = point nucleus)
    std::vector<double> farR2;       // per particle contribution to the far-field threshold
    std::vector<int8_t> spin;        // 0 nucleus, +1 / -1 electron
    std::vector<uint8_t> alive, frozen;
    std::vector<int> parent;         // electron -> nucleus (nucleus -> itself)
    std::vector<std::vector<double>> tacc;
    std::vector<double> tE;
    bool hasEcp = false;
    double epot = 0;

    void resize(int count) {
        n = count;
        for (auto* v : {&x, &y, &z, &vx, &vy, &vz, &fx, &fy, &fz, &s, &vs, &fs, &q, &mass, &rmass, &ecpA, &ecpC, &core, &farR2})
            v->assign(count, 0.0);
        spin.assign(count, 0);
        alive.assign(count, 1);
        frozen.assign(count, 0);
        parent.assign(count, -1);
    }

    void updateFar() {
        const double ke = hasEcp ? 30.0 : 18.0;
        for (int i = 0; i < n; ++i)
            farR2[i] = spin[i] ? ke * s[i] * s[i] : std::max(ecpA[i] > 0 ? 30.0 * ecpC[i] : 0.0, 18.0 * core[i] * core[i]);
    }

    // Nucleus (point or soft-core pseudo-ion) with a Gaussian electron of size se.
    inline void nucleusElectron(int nuc, double r, double se, double& E, double& dEdr, double& dEds) const {
        if (core[nuc] > 0) {
            double e1, d1, ds1, ds2;
            elecElec(r, se, core[nuc], e1, d1, ds1, ds2);
            E = -q[nuc] * e1;
            dEdr = -q[nuc] * d1;
            dEds = -q[nuc] * ds1;
        } else {
            nucElec(q[nuc], r, se, E, dEdr, dEds);
        }
    }

    // Energy + derivative contributions of pair (i, j); F has 4 entries per particle (x, y, z, size).
    inline void pair(int i, int j, double* F, double& Eacc) const {
        const double dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
        const double r2 = dx * dx + dy * dy + dz * dz;
        const double r = std::sqrt(r2);
        double e = 0, dEdr = 0, dsi = 0, dsj = 0;
        const int8_t si = spin[i], sj = spin[j];
        if (r2 > farR2[i] + farR2[j] || (si == 0 && sj == 0 && core[i] == 0 && core[j] == 0)) {
            if (r2 <= 0) return;
            e = q[i] * q[j] / r;
            dEdr = -e / r;
        } else if (si == 0 && sj == 0) { // overlapping soft-core pseudo-ions
            double e1, d1, u1, u2;
            elecElec(r, std::max(core[i], 1e-6), std::max(core[j], 1e-6), e1, d1, u1, u2);
            e = q[i] * q[j] * e1;
            dEdr = q[i] * q[j] * d1;
        } else if (si == 0) {
            nucleusElectron(i, r, s[j], e, dEdr, dsj);
            if (ecpA[i] > 0) {
                double ec, dr, ds;
                corePotential(ecpA[i], ecpC[i], r, s[j], ec, dr, ds);
                e += ec; dEdr += dr; dsj += ds;
            }
        } else if (sj == 0) {
            nucleusElectron(j, r, s[i], e, dEdr, dsi);
            if (ecpA[j] > 0) {
                double ec, dr, ds;
                corePotential(ecpA[j], ecpC[j], r, s[i], ec, dr, ds);
                e += ec; dEdr += dr; dsi += ds;
            }
        } else {
            elecElec(r, s[i], s[j], e, dEdr, dsi, dsj);
            double ep, pr, p1, p2;
            pauli(si == sj, r, s[i], s[j], ep, pr, p1, p2);
            e += ep; dEdr += pr; dsi += p1; dsj += p2;
        }
        Eacc += e;
        if (r > 1e-12) {
            const double k = dEdr / r;
            F[4 * i] += k * dx; F[4 * i + 1] += k * dy; F[4 * i + 2] += k * dz;
            F[4 * j] -= k * dx; F[4 * j + 1] -= k * dy; F[4 * j + 2] -= k * dz;
        }
        F[4 * i + 3] -= dsi;
        F[4 * j + 3] -= dsj;
    }

    // Computes forces (fx..fs) and returns the potential energy (Hartree).
    double computeForces() {
        updateFar();
        const int T = std::max(1, maxThreads());
        if ((int)tacc.size() != T) tacc.assign(T, {});
        tE.assign(T, 0.0);
#pragma omp parallel
        {
            const int t = omp_get_thread_num();
            std::vector<double>& buf = tacc[t];
            buf.assign(size_t(4) * n, 0.0);
            double* F = buf.data();
            double E = 0;
#pragma omp for schedule(dynamic, 4)
            for (int i = 0; i < n; ++i) {
                if (!alive[i]) continue;
                if (spin[i]) {
                    const double si = s[i];
                    E += 1.5 / (si * si);
                    F[4 * i + 3] += 3.0 / (si * si * si);
                }
                for (int j = i + 1; j < n; ++j)
                    if (alive[j]) pair(i, j, F, E);
            }
            tE[t] = E;
        }
        parallelChunks(n, 512, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) {
                double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
                for (const auto& buf : tacc) { a0 += buf[4 * i]; a1 += buf[4 * i + 1]; a2 += buf[4 * i + 2]; a3 += buf[4 * i + 3]; }
                fx[i] = a0; fy[i] = a1; fz[i] = a2; fs[i] = spin[i] ? a3 : 0.0;
            }
        });
        double E = 0;
        for (double e : tE) E += e;
        epot = E;
        return E;
    }

    // FIRE minimisation of electron positions and sizes with nuclei held fixed.
    // Preconditioned by s^2 so tight core electrons and diffuse valence electrons
    // converge at similar rates (their stiffness scales roughly as 1/s^2..1/s^4).
    int relaxElectrons(int maxIter, double tol) {
        std::vector<double> ux(n, 0), uy(n, 0), uz(n, 0), us(n, 0), pc(n, 0);
        double dt = 0.03, alpha = 0.1;
        const double dtMax = 0.15;
        int npos = 0, it = 0;
        for (; it < maxIter; ++it) {
            computeForces();
            double fmax = 0, P = 0, vn = 0, fn = 0;
            for (int i = 0; i < n; ++i) {
                if (!spin[i] || !alive[i]) continue;
                fmax = std::max({fmax, std::fabs(fx[i]), std::fabs(fy[i]), std::fabs(fz[i]), std::fabs(fs[i])});
                pc[i] = std::clamp(s[i] * s[i], 0.05, 4.0);
                const double gx = pc[i] * fx[i], gy = pc[i] * fy[i], gz = pc[i] * fz[i], gs = pc[i] * fs[i];
                P += gx * ux[i] + gy * uy[i] + gz * uz[i] + gs * us[i];
                vn += ux[i] * ux[i] + uy[i] * uy[i] + uz[i] * uz[i] + us[i] * us[i];
                fn += gx * gx + gy * gy + gz * gz + gs * gs;
            }
            if (fmax < tol) break;
            if (P > 0) {
                const double mix = fn > 0 ? alpha * std::sqrt(vn / fn) : 0.0;
                for (int i = 0; i < n; ++i) {
                    if (!spin[i]) continue;
                    ux[i] = (1 - alpha) * ux[i] + mix * pc[i] * fx[i];
                    uy[i] = (1 - alpha) * uy[i] + mix * pc[i] * fy[i];
                    uz[i] = (1 - alpha) * uz[i] + mix * pc[i] * fz[i];
                    us[i] = (1 - alpha) * us[i] + mix * pc[i] * fs[i];
                }
                if (++npos > 5) { dt = std::min(dt * 1.1, dtMax); alpha *= 0.99; }
            } else {
                std::fill(ux.begin(), ux.end(), 0.0); std::fill(uy.begin(), uy.end(), 0.0);
                std::fill(uz.begin(), uz.end(), 0.0); std::fill(us.begin(), us.end(), 0.0);
                dt *= 0.5;
                alpha = 0.1;
                npos = 0;
            }
            for (int i = 0; i < n; ++i) {
                if (!spin[i] || !alive[i]) continue;
                ux[i] += dt * pc[i] * fx[i]; uy[i] += dt * pc[i] * fy[i]; uz[i] += dt * pc[i] * fz[i];
                us[i] += dt * pc[i] * fs[i];
                x[i] += dt * ux[i]; y[i] += dt * uy[i]; z[i] += dt * uz[i];
                s[i] = std::clamp(s[i] + dt * us[i], kMinSize, kMaxSize);
            }
        }
        g_lastRelaxIterations = it;
        return it;
    }

    double kinetic() const {
        double ke = 0;
        for (int i = 0; i < n; ++i) {
            if (!alive[i]) continue;
            ke += 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
            if (spin[i]) ke += 0.5 * rmass[i] * vs[i] * vs[i];
        }
        return ke;
    }
};

// 26 candidate directions (faces, corners, edges of a cube).
const std::vector<Vec3>& candidateDirections() {
    static const std::vector<Vec3> dirs = [] {
        std::vector<Vec3> d;
        for (int k = -1; k <= 1; ++k)
            for (int j = -1; j <= 1; ++j)
                for (int i = -1; i <= 1; ++i)
                    if (i || j || k) d.push_back(normalize(Vec3(float(i), float(j), float(k))));
        // Tetrahedral first so 4-electron shells come out sp3-like.
        std::stable_sort(d.begin(), d.end(), [](const Vec3& a, const Vec3& b) {
            auto tet = [](const Vec3& v) {
                return std::fabs(std::fabs(v.x) - std::fabs(v.y)) < 1e-3f && std::fabs(std::fabs(v.y) - std::fabs(v.z)) < 1e-3f &&
                       v.x * v.y * v.z > 0;
            };
            return tet(a) && !tet(b);
        });
        return d;
    }();
    return dirs;
}

Vec3 pickDirection(const std::vector<Vec3>& used) {
    const auto& cands = candidateDirections();
    if (used.empty()) return cands[0];
    Vec3 best = cands[0];
    float bestScore = -2;
    for (const Vec3& c : cands) {
        float worst = 2;
        for (const Vec3& u : used) worst = std::min(worst, 1.f - dot(c, u));
        if (worst > bestScore + 1e-4f) { bestScore = worst; best = c; }
    }
    return best;
}

struct ElementModel {
    int Z = 1;
    bool allElectron = true;
    double charge = 1;   // nuclear / pseudo-ion charge
    int nCore = 0;       // explicit core electrons (all-electron atoms)
    int nValence = 1;
    double ecpA = 0, ecpC = 0, core = 0;
};

ElementModel elementFor(const Material& m) {
    ElementModel e;
    e.Z = std::clamp(m.atomicNumber, 1, 118);
    e.allElectron = e.Z <= 10;
    if (e.allElectron) {
        e.charge = e.Z;
        e.nCore = e.Z > 2 ? 2 : 0;
        e.nValence = e.Z - e.nCore;
    } else {
        e.nValence = std::clamp(m.valenceElectrons, 1, std::min(e.Z, 26));
        e.charge = e.nValence;
    }
    return e;
}

double coreSize(int Z) { return 3.0 / ((std::max(1, Z) - 0.3) * 2.0 * kSqrt2 / std::sqrt(kPi)); }

// Places one atom's electrons into `sys` starting at `next`; directions toward bonded neighbours first.
void placeElectrons(EffSystem& sys, int nucleus, const ElementModel& el, double rnn, const std::vector<Vec3>& bondDirs,
                    const std::vector<double>& bondDist, const std::vector<int>& bondPartner, int& next) {
    const double cx = sys.x[nucleus], cy = sys.y[nucleus], cz = sys.z[nucleus];
    auto add = [&](double px, double py, double pz, double size, int8_t spin) {
        const int e = next++;
        sys.x[e] = px; sys.y[e] = py; sys.z[e] = pz;
        sys.s[e] = size;
        sys.spin[e] = spin;
        sys.q[e] = -1.0;
        sys.mass[e] = kElectronMassScale;
        sys.rmass[e] = kRadialMassFactor * kElectronMassScale;
        sys.parent[e] = nucleus;
    };
    if (el.nCore > 0) {
        const double sc = coreSize(el.Z);
        add(cx + 1e-3, cy, cz, sc, 1);
        add(cx - 1e-3, cy, cz, sc, -1);
    }
    std::vector<Vec3> used;
    int up = 0, down = 0;
    const double sv = std::clamp(0.4 * rnn, 0.6, 3.0);
    for (int k = 0; k < el.nValence; ++k) {
        if (k < (int)bondDirs.size()) {
            const Vec3 d = bondDirs[k];
            const double r = 0.48 * bondDist[k];
            const int8_t sp = nucleus < bondPartner[k] ? 1 : -1;
            (sp > 0 ? up : down)++;
            used.push_back(d);
            add(cx + d.x * r, cy + d.y * r, cz + d.z * r, sv, sp);
        } else {
            const Vec3 d = pickDirection(used);
            used.push_back(d);
            const double r = 0.35 * rnn;
            const int8_t sp = up <= down ? 1 : -1;
            (sp > 0 ? up : down)++;
            add(cx + d.x * r, cy + d.y * r, cz + d.z * r, sv, sp);
        }
    }
}

// Breaks exact symmetries of the initial guess (deterministic): same-spin
// electrons that coincide sit on a force-free saddle of the Pauli term that
// the relaxation cannot leave, so give every packet a tiny offset and make sure
// no two same-spin packets start closer than 0.3 bohr.
void jitterElectrons(EffSystem& sys, int first) {
    uint32_t state = 2463534242u;
    auto rnd = [&]() {
        state ^= state << 13; state ^= state >> 17; state ^= state << 5;
        return (state & 0xFFFFFF) / double(0xFFFFFF) - 0.5;
    };
    for (int e = first; e < sys.n; ++e) {
        sys.x[e] += 0.04 * rnd(); sys.y[e] += 0.04 * rnd(); sys.z[e] += 0.04 * rnd();
        sys.s[e] *= 1.0 + 0.02 * rnd();
    }
    for (int pass = 0; pass < 4; ++pass) {
        bool moved = false;
        for (int i = first; i < sys.n; ++i)
            for (int j = i + 1; j < sys.n; ++j) {
                if (sys.spin[i] != sys.spin[j]) continue;
                const double dx = sys.x[j] - sys.x[i], dy = sys.y[j] - sys.y[i], dz = sys.z[j] - sys.z[i];
                if (dx * dx + dy * dy + dz * dz >= 0.09) continue;
                sys.x[j] += 0.3 * (rnd() + 0.5); sys.y[j] += 0.3 * rnd(); sys.z[j] += 0.3 * rnd();
                moved = true;
            }
        if (!moved) break;
    }
}

// Calibrates the core-potential amplitude so the isolated pseudo-atom's valence
// charge has an RMS radius of half the nearest-neighbour distance.
void calibrateEcp(ElementModel& el, double rnn) {
    el.core = 0.15 * rnn;
    el.ecpC = (0.2 * rnn) * (0.2 * rnn);
    const double target = 0.75 * rnn;
    // Core repulsion height as a fraction f of the soft ion's Coulomb depth at the
    // centre. Too little and same-spin valence electrons merge at the centre (eFF's
    // same-spin Pauli term stays finite there); too much and the atom is too large.
    const double depth = el.charge * 2.0 * kSqrt2 / std::sqrt(kPi) / std::sqrt(el.core * el.core + el.ecpC);
    struct Trial { double rms, rmax, maxS; };
    auto trial = [&](double A) {
        EffSystem s;
        s.resize(1 + el.nValence);
        s.hasEcp = true;
        s.q[0] = el.charge;
        s.ecpA[0] = A;
        s.ecpC[0] = el.ecpC;
        s.core[0] = el.core;
        s.mass[0] = 1e9;
        s.parent[0] = 0;
        int next = 1;
        ElementModel noCore = el;
        noCore.nCore = 0;
        placeElectrons(s, 0, noCore, rnn, {}, {}, {}, next);
        jitterElectrons(s, 1);
        s.relaxElectrons(6000, 1e-5);
        Trial t{0, 0, 0};
        for (int i = 1; i < s.n; ++i) {
            const double r2 = s.x[i] * s.x[i] + s.y[i] * s.y[i] + s.z[i] * s.z[i];
            t.rms += r2 + 0.75 * s.s[i] * s.s[i];
            t.rmax = std::max(t.rmax, std::sqrt(r2));
            for (int j = i + 1; j < s.n; ++j) {
                if (s.spin[i] != s.spin[j]) continue;
                const double dx = s.x[j] - s.x[i], dy = s.y[j] - s.y[i], dz = s.z[j] - s.z[i];
                const double a = kPauliRe * s.s[i], b = kPauliRe * s.s[j], rs = b / a + a / b;
                const double rb2 = kPauliRc * kPauliRc * (dx * dx + dy * dy + dz * dz);
                t.maxS = std::max(t.maxS, 2.82842712474619 / (rs * std::sqrt(rs)) * std::exp(-rb2 / (a * a + b * b)));
            }
        }
        t.rms = std::sqrt(t.rms / (s.n - 1));
        return t;
    };
    double bestF = 1.0, bestErr = 1e30;
    for (double f = 0.4; f <= 1.501; f += 0.05) {
        const Trial t = trial(f * depth);
        const bool valid = t.maxS < 0.5 && t.rmax < 1.2 * rnn;
        const double err = std::fabs(t.rms - target) + (valid ? 0.0 : 1e6);
        if (err < bestErr) { bestErr = err; bestF = f; }
    }
    el.ecpA = bestF * depth;
#ifdef ARMOR_EFF_DEBUG
    std::printf("ECP Z=%d q=%.0f rnn=%.2f core=%.2f C=%.3f A=%.4g rms=%.3f target=%.3f\n", el.Z, el.charge, rnn, el.core,
                el.ecpC, el.ecpA, trial(el.ecpA).rms, target);
#endif
}

} // namespace

struct SubAtomicSolver::Impl {
    EffSystem sys;
    int nNuc = 0;
    std::vector<double> rnn;     // per nucleus, bohr
    double dtBase = 0.005, sMinBase = 1.0, dt = 0.005, dtEcp = 1e30;
    bool forcesValid = false;
    Stats stats;

    double minSize() const {
        double sm = 1e30;
        for (int i = 0; i < sys.n; ++i)
            if (sys.spin[i] && sys.alive[i]) sm = std::min(sm, sys.s[i]);
        return sm > 1e29 ? 1.0 : sm;
    }
    // Stable step from the stiffest size mode (kinetic curvature 9/s^4 bounds E'').
    static double dtForSize(double smin) {
        return kDtFactor * smin * smin * std::sqrt(kRadialMassFactor * kElectronMassScale / 9.0);
    }

    void writeBack(ParticleStore& st) const {
        parallelChunks(sys.n, 1024, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) {
                st.pos[i] = Vec3(float(sys.x[i] * kBohrM), float(sys.y[i] * kBohrM), float(sys.z[i] * kBohrM));
                st.vel[i] = Vec3(float(sys.vx[i] * kAuVelMs), float(sys.vy[i] * kAuVelMs), float(sys.vz[i] * kAuVelMs));
                if (sys.spin[i]) st.radius[i] = float(sys.s[i] * kBohrM);
            }
        });
    }
};

SubAtomicSolver::SubAtomicSolver() : impl_(std::make_unique<Impl>()) {}
SubAtomicSolver::~SubAtomicSolver() = default;

bool SubAtomicSolver::build(Simulation& sim, std::string& error) {
    Impl& I = *impl_;
    ParticleStore& st = sim.store();
    const std::vector<Material>& mats = sim.materials();
    const int n0 = (int)st.size();
    if (n0 == 0) { error = "No atoms to expand into nuclei and electrons."; return false; }

    // Element model per material (pseudo-ion core potentials calibrated once per material).
    std::vector<ElementModel> models(mats.size());
    std::vector<double> matRnn(mats.size(), 0.0);
    for (int i = 0; i < n0; ++i) matRnn[st.mat[i]] = std::max(matRnn[st.mat[i]], 2.0 * st.radius[i] / kBohrM);
    bool anyEcp = false;
    for (size_t m = 0; m < mats.size(); ++m) {
        models[m] = elementFor(mats[m]);
        if (!models[m].allElectron && matRnn[m] > 0) { calibrateEcp(models[m], matRnn[m]); anyEcp = true; }
    }
    long long nElec = 0;
    for (int i = 0; i < n0; ++i) {
        const ElementModel& el = models[st.mat[i]];
        nElec += el.nCore + el.nValence;
    }
    const long long total = n0 + nElec;
    if (total > kMaxParticles) {
        error = "Sub-atomic level would need " + std::to_string(total) +
                " nuclei + electrons; it is limited to " + std::to_string(kMaxParticles) +
                " (exact all-pairs Coulomb). Use a smaller structure or the atomic level.";
        return false;
    }

    EffSystem& S = I.sys;
    S.resize(int(total));
    S.hasEcp = anyEcp;
    I.nNuc = n0;
    I.rnn.assign(n0, 0.0);
    for (int i = 0; i < n0; ++i) {
        const ElementModel& el = models[st.mat[i]];
        S.x[i] = st.pos[i].x / kBohrM; S.y[i] = st.pos[i].y / kBohrM; S.z[i] = st.pos[i].z / kBohrM;
        S.vx[i] = st.vel[i].x / kAuVelMs; S.vy[i] = st.vel[i].y / kAuVelMs; S.vz[i] = st.vel[i].z / kAuVelMs;
        S.q[i] = el.charge;
        S.mass[i] = mats[st.mat[i]].atomicMass * kAmuInMe; // physical nuclear mass
        S.ecpA[i] = el.ecpA;
        S.ecpC[i] = el.ecpC;
        S.core[i] = el.core;
        S.parent[i] = i;
        S.frozen[i] = (st.flags[i] & PF_FIXED) ? 1 : 0;
        S.alive[i] = (st.flags[i] & PF_DEAD) ? 0 : 1;
        I.rnn[i] = 2.0 * st.radius[i] / kBohrM;
    }

    // Bond directions from nearest neighbours in the same bonding group.
    float cellM = 0;
    for (int i = 0; i < n0; ++i) cellM = std::max(cellM, 2.f * st.radius[i] * 1.6f);
    HashGrid grid;
    grid.build(st.pos.data(), size_t(n0), std::max(cellM, 1e-12f), st.flags.data(), PF_DEAD);
    int next = n0;
    for (int i = 0; i < n0; ++i) {
        const ElementModel& el = models[st.mat[i]];
        std::vector<std::pair<double, int>> nb;
        grid.forEachNear(st.pos[i], [&](uint32_t j) {
            if (int(j) == i || st.group[j] != st.group[i]) return;
            const double d = length(st.pos[j] - st.pos[i]) / kBohrM;
            if (d < 1.6 * I.rnn[i]) nb.push_back({d, int(j)});
        });
        std::sort(nb.begin(), nb.end());
        std::vector<Vec3> dirs;
        std::vector<double> dist;
        std::vector<int> partner;
        if (!nb.empty()) {
            const double dmin = nb.front().first;
            for (const auto& p : nb) {
                if (p.first > 1.25 * dmin || (int)dirs.size() >= el.nValence) break;
                const Vec3 d = normalize(Vec3(float(S.x[p.second] - S.x[i]), float(S.y[p.second] - S.y[i]), float(S.z[p.second] - S.z[i])));
                dirs.push_back(d);
                dist.push_back(p.first);
                partner.push_back(p.second);
            }
        }
        placeElectrons(S, i, el, I.rnn[i], dirs, dist, partner, next);
    }

    // Electronic ground state with nuclei frozen.
    jitterElectrons(S, n0);
    const int iters = S.relaxElectrons(20000, 1e-4);
    (void)iters;
    // Electrons inherit their nucleus's velocity (projectile bulk motion + thermal).
    for (int e = n0; e < S.n; ++e) {
        const int p = S.parent[e];
        S.vx[e] = S.vx[p]; S.vy[e] = S.vy[p]; S.vz[e] = S.vz[p];
        S.vs[e] = 0;
    }
    S.computeForces();
    I.forcesValid = true;
    I.sMinBase = I.minSize();
    // Core-repulsion curvature 2A/C bounds the step too (pseudo-ions only).
    for (int i = 0; i < n0; ++i)
        if (S.ecpA[i] > 0 && S.ecpC[i] > 0)
            I.dtEcp = std::min(I.dtEcp, 0.2 / std::sqrt(2.0 * S.ecpA[i] / S.ecpC[i] / kElectronMassScale));
    I.dtBase = std::min(Impl::dtForSize(I.sMinBase), I.dtEcp);
    I.dt = I.dtBase;

    // ---- populate the particle store ----
    st.resize(size_t(S.n));
    for (int i = 0; i < S.n; ++i) {
        const int p = S.parent[i];
        if (i < n0) {
            st.mass[i] = float(S.mass[i] / kAmuInMe * kAmu);
            st.radius[i] = kNucleusDisplayRadius;
            st.charge[i] = float(S.q[i] * kEChargeC);
            st.intact[i] = 1;
            st.coord0[i] = 1;
            continue;
        }
        st.mass[i] = float(kMeKg * kElectronMassScale);
        st.vol[i] = float(std::pow(S.s[i] * kBohrM, 3.0));
        st.radius[i] = float(S.s[i] * kBohrM);
        st.temp[i] = st.temp[p];
        st.melt[i] = 0; st.epsP[i] = 0; st.rate[i] = 0; st.theta[i] = 0; st.mw[i] = 0;
        st.tRef[i] = st.tRef[p]; st.heat[i] = 0;
        st.charge[i] = float(-kEChargeC);
        st.potential[i] = 0; st.currentDensity[i] = 0;
        st.mat[i] = st.mat[p];
        st.group[i] = st.group[p];
        st.part[i] = st.part[p];
        st.flags[i] = uint8_t(PF_ELECTRON | (S.spin[i] > 0 ? PF_SPINUP : 0) | (st.flags[p] & (PF_PROJECTILE | PF_FIXED | PF_DEAD)));
        st.awake[i] = 1; st.contact[i] = 0; st.intact[i] = 1; st.bulkBonds[i] = 0; st.quiet[i] = 0; st.coord0[i] = 1;
        st.bStart[i] = 0; st.bCount[i] = 0;
        st.force[i] = Vec3();
        S.alive[i] = (st.flags[i] & PF_DEAD) ? 0 : 1;
    }
    I.writeBack(st);
    updateDerived(sim);
    return true;
}

double SubAtomicSolver::step(Simulation& sim) {
    Impl& I = *impl_;
    EffSystem& S = I.sys;
    ParticleStore& st = sim.store();
    if (S.n == 0 || (int)st.size() != S.n) return 0;
    bool aliveChanged = false;
    for (int i = 0; i < S.n; ++i) {
        const uint8_t a = (st.flags[i] & PF_DEAD) ? 0 : 1;
        if (a != S.alive[i]) { S.alive[i] = a; aliveChanged = true; }
    }
    if (!I.forcesValid || aliveChanged) { S.computeForces(); I.forcesValid = true; }

    // Time step: stiffest electron size mode, plus a displacement limit.
    const double smin = I.minSize();
    if (smin < 0.9 * I.sMinBase) { I.sMinBase = smin; I.dtBase = std::min(Impl::dtForSize(smin), I.dtEcp); }
    double vmax2 = 0;
    for (int i = 0; i < S.n; ++i)
        if (S.alive[i]) vmax2 = std::max(vmax2, S.vx[i] * S.vx[i] + S.vy[i] * S.vy[i] + S.vz[i] * S.vz[i]);
    double dt = I.dtBase;
    if (vmax2 > 0) dt = std::min(dt, 0.05 * smin / std::sqrt(vmax2));
    I.dt = dt;

    auto kick = [&](double h) {
        parallelChunks(S.n, 1024, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) {
                if (!S.alive[i] || S.frozen[i]) continue;
                const double im = h / S.mass[i];
                S.vx[i] += im * S.fx[i]; S.vy[i] += im * S.fy[i]; S.vz[i] += im * S.fz[i];
                if (S.spin[i]) S.vs[i] += h / S.rmass[i] * S.fs[i];
            }
        });
    };
    kick(0.5 * dt);
    parallelChunks(S.n, 1024, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            if (!S.alive[i] || S.frozen[i]) continue;
            S.x[i] += dt * S.vx[i]; S.y[i] += dt * S.vy[i]; S.z[i] += dt * S.vz[i];
            if (S.spin[i]) {
                S.s[i] += dt * S.vs[i];
                if (S.s[i] < kMinSize) { S.s[i] = kMinSize; S.vs[i] = std::fabs(S.vs[i]); }
                if (S.s[i] > kMaxSize) { S.s[i] = kMaxSize; S.vs[i] = -std::fabs(S.vs[i]); }
            }
        }
    });
    S.computeForces();
    kick(0.5 * dt);
    I.writeBack(st);
    return dt * kAuTimeS;
}

void SubAtomicSolver::updateDerived(Simulation& sim) {
    Impl& I = *impl_;
    EffSystem& S = I.sys;
    ParticleStore& st = sim.store();
    if (S.n == 0 || (int)st.size() != S.n) return;
    const int n0 = I.nNuc;

    // Nuclear local kinetic temperature (velocity relative to the same-body neighbourhood mean).
    double maxRnn = 0;
    for (double r : I.rnn) maxRnn = std::max(maxRnn, r);
    double maxS = 0;
    for (int i = n0; i < S.n; ++i)
        if (S.alive[i]) maxS = std::max(maxS, S.s[i]);
    const float cell = float(std::max(2.0 * maxRnn, kIonizedDistance + std::min(maxS, 20.0)) * kBohrM);
    HashGrid grid;
    grid.build(st.pos.data(), st.size(), cell, st.flags.data(), PF_ELECTRON | PF_DEAD);
    std::vector<float> traw(n0, 0.f);
    const float kB = float(kBoltzmann);
    parallelChunks(n0, 256, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            if (!S.alive[i]) continue;
            const float rc = float(1.6 * I.rnn[i] * kBohrM);
            Vec3 p(0, 0, 0);
            float m = 0;
            grid.forEachNear(st.pos[i], [&](uint32_t j) {
                // Same body only: colliding bodies have different bulk velocities.
                if (st.group[j] != st.group[i] || length2(st.pos[j] - st.pos[i]) > rc * rc) return;
                p += st.vel[j] * st.mass[j];
                m += st.mass[j];
            });
            const Vec3 vbar = m > 0 ? p / m : st.vel[i];
            traw[i] = st.mass[i] * length2(st.vel[i] - vbar) / (3.f * kB);
        }
    });
    parallelChunks(n0, 256, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            if (!S.alive[i]) continue;
            const float rc = float(1.6 * I.rnn[i] * kBohrM);
            float sum = 0;
            int c = 0;
            grid.forEachNear(st.pos[i], [&](uint32_t j) {
                if (st.group[j] != st.group[i] || length2(st.pos[j] - st.pos[i]) > rc * rc) return;
                sum += traw[j];
                ++c;
            });
            st.temp[i] = c ? sum / c : traw[i];
        }
    });

    // Electrons: classical translational temperature; ionisation = far from every nucleus.
    const float ionR = float(kIonizedDistance * kBohrM);
    int ionized = 0, ne = 0;
    double keE = 0;
#pragma omp parallel for reduction(+ : ionized, ne, keE) schedule(static)
    for (int i = n0; i < S.n; ++i) {
        if (!S.alive[i]) continue;
        const float ke = 0.5f * st.mass[i] * length2(st.vel[i]);
        st.temp[i] = 2.f * ke / (3.f * kB);
        keE += ke;
        ++ne;
        // Bound if within a few bohr (plus the packet's own size) of some nucleus.
        const float reach = ionR + std::min(st.radius[i], float(20.0 * kBohrM));
        bool bound = false;
        grid.forEachNear(st.pos[i], [&](uint32_t j) {
            if (!bound && length2(st.pos[j] - st.pos[i]) < reach * reach) bound = true;
        });
        if (!bound) ++ionized;
    }

    Stats& out = I.stats;
    out.kinetic = S.kinetic() * kHartreeJ;
    out.potential = S.epot * kHartreeJ;
    out.total = out.kinetic + out.potential;
    int nn = 0;
    for (int i = 0; i < n0; ++i) nn += S.alive[i];
    out.nuclei = nn;
    out.electrons = ne;
    out.ionized = ionized;
    out.electronTemperature = ne ? 2.0 * keE / (3.0 * kBoltzmann * ne) : 0.0;
}

SubAtomicSolver::Stats SubAtomicSolver::stats() const { return impl_->stats; }

} // namespace ap
