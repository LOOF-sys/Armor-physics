// Particle solver.
//
// Coarse-grained levels (level >= 1): ordinary state-based peridynamics (linear
// peridynamic solid) on a lattice of particles. Each particle represents a block
// of material and carries that block's mass, volume, heat capacity and internal
// state. The force law is calibrated from continuum properties (bulk / shear
// modulus, Murnaghan EOS, Johnson-Cook strength with nonlocal J2 return mapping,
// failure strain, spall strength), so results are independent of the
// resolution up to discretisation error: an upscaled particle behaves like the
// aggregate of the atoms it represents.
//
// Atomic level (level 0): molecular dynamics with a Morse pair potential fitted
// per material to cohesive energy, bulk modulus and atomic density.
#include "Simulation.h"
#include "Mesh.h"
#include "Parallel.h"
#include "PotentialsEngine.h"
#include <chrono>
#include <cstdlib>
#include <cstdio>
#include <cstring>
#include <random>
#include <unordered_map>

namespace ap {

namespace {

constexpr int kMaxBonds = 64;
constexpr float kSkinFraction = 0.3f;
constexpr float kKillSpeed2 = 1e5f * 1e5f; // (100 km/s)^2: anything faster is numerically unstable

inline void storeRelaxed(uint8_t& x, uint8_t v) { std::atomic_ref<uint8_t>(x).store(v, std::memory_order_relaxed); }
inline uint8_t loadRelaxed(uint8_t& x) { return std::atomic_ref<uint8_t>(x).load(std::memory_order_relaxed); }
inline uint32_t loadBond(uint32_t& x) { return std::atomic_ref<uint32_t>(x).load(std::memory_order_relaxed); }
inline void storeBond(uint32_t& x, uint32_t v) { std::atomic_ref<uint32_t>(x).store(v, std::memory_order_relaxed); }

LatticeDef latticeFor(LatticeKind k, const Part* part, const Material& m) {
    if (k == LatticeKind::Custom) {
        if (part && part->lattice == LatticeKind::Custom) return makeLattice(k, part->customBasis, part->customCell);
        return makeLattice(k, m.crystalBasis, m.crystalCell);
    }
    static const std::vector<LatticeDef> cache = [] {
        std::vector<LatticeDef> v;
        for (int i = 0; i < (int)LatticeKind::Count; ++i) v.push_back(makeLattice((LatticeKind)i));
        return v;
    }();
    return cache[(int)k];
}

Simulation::MatConst makeMatConst(const Material& m) {
    Simulation::MatConst c{};
    c.rho = m.density;
    c.K = std::max(1e6f, m.bulkModulus);
    c.G = std::max(0.f, m.shearModulus);
    c.A = std::max(0.f, m.yieldA);
    c.B = std::max(0.f, m.hardenB);
    c.n = m.hardenN;
    c.C = m.rateC;
    c.m = std::max(0.05f, m.thermalM);
    c.pressHard = m.pressureHardening;
    c.maxStrength = m.maxStrength > 0 ? m.maxStrength : 1e30f;
    c.tensile = m.tensileStrength;
    c.failStrain = m.failureStrain > 0 ? m.failureStrain : 1e-6f;
    c.friction = m.friction;
    c.Tm = m.meltTemp;
    c.Lf = std::max(1.f, m.latentHeat);
    c.Tb = std::max(m.meltTemp + 1.f, m.boilTemp);
    c.Lv = std::max(1.f, m.vaporHeat);
    c.cp = std::max(1.f, m.specificHeat);
    c.k = std::max(0.f, m.conductivity);
    c.alpha = m.thermalExpansion;
    c.emiss = m.emissivity;
    c.Kp = std::max(1.f, m.eosKPrime);
    c.gurney = m.gurneyEnergy;
    c.detV = m.detonationVelocity > 0.f ? m.detonationVelocity : 6930.f;
    c.detQ = std::max(0.f, m.detonationHeat);
    c.wwP = std::max(0.f, m.shockInitPressure);
    c.wwE = m.gurneyEnergy > 0.f ? std::max(0.f, m.shockInitEnergy) : 0.f;
    c.wwD = std::max(0.f, m.shockInitDiameter);
    c.hugC0 = m.mgC0 > 0.f ? m.mgC0 : std::sqrt(c.K / std::max(1.f, m.density));
    c.hugS = m.mgS1 > 0.f ? m.mgS1 : 1.5f;
    c.brittle = m.brittle;
    c.granular = m.granular;
    const float E = m.shearModulus > 0 ? m.youngsModulus() : 3.f * c.K;
    c.sCrit = m.brittle ? std::max(1e-5f, m.tensileStrength / std::max(1e6f, E)) : 1e9f;
    c.spallTheta = m.tensileStrength > 0 ? m.tensileStrength / c.K : 0.f;
    c.adv = false;
    c.dmg = 0;
    c.erosion = 1e30f;
    c.tab = nullptr;
    return c;
}

// Flow stress. p is the (Cauchy) pressure, D the continuum damage (advanced models).
inline float yieldStress(const Simulation::MatConst& c, float epsP, float rate, float T, float p, float melt, float D = 0.f) {
    if (melt >= 1.f) return 0.f;
    const float Ts = (T - kRoomTemp) / std::max(1.f, c.Tm - kRoomTemp);
    const float soft = Ts > 0.f ? (Ts >= 1.f ? 0.f : 1.f - std::pow(Ts, c.m)) : 1.f;
    if (c.adv && c.dmg >= 2) {
        // JH-2 (ceramics) / RHT (concrete): pressure-dependent intact and fractured surfaces,
        // interpolated by damage.  s* = s_i* - D (s_i* - s_f*).
        const float rf = (c.sC > 0.f && rate > c.sRate) ? 1.f + c.sC * std::log(rate / c.sRate) : 1.f;
        const float Ps = p / c.sP;
        const float PT = Ps + c.sT;
        float si = PT > 0.f ? c.sA * std::pow(PT, c.sN) * rf : 0.f;
        float sf = Ps > 0.f ? c.sB * std::pow(Ps, c.sM) * (c.dmg == 2 ? rf : 1.f) : 0.f;
        if (c.sFmax > 0.f) sf = std::min(sf, c.sFmax);
        if (c.dmg == 3) sf = std::min(sf, si); // RHT: the residual surface never exceeds the failure surface
        const float s = si - std::clamp(D, 0.f, 1.f) * (si - sf);
        return std::min(std::max(0.f, s) * c.sSig, c.maxStrength) * soft;
    }
    if (c.A <= 0.f && c.B <= 0.f) return 0.f;
    float Y = c.A;
    if (c.B > 0.f && epsP > 0.f) Y += c.B * std::pow(epsP, c.n);
    if (c.C > 0.f && rate > 1.f) Y *= 1.f + c.C * std::log(rate);
    if (c.pressHard > 0.f && p > 0.f) Y = std::min(Y + c.pressHard * p, c.maxStrength);
    return Y * soft;
}

// Murnaghan compression curve as a function of the volume ratio J.
inline void murnaghan(const Simulation::MatConst& c, float J, float& P, float& K) {
    const float f = std::pow(J, -c.Kp);
    P = c.K / c.Kp * (f - 1.f);
    K = c.K * f;
}
inline double murnaghanEnergy(const Simulation::MatConst& c, double J) {
    const double Kp = c.Kp;
    if (std::fabs(Kp - 1.0) < 1e-6) return c.K * (J * std::log(J) - J + 1.0); // limit Kp -> 1
    return double(c.K) / Kp * ((std::pow(J, 1.0 - Kp) - 1.0) / (Kp - 1.0) - (1.0 - J));
}

// Equation of state. theta = mechanical dilatation; p > 0 = compression.
// Legacy: Murnaghan with J = 1 + theta, linear in tension.
// Advanced: J = (1 + theta/3)^3 (exact for isotropic stretch, since the LPS dilatation is
// linear in bond stretch), compression from the material's table (Mie-Grueneisen cold curve
// or JH-2 polynomial) or Murnaghan; p is the nominal pressure P J^(2/3) (force per reference
// area), so the force state stays the exact gradient of eosEnergy(). *pc = Cauchy pressure.
inline void eos(const Simulation::MatConst& c, float theta, float& p, float& Kt, float* pc = nullptr) {
    if (!c.adv) {
        if (theta < 0.f) {
            const float J = std::max(0.2f, 1.f + theta);
            const float f = std::pow(J, -c.Kp);
            p = c.K / c.Kp * (f - 1.f);
            Kt = c.K * f / J;
        } else {
            p = -c.K * theta;
            Kt = c.K;
        }
        if (pc) *pc = p;
        return;
    }
    const float s = std::max(0.45f, 1.f + theta * (1.f / 3.f));
    const float J = s * s * s;
    float P, K;
    if (J >= 1.f) { P = -c.K * (J - 1.f); K = c.K; }
    else if (c.tab) c.tab->eval(J, P, K);
    else murnaghan(c, J, P, K);
    p = P * s * s;
    Kt = K * s;
    if (pc) *pc = P;
}

// Volumetric strain-energy density (J/m^3 of reference volume) consistent with eos().
inline double eosEnergy(const Simulation::MatConst& c, float theta) {
    if (!c.adv) {
        if (theta >= 0.f) return 0.5 * double(c.K) * theta * theta;
        return murnaghanEnergy(c, std::max(0.2, 1.0 + double(theta)));
    }
    const double s = std::max(0.45, 1.0 + double(theta) / 3.0);
    const double J = s * s * s;
    if (J >= 1.0) return 0.5 * double(c.K) * (J - 1.0) * (J - 1.0);
    if (c.tab) return c.tab->energy(float(J));
    return murnaghanEnergy(c, J);
}

// Fills E (trapezoid of the piecewise-linear p, so energy(J) is its exact integral) and K.
void finishEosTable(EosTable& t) {
    const int n = t.n;
    t.E.assign(n, 0.0);
    for (int i = n - 2; i >= 0; --i) t.E[i] = t.E[i + 1] + 0.5 * double(t.dJ) * (double(t.p[i]) + t.p[i + 1]);
    t.K.assign(n, 0.f);
    for (int i = 0; i < n; ++i) {
        const int a = std::max(0, i - 1), b = std::min(n - 1, i + 1);
        const float J = t.Jlo + i * t.dJ;
        t.K[i] = -J * (t.p[b] - t.p[a]) / (float(b - a) * t.dJ);
    }
    t.slopeLo = std::max(0.f, (t.p[0] - t.p[1]) / t.dJ);
}

// Mie-Grueneisen cold (reference-isotherm) curve from the shock Hugoniot Us = C0 + S1 up:
//   p_H = rho0 C0^2 eta / (1 - S1 eta)^2,  E_H = p_H eta / 2  (eta = 1 - J, energies per V0)
//   p - p_ref = Gamma0 (E - E_ref)  (rho Gamma = rho0 Gamma0)
// so the reference curve satisfies dE_c/dJ = -p_c = -p_H + Gamma0 (E_H - E_c), E_c(1) = 0.
// Thermal pressure is added separately through the thermal dilatation (alpha = Gamma0 cp / (3 C0^2)).
std::unique_ptr<EosTable> mieGruneisenTable(double rho0, double C0, double S1, double G0) {
    auto t = std::make_unique<EosTable>();
    t->n = 1024;
    t->Jlo = float(std::max(0.35, 1.0 - 0.8 / std::max(0.5, S1)));
    t->dJ = (1.f - t->Jlo) / float(t->n - 1);
    t->inv = 1.f / t->dJ;
    t->p.assign(t->n, 0.f);
    auto pH = [&](double J) { const double e = 1.0 - J, d = 1.0 - S1 * e; return rho0 * C0 * C0 * e / (d * d); };
    auto rhs = [&](double J, double Ec) { const double ph = pH(J); return -ph + G0 * (0.5 * ph * (1.0 - J) - Ec); };
    double Ec = 0.0, J = 1.0;
    const int sub = 8;
    const double h = -double(t->dJ) / sub; // integrate towards compression
    for (int i = t->n - 1; i >= 0; --i) {
        if (i < t->n - 1)
            for (int k = 0; k < sub; ++k) { // RK4
                const double k1 = rhs(J, Ec), k2 = rhs(J + 0.5 * h, Ec + 0.5 * h * k1);
                const double k3 = rhs(J + 0.5 * h, Ec + 0.5 * h * k2), k4 = rhs(J + h, Ec + h * k3);
                Ec += h / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4);
                J += h;
            }
        const double Jn = t->Jlo + i * double(t->dJ);
        const double ph = pH(Jn);
        const double pc = ph - G0 * (0.5 * ph * (1.0 - Jn) - Ec);
        t->p[i] = float(std::max(pc, 0.2 * ph)); // guard against unphysical softening far off the fit range
    }
    finishEosTable(*t);
    return t;
}

// JH-2 polynomial EOS in compression: P = K1 mu + K2 mu^2 + K3 mu^3, mu = 1/J - 1.
std::unique_ptr<EosTable> polynomialTable(double K1, double K2, double K3) {
    auto t = std::make_unique<EosTable>();
    t->n = 1024;
    t->Jlo = 0.5f;
    t->dJ = (1.f - t->Jlo) / float(t->n - 1);
    t->inv = 1.f / t->dJ;
    t->p.assign(t->n, 0.f);
    for (int i = 0; i < t->n; ++i) {
        const double J = t->Jlo + i * double(t->dJ), mu = 1.0 / J - 1.0;
        t->p[i] = float(std::max(K1 * mu + K2 * mu * mu + K3 * mu * mu * mu, 0.25 * K1 * mu));
    }
    finishEosTable(*t);
    return t;
}

inline float harmonic(float a, float b) { return (a + b) > 0.f ? 2.f * a * b / (a + b) : 0.f; }

template <class Pred>
void compactIndices(int n, Pred pred, std::vector<uint32_t>& out) {
    // Cheap per-item work: below ~64k items a serial loop beats OpenMP fork/join,
    // whose latency balloons when the OS deschedules worker threads.
    if (n < 65536) {
        out.clear();
        for (int i = 0; i < n; ++i)
            if (pred(i)) out.push_back(uint32_t(i));
        return;
    }
    const int chunk = 16384;
    const int nc = (n + chunk - 1) / chunk;
    std::vector<uint32_t> counts(size_t(nc) + 1, 0);
#pragma omp parallel for schedule(static)
    for (int c = 0; c < nc; ++c) {
        uint32_t cnt = 0;
        const int e = std::min(n, (c + 1) * chunk);
        for (int i = c * chunk; i < e; ++i) cnt += pred(i) ? 1u : 0u;
        counts[size_t(c) + 1] = cnt;
    }
    for (int c = 0; c < nc; ++c) counts[size_t(c) + 1] += counts[c];
    out.resize(counts[nc]);
#pragma omp parallel for schedule(static)
    for (int c = 0; c < nc; ++c) {
        uint32_t w = counts[c];
        const int e = std::min(n, (c + 1) * chunk);
        for (int i = c * chunk; i < e; ++i)
            if (pred(i)) out[w++] = uint32_t(i);
    }
}

} // namespace

void EosTable::eval(float J, float& P, float& Kt) const {
    if (J <= Jlo) {
        P = p[0] + slopeLo * (Jlo - J);
        Kt = std::max(K[0], J * slopeLo);
        return;
    }
    const float x = (J - Jlo) * inv;
    const int i = std::min(n - 2, int(x));
    const float t = x - float(i);
    P = p[i] + t * (p[i + 1] - p[i]);
    Kt = K[i] + t * (K[i + 1] - K[i]);
}

double EosTable::energy(float J) const {
    if (J <= Jlo) {
        const double d = double(Jlo) - J;
        return E[0] + p[0] * d + 0.5 * slopeLo * d * d;
    }
    const float x = (J - Jlo) * inv;
    const int i = std::min(n - 2, int(x));
    const double t = double(x) - i;
    return E[i] - double(dJ) * (p[i] * t + 0.5 * (double(p[i + 1]) - p[i]) * t * t);
}

void ParticleStore::resize(size_t n) {
    pos.resize(n); vel.resize(n); force.resize(n);
    mass.resize(n); vol.resize(n); radius.resize(n); temp.resize(n); melt.resize(n); epsP.resize(n);
    rate.resize(n); theta.resize(n); mw.resize(n); tRef.resize(n); heat.resize(n); charge.resize(n);
    potential.resize(n); currentDensity.resize(n);
    mat.resize(n); group.resize(n); part.resize(n); flags.resize(n); awake.resize(n); contact.resize(n);
    intact.resize(n); bulkBonds.resize(n); quiet.resize(n); coord0.resize(n); site.resize(n); damage.resize(n);
    bStart.resize(n); bCount.resize(n);
}

Simulation::Simulation() = default;
Simulation::~Simulation() = default;

// ---------------------------------------------------------------------------
// Precision ladder
// ---------------------------------------------------------------------------
double Simulation::levelSpacing(int level) { return level <= 0 ? 0.0 : kLevelBaseSpacing * std::ldexp(1.0, level); }

std::string Simulation::levelName(int level) {
    if (level == kSubAtomicLevel) return "Sub-atomic (ion cores + electrons)";
    if (level == kAtomicLevel) return "Atomic (1 particle = 1 atom)";
    char buf[160];
    std::snprintf(buf, sizeof buf, "Level %d: atomic x%.3g  (%s spacing, ~%.2g atoms each)", level,
                  std::ldexp(1.0, level), formatLength(levelSpacing(level)).c_str(), std::pow(8.0, level));
    return buf;
}

LevelEstimate Simulation::estimate(const Scene& scene, const MaterialDB& db, int level) {
    LevelEstimate e;
    const bool atomicLike = level <= 0;
    const double h = levelSpacing(level);
    const double cropVol = scene.cropSize.x * double(scene.cropSize.y) * scene.cropSize.z;
    auto add = [&](const Part& p, bool projectile) {
        if (p.role == PartRole::Void) return;
        if (p.role == PartRole::Section && p.lattice == LatticeKind::Auto) return;
        const int mi = db.find(p.material);
        if (mi < 0) return;
        const Material& m = db[mi];
        const LatticeDef lat = latticeFor(resolveLattice(p.lattice, m, atomicLike), &p, m);
        if (!lat.valid) return;
        const double s = atomicLike ? atomicSpacing(m, lat) : h;
        const double vp = lat.volumePerSite * s * s * s;
        double vol = shapeVolume(p);
        if (!projectile && scene.cropEnabled) vol = std::min(vol, cropVol);
        const double n = vol / vp;
        e.particles += n;
        if (level == kSubAtomicLevel) // all-electron for Z <= 10, valence-only pseudo-ions above
            e.particles += n * (m.atomicNumber <= 10 ? m.atomicNumber : std::max(0, m.valenceElectrons));
        e.memoryMB += n * (170.0 + (atomicLike ? 0.0 : lat.bondsWithinHorizon * 20.0)) / 1e6;
        if (atomicLike) e.spacing = std::max(e.spacing, s);
    };
    for (const Part& p : scene.parts) add(p, false);
    if (scene.hasProjectile)
        for (const Part& p : projectileParts(scene.projectile)) add(p, true);
    if (!atomicLike) {
        e.spacing = h;
        e.atomsPerParticle = std::pow(8.0, level);
    }
    return e;
}

int Simulation::autoLevel(const Scene& scene, const MaterialDB& db, double budget) {
    for (int L = kAtomicLevel; L <= kMaxLevel; ++L)
        if (estimate(scene, db, L).particles <= budget) return L;
    return kMaxLevel;
}

// ---------------------------------------------------------------------------
// Build
// ---------------------------------------------------------------------------
bool Simulation::build(const Scene& scene, const MaterialDB& db, const SimSettings& settings, std::string& error,
                       std::atomic<float>* progress) {
    const auto t0 = std::chrono::steady_clock::now();
    set_ = settings;
    if (set_.threads > 0) omp_set_num_threads(set_.threads);
    acc_.assign(size_t(maxThreads()) + 1, ThreadAcc{});
    time_ = 0; steps_ = 0; dtLast_ = 0; thermalMode_ = false; settling_ = false;
    firstContactTime_ = -1; contactFlag_ = false; detonated_ = false; hasExplosive_ = false;
    history_.clear(); lastHistoryTime_ = -1; stats_ = SimStats{};
    air_.reset(); atomPot_.reset();
    chemReleased_ = 0; airE0_ = 0; atomPE0_ = 0; atomPE0Set_ = false;
    charges_.clear(); chargeOf_.clear(); wwFluence_.clear(); wwPeak_.clear(); chargePlan_.clear(); chargeNext_.clear();
    chargeTrip_ = false;
    for (double& l : ledger_) l = 0;
    elastic_ = 0; maxW2_ = 0;
    heatDebt_ = 0; heatScale_ = 1.f;
    for (double& p : prof_) p = 0;
    electric_.reset(); sub_.reset();

    const LevelEstimate est = estimate(scene, db, set_.level);
    if (est.particles > 6e7) {
        char buf[256];
        std::snprintf(buf, sizeof buf,
                      "%s would need ~%.3g particles (%.3g GB). Choose a coarser precision level, shrink the scene or "
                      "enable the crop region.",
                      levelName(set_.level).c_str(), est.particles, est.memoryMB / 1024.0);
        error = buf;
        return false;
    }
    if (!buildParticles(scene, db, error, progress)) return false;
    if (s_.size() == 0) { error = "The scene produced no particles."; return false; }
    if (subAtomic()) {
        initDerived();
        sub_ = std::make_unique<SubAtomicSolver>();
        if (!sub_->build(*this, error)) return false;
    } else {
        if (!atomic()) buildBonds();
        initDerived();
        if (!atomic()) buildCharges();
        blocks_.clear();
        blockOf_.clear();
        isBoundary_.clear();
        rigidParticles_ = 0;
        // Rigid blocks only gather forces on their boundary members; air loads act on every exposed
        // particle, so the optimizer is off while air is simulated.
        if (!atomic() && set_.autoOptimize && !scene.air.enabled) buildBlocks();
        if (!atomic() && scene.electric.enabled && !scene.electrics.empty()) {
            electric_ = std::make_unique<ElectricSolver>();
            std::string eerr;
            if (!electric_->build(scene, *this, eerr)) {
                electric_.reset();
                error = "Electrical setup failed: " + eerr;
                return false;
            }
        }
        if (!atomic() && scene.air.enabled) {
            air_ = std::make_unique<AirSolver>();
            std::string aerr;
            if (!air_->build(scene, *this, aerr)) {
                air_.reset();
                error = "Air setup failed: " + aerr;
                return false;
            }
            airE0_ = air_->active() ? air_->stats().energy : 0.0;
        }
        if (atomic()) {
            // Many-body potentials (EAM for metals, Tersoff for covalent crystals) where
            // available; materials they don't cover keep the fitted Morse pair potential.
            atomPot_ = std::make_unique<AtomicPotential>();
            std::string perr;
            if (atomPot_->build(*this, perr)) {
                skin_ = std::max(skin_, 0.15f * atomPot_->cutoff());
                gridCell_ = std::max(gridCell_, atomPot_->cutoff() + skin_);
                gridDirty_ = true;
            } else {
                atomPot_.reset();
            }
        }
    }
    if (progress) progress->store(1.f);
    report_.particles = s_.size();
    report_.bonds = s_.bJ.size() / 2;
    report_.spacing = h_;
    report_.particleMass = s_.mass.empty() ? 0 : s_.mass[0];
    report_.atomsPerParticle = set_.level > 0 ? std::pow(8.0, set_.level) : 1.0;
    report_.buildSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    char buf[256];
    std::snprintf(buf, sizeof buf, "%zu particles, %zu bonds, spacing %s, built in %.2f s", report_.particles,
                  report_.bonds, formatLength(h_).c_str(), report_.buildSeconds);
    report_.summary = buf;
    computeStats();
    return true;
}

bool Simulation::buildParticles(const Scene& scene, const MaterialDB& db, std::string& error,
                                std::atomic<float>* progress) {
    const bool atomicLike = set_.level <= 0;
    h_ = (float)levelSpacing(set_.level);
    mats_.clear();
    partNames_.clear();
    s_ = ParticleStore{};
    std::unordered_map<std::string, int> matIndex;
    auto useMat = [&](const std::string& name) -> int {
        auto it = matIndex.find(name);
        if (it != matIndex.end()) return it->second;
        const int di = db.find(name);
        if (di < 0) return -1;
        mats_.push_back(db[di]);
        const int idx = (int)mats_.size() - 1;
        matIndex[name] = idx;
        return idx;
    };

    struct Gen {
        Part part;
        Mat3 R;
        Vec3 c;
        uint16_t group;
        int index;
        bool sleepy;
        int drive;
    };
    std::vector<Gen> gens;
    uint16_t nextGroup = 2;
    drives_.clear();
    std::unordered_map<int, int> driveOfGroup;
    for (size_t i = 0; i < scene.parts.size(); ++i) {
        const Part& p = scene.parts[i];
        partNames_.push_back(p.name);
        const Group* grp = p.groupId >= 0 ? scene.findGroup(p.groupId) : nullptr;
        // Bonding: members of a welded group bond only to each other; ungrouped welded
        // parts bond to any touching welded part; everything else is a separate body.
        uint16_t bond;
        if (grp && grp->welded) bond = uint16_t(30000 + std::min(grp->id, 30000));
        else if (!grp && p.welded) bond = 1;
        else bond = nextGroup++;
        int drive = -1;
        if (grp && grp->driven) {
            auto it = driveOfGroup.find(grp->id);
            if (it == driveOfGroup.end()) {
                Drive d;
                d.velocity = grp->driveVelocity;
                d.traction = grp->tractionCoefficient;
                drives_.push_back(d);
                it = driveOfGroup.emplace(grp->id, (int)drives_.size() - 1).first;
            }
            drive = it->second;
        }
        Gen g{p, partRotation(p), p.position, bond, (int)i, p.sleepUntilHit || (grp && grp->sleepUntilHit), drive};
        if (p.role != PartRole::Void && useMat(p.material) < 0) {
            error = "Unknown material '" + p.material + "' in part '" + p.name + "'";
            return false;
        }
        if (p.shape == ShapeKind::Mesh) {
            auto f = loadObjCached(p.meshPath);
            if (!f->error.empty()) { error = f->error; return false; }
            if (!findMeshObject(*f, p.meshObject)) {
                error = "Mesh object '" + p.meshObject + "' not found in " + p.meshPath;
                return false;
            }
        }
        gens.push_back(g);
    }

    auto insideWorld = [](const Gen& g, const Vec3& x) {
        if (g.part.shape == ShapeKind::Mesh) return false;
        const Vec3 local = g.R.transposed() * (x - g.c);
        return insideShape(g.part, local, 1e-6f * std::max(1e-9f, length(g.part.size)));
    };

    // Generates candidate lattice sites of a part. emit(local, world); curSite holds the
    // basis (sublattice) index of the site being emitted.
    int curSite = 0;
    auto genSites = [&](const Part& p, const Mat3& R, const Vec3& c, const LatticeDef& lat, float s, auto&& emit) {
        curSite = 0;
        if (p.shape == ShapeKind::Mesh) {
            auto f = loadObjCached(p.meshPath);
            const MeshObject* o = findMeshObject(*f, p.meshObject);
            if (!o) return;
            std::vector<Vec3> local;
            meshLatticeSites(o->mesh, p.size, lat, s, local);
            for (const Vec3& l : local) {
                if (p.clipped && (l.x < p.clipMin.x || l.y < p.clipMin.y || l.z < p.clipMin.z || l.x > p.clipMax.x ||
                                  l.y > p.clipMax.y || l.z > p.clipMax.z))
                    continue;
                emit(l, R * l + c);
            }
            return;
        }
        Vec3 lo, hi;
        shapeLocalBounds(p, lo, hi);
        if (lo.x > hi.x || lo.y > hi.y || lo.z > hi.z) return;
        // Sites on a plane shared by two sections are taken by whichever section is
        // built first; the occupancy test rejects the duplicate.
        const float eps = 1e-3f * s;
        forEachLatticeSiteRange(lat, s, lo, hi, [&](const Vec3& l, int bi) {
            if (!insideShape(p, l, eps)) return;
            curSite = bi;
            emit(l, R * l + c);
        });
    };

    // Incremental occupancy hash: particles of finished parts, so overlapping parts and
    // adjacent sections never place two particles on top of each other.
    float occCell = 0;
    std::unordered_map<uint64_t, std::vector<uint32_t>> occMap;
    size_t occInserted = 0;
    auto occKey = [&](const Vec3& x, int dx, int dy, int dz) {
        const int64_t ix = (int64_t)std::floor(x.x / occCell) + dx, iy = (int64_t)std::floor(x.y / occCell) + dy,
                      iz = (int64_t)std::floor(x.z / occCell) + dz;
        return (uint64_t(ix & 0x1FFFFF) << 42) | (uint64_t(iy & 0x1FFFFF) << 21) | uint64_t(iz & 0x1FFFFF);
    };
    auto rebuildOcc = [&](float cell) {
        if (cell > occCell * 1.0001f) { // cell grew (atomic levels mix spacings): re-insert everything
            occCell = cell;
            occMap.clear();
            occInserted = 0;
        }
        for (; occInserted < s_.pos.size(); ++occInserted)
            occMap[occKey(s_.pos[occInserted], 0, 0, 0)].push_back(uint32_t(occInserted));
    };
    auto occupied = [&](const Vec3& x, float minDist, size_t limit) {
        const float md2 = minDist * minDist;
        for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    auto it = occMap.find(occKey(x, dx, dy, dz));
                    if (it == occMap.end()) continue;
                    for (uint32_t j : it->second)
                        if (j < limit && length2(s_.pos[j] - x) < md2) return true;
                }
        return false;
    };

    bool curSleepy = false;
    int curDrive = -1;
    sleepy_.clear();
    driveOf_.clear();
    auto addParticle = [&](const Vec3& pos, int mat, uint16_t group, int part, uint8_t flags, float T0, const Vec3& vel,
                           float V, float radius, uint8_t bulk) {
        const Material& m = mats_[mat];
        s_.pos.push_back(pos);
        s_.vel.push_back(vel);
        s_.force.push_back({});
        s_.mass.push_back(m.density * V);
        s_.vol.push_back(V);
        s_.radius.push_back(radius);
        s_.temp.push_back(T0);
        s_.melt.push_back(T0 > m.meltTemp ? 1.f : 0.f);
        s_.epsP.push_back(0); s_.rate.push_back(0); s_.theta.push_back(0); s_.mw.push_back(0);
        s_.tRef.push_back(T0); s_.heat.push_back(0); s_.charge.push_back(0); s_.potential.push_back(0);
        s_.currentDensity.push_back(0);
        s_.mat.push_back(uint16_t(mat));
        s_.group.push_back(group);
        s_.part.push_back(uint16_t(std::min(part, 65535)));
        uint8_t f = flags;
        if (m.granular || T0 > m.meltTemp) f |= PF_NOBOND;
        if (m.gurneyEnergy > 0) f |= PF_EXPLOSIVE;
        s_.flags.push_back(f);
        s_.awake.push_back(1); s_.contact.push_back(0); s_.intact.push_back(0); s_.bulkBonds.push_back(bulk);
        s_.quiet.push_back(0); s_.coord0.push_back(0); s_.site.push_back(uint8_t(curSite)); s_.damage.push_back(0.f);
        s_.bStart.push_back(0); s_.bCount.push_back(0);
        sleepy_.push_back(curSleepy ? 1 : 0);
        driveOf_.push_back((int16_t)curDrive);
    };

    const Vec3 cropMin = scene.cropCenter - scene.cropSize * 0.5f, cropMax = scene.cropCenter + scene.cropSize * 0.5f;

    // ---- target parts, highest priority (last) first ----
    for (int gi = (int)gens.size() - 1; gi >= 0; --gi) {
        if (progress) progress->store(0.7f * float(gens.size() - gi) / float(std::max<size_t>(1, gens.size())));
        const Gen& g = gens[gi];
        const Part& p = g.part;
        const bool ownLatticeSection = p.role == PartRole::Section && p.lattice != LatticeKind::Auto;
        if (p.role == PartRole::Void || (p.role == PartRole::Section && !ownLatticeSection)) continue;
        const int mat = useMat(p.material);
        const Material& M = mats_[mat];
        const LatticeKind lk = resolveLattice(p.lattice, M, atomicLike);
        const LatticeDef lat = latticeFor(lk, &p, M);
        if (!lat.valid) { error = "Part '" + p.name + "': " + lat.error; return false; }
        const float s = atomicLike ? (float)atomicSpacing(M, lat) : h_;
        if (!(s > 0)) { error = "Part '" + p.name + "': invalid spacing"; return false; }
        const float vp = lat.volumePerSite * s * s * s;
        const double expected = shapeVolume(p) / vp;
        if (s_.size() + expected > 6e7) { error = "Too many particles; choose a coarser precision level."; return false; }
        rebuildOcc(std::max(occCell, s));
        const size_t limit = s_.size();
        const size_t first = s_.size();
        const Vec3 he = shapeHalfExtents(p);
        const uint8_t bulk = (uint8_t)std::min(255.f, std::round(lat.bondsWithinHorizon));
        size_t attempted = 0;
        curSleepy = g.sleepy;
        curDrive = g.drive;
        genSites(p, g.R, g.c, lat, s, [&](const Vec3& l, const Vec3& x) {
            ++attempted;
            int matHere = mat;
            float tempHere = p.initialTemp;
            uint16_t groupHere = g.group;
            if (ownLatticeSection) {
                // Clip to earlier solids; inherit their bonding group.
                bool inside = false;
                for (int q = gi - 1; q >= 0 && !inside; --q)
                    if (gens[q].part.role == PartRole::Solid && insideWorld(gens[q], x)) { inside = true; groupHere = gens[q].group; }
                if (!inside) return;
            }
            for (int q = (int)gens.size() - 1; q > gi; --q) {
                const Gen& G = gens[q];
                if (!insideWorld(G, x)) continue;
                if (G.part.role == PartRole::Section && G.part.lattice == LatticeKind::Auto) {
                    matHere = useMat(G.part.material);
                    tempHere = G.part.initialTemp;
                    break;
                }
                return; // a later solid / void / lattice section owns this point
            }
            if (scene.cropEnabled && (x.x < cropMin.x || x.y < cropMin.y || x.z < cropMin.z || x.x > cropMax.x ||
                                      x.y > cropMax.y || x.z > cropMax.z))
                return;
            if (occupied(x, 0.55f * s, limit)) return;
            uint8_t flags = 0;
            if (p.loose) flags |= PF_NOBOND;
            const float edge = 1.5f * s;
            switch (p.anchor) {
            case AnchorKind::Rigid: flags |= PF_FIXED; break;
            case AnchorKind::Edges:
                if (p.shape == ShapeKind::Box || p.shape == ShapeKind::Wedge || p.shape == ShapeKind::Mesh) {
                    if (std::fabs(l.x) > he.x - edge || std::fabs(l.y) > he.y - edge) flags |= PF_FIXED;
                } else if (std::sqrt(l.x * l.x + l.y * l.y) > he.x - edge) flags |= PF_FIXED;
                break;
            default: break;
            }
            if (scene.cropEnabled && scene.clampCropBoundary &&
                (x.x < cropMin.x + edge || x.y < cropMin.y + edge || x.z < cropMin.z + edge || x.x > cropMax.x - edge ||
                 x.y > cropMax.y - edge || x.z > cropMax.z - edge))
                flags |= PF_FIXED;
            addParticle(x, matHere, groupHere, g.index, flags, tempHere, p.initialVelocity, vp, 0.5f * s, bulk);
        });
        const size_t last = s_.size();
        // Mass correction: the lattice approximates the shape's volume; scale masses so the part weighs what the
        // real shape weighs (thin features at coarse precision would otherwise be too heavy or too light).
        if (attempted > 0 && p.role == PartRole::Solid && !atomicLike) {
            const double trueVol = shapeVolume(p);
            const double scale = std::clamp(trueVol / (double(attempted) * vp), 0.4, 2.5);
            for (size_t i = first; i < last; ++i) s_.mass[i] = float(s_.mass[i] * scale);
        }
        if (p.anchor == AnchorKind::Base && last > first) {
            float ymin = 1e30f;
            for (size_t i = first; i < last; ++i) ymin = std::min(ymin, s_.pos[i].y);
            for (size_t i = first; i < last; ++i)
                if (s_.pos[i].y < ymin + 1.5f * s) s_.flags[i] |= PF_FIXED;
        }
    }
    const size_t targetCount = s_.size();

    // ---- target bounds / shot line ----
    Vec3 tmin(1e30f, 1e30f, 1e30f), tmax(-1e30f, -1e30f, -1e30f);
    for (size_t i = 0; i < targetCount; ++i) { tmin = vmin(tmin, s_.pos[i]); tmax = vmax(tmax, s_.pos[i]); }
    if (targetCount == 0) { tmin = Vec3(0, 0, 0); tmax = Vec3(0, 0, 0); }
    shot_ = ShotInfo{};
    shot_.targetCenter = (tmin + tmax) * 0.5f;

    // ---- projectile ----
    projMass0_ = 0;
    curSleepy = false;
    curDrive = -1;
    if (scene.hasProjectile) {
        const ProjectileDef& d = scene.projectile;
        const std::vector<Part> pparts = projectileParts(d);
        const Mat3 frame = shotFrame(d);
        const Vec3 right = frame.column(0), up = frame.column(1), dir = frame.column(2);
        const float yaw = degToRad(d.yawDeg);
        const Mat3 Rb = frameFromForward(dir * std::cos(yaw) + right * std::sin(yaw));
        const size_t projStart = s_.size();
        const uint16_t projGroup = 0;
        std::vector<Vec3> localPos;
        float projSpacing = h_;
        for (const Part& p : pparts) partNames_.push_back("Projectile: " + p.name);
        for (int k = (int)pparts.size() - 1; k >= 0; --k) {
            const Part& p = pparts[k];
            const int partIdx = (int)scene.parts.size() + k;
            const int mat = useMat(p.material);
            if (mat < 0) { error = "Unknown projectile material '" + p.material + "'"; return false; }
            const Material& M = mats_[mat];
            const LatticeDef lat = latticeFor(resolveLattice(LatticeKind::Auto, M, atomicLike), &p, M);
            const float s = atomicLike ? (float)atomicSpacing(M, lat) : h_;
            projSpacing = atomicLike ? std::max(projSpacing, s) : h_;
            const float vp = lat.volumePerSite * s * s * s;
            const Mat3 R = partRotation(p);
            // Occupancy among projectile parts only, in the local frame.
            occCell = std::max(occCell, s);
            HashGrid local;
            local.build(localPos.data(), localPos.size(), std::max(occCell, 1e-12f));
            const size_t limit = localPos.size();
            const size_t first = s_.size();
            size_t attempted = 0;
            const uint8_t bulk = (uint8_t)std::min(255.f, std::round(lat.bondsWithinHorizon));
            genSites(p, R, p.position, lat, s, [&](const Vec3&, const Vec3& x) {
                ++attempted;
                bool hit = false;
                const float md2 = 0.55f * s * 0.55f * s;
                local.forEachNear(x, [&](uint32_t j) { if (j < limit && length2(localPos[j] - x) < md2) hit = true; });
                if (hit) return;
                localPos.push_back(x);
                uint8_t flags = PF_PROJECTILE;
                if (p.loose) flags |= PF_NOBOND;
                addParticle(x, mat, projGroup, partIdx, flags, p.initialTemp, Vec3(), vp, 0.5f * s, bulk);
            });
            if (attempted > 0 && !atomicLike) {
                const double scale = std::clamp(shapeVolume(p) / (double(attempted) * vp), 0.4, 2.5);
                for (size_t i = first; i < s_.size(); ++i) s_.mass[i] = float(s_.mass[i] * scale);
            }
        }
        const size_t projEnd = s_.size();
        if (projEnd == projStart) { error = "The projectile is smaller than one particle at this precision."; return false; }

        // Aim and line-of-fire analysis against the target.
        const Vec3 aim = shot_.targetCenter + right * d.aimOffset.x + up * d.aimOffset.y;
        const float lateral = 0.5f * d.diameter + 0.5f * projSpacing;
        float sHit = 1e30f, sExit = -1e30f;
        float axisIn = 1e30f, axisOut = -1e30f; // material along the shot axis itself (line of sight)
        const float axisLat = 0.75f * projSpacing;
        int firstMat = -1;
        for (size_t i = 0; i < targetCount; ++i) {
            const Vec3 r = s_.pos[i] - aim;
            const float sAlong = dot(r, dir);
            const float lat2 = length2(r) - sAlong * sAlong;
            if (lat2 > lateral * lateral) continue;
            const float rad = s_.radius[i];
            if (sAlong - rad < sHit) { sHit = sAlong - rad; firstMat = s_.mat[i]; }
            sExit = std::max(sExit, sAlong + rad);
            if (lat2 <= axisLat * axisLat) {
                axisIn = std::min(axisIn, sAlong - rad);
                axisOut = std::max(axisOut, sAlong + rad);
            }
        }
        const bool hit = firstMat >= 0;
        float noseS = -1e30f;
        for (size_t i = projStart; i < projEnd; ++i) noseS = std::max(noseS, dot(Rb * s_.pos[i], dir));
        const float gap = 0.25f * projSpacing + 0.5f * projSpacing;
        const float originS = (hit ? sHit : 0.f) - gap - noseS;
        const Vec3 origin = aim + dir * originS;
        float zmin = 1e30f, zmax = -1e30f;
        for (size_t i = projStart; i < projEnd; ++i) { zmin = std::min(zmin, s_.pos[i].z); zmax = std::max(zmax, s_.pos[i].z); }
        double inert = 0, energetic = 0;
        for (size_t i = projStart; i < projEnd; ++i) {
            const float zl = s_.pos[i].z;
            s_.pos[i] = origin + Rb * s_.pos[i];
            float v = d.velocity;
            if (d.kind == ProjectileKind::ShapedChargeJet && zmax > zmin)
                v = d.tailVelocity + (d.velocity - d.tailVelocity) * (zl - zmin) / (zmax - zmin);
            s_.vel[i] = dir * v;
            ((s_.flags[i] & PF_EXPLOSIVE) ? energetic : inert) += s_.mass[i];
        }
        if (d.referenceMass > 0 && inert > 0) {
            const double scale = std::max(0.05, (d.referenceMass - energetic) / inert);
            for (size_t i = projStart; i < projEnd; ++i)
                if (!(s_.flags[i] & PF_EXPLOSIVE)) s_.mass[i] = float(s_.mass[i] * scale);
        }
        for (size_t i = projStart; i < projEnd; ++i) projMass0_ += s_.mass[i];

        shot_.valid = true;
        shot_.hit = hit;
        shot_.dir = dir;
        shot_.aim = aim;
        shot_.sEntry = hit ? sHit : 0.f;
        shot_.sExit = hit ? sExit : 0.f;
        shot_.entry = aim + dir * shot_.sEntry;
        // Line-of-sight thickness along the shot axis (102 mm at 54 deg -> ~174 mm), not across
        // the whole projectile footprint, which overstates it on sloped plates.
        shot_.losThickness = axisOut > axisIn ? axisOut - axisIn : (hit ? sExit - sHit : 0.f);
        shot_.firstMaterial = firstMat;
        shot_.projectileMass = projMass0_;
        // Armour columns (see Simulation.h). Cells of ~2 target spacings bridge lattice gaps.
        cols_.clear();
        perforated_ = false;
        colU_ = right; colV_ = up;
        colCell_ = std::max(2.f * h_, 1e-12f);
        for (size_t i = 0; i < targetCount; ++i) {
            const Vec3 r = s_.pos[i] - aim;
            const float sA = dot(r, dir), rad = s_.radius[i];
            auto [it, fresh] = cols_.try_emplace(colKey(r), sA - rad, sA + rad);
            if (!fresh) { it->second.first = std::min(it->second.first, sA - rad); it->second.second = std::max(it->second.second, sA + rad); }
        }
        shot_.projectileLength = d.length;
        shot_.velocity = d.velocity;
        hasExplosive_ = std::any_of(s_.flags.begin() + projStart, s_.flags.begin() + projEnd,
                                    [](uint8_t f) { return (f & PF_EXPLOSIVE) != 0; });
        fuseDelay_ = d.fuseDelay;
        autoStop_ = 2.5f * (d.length + shot_.losThickness + 10.f * projSpacing) / std::max(1.f, d.velocity);
    } else {
        autoStop_ = 0.f;
    }

    // ---- bounds, ground, arena ----
    bmin_ = Vec3(1e30f, 1e30f, 1e30f);
    bmax_ = -bmin_;
    for (const Vec3& p : s_.pos) { bmin_ = vmin(bmin_, p); bmax_ = vmax(bmax_, p); }
    sceneCenter_ = (bmin_ + bmax_) * 0.5f;
    const float extent = std::max(length(bmax_ - bmin_), 20.f * std::max(h_, 1e-12f));
    arenaRadius_ = 25.f * extent;
    float maxR = 0;
    for (float r : s_.radius) maxR = std::max(maxR, r);
    if (atomicLike) h_ = 2.f * maxR;
    if (scene.autoGround) {
        float ymin = 1e30f;
        for (size_t i = 0; i < targetCount; ++i) ymin = std::min(ymin, s_.pos[i].y - s_.radius[i]);
        groundY_ = targetCount ? ymin : bmin_.y - 0.5f * h_;
    } else {
        groundY_ = scene.groundY;
    }
    groundOn_ = set_.groundPlane && !atomicLike;

    // ---- sleep state ----
    // Rigid-until-hit objects (and, in legacy projectile mode, every target) start
    // asleep: they are not computed until something touches or shakes them.
    const bool projMode = set_.mode == TestMode::Projectile && !atomicLike;
    anySleep_ = false;
    for (size_t i = 0; i < s_.size(); ++i) {
        if (projMode && !(s_.flags[i] & PF_PROJECTILE)) sleepy_[i] = 1;
        if (atomicLike) sleepy_[i] = 0;
        s_.awake[i] = sleepy_[i] ? 0 : 1;
        anySleep_ = anySleep_ || sleepy_[i];
    }
    for (Drive& d : drives_) { d.members.clear(); d.mass = 0; }
    for (size_t i = 0; i < s_.size(); ++i)
        if (driveOf_[i] >= 0) { drives_[driveOf_[i]].members.push_back(uint32_t(i)); drives_[driveOf_[i]].mass += s_.mass[i]; }

    // ---- atomic: thermal velocities (equipartition: start at 2T so it settles at T) ----
    if (atomicLike) {
        std::mt19937 rng(12345);
        std::normal_distribution<float> nd(0.f, 1.f);
        std::unordered_map<int, std::pair<Vec3, double>> drift; // part -> momentum, mass
        for (size_t i = 0; i < s_.size(); ++i) {
            if (s_.flags[i] & PF_FIXED) continue;
            const float sigma = std::sqrt(float(kBoltzmann) * 2.f * s_.temp[i] / s_.mass[i]);
            const Vec3 vt(nd(rng) * sigma, nd(rng) * sigma, nd(rng) * sigma);
            s_.vel[i] += vt;
            auto& dr = drift[s_.part[i]];
            dr.first += vt * s_.mass[i];
            dr.second += s_.mass[i];
        }
        for (size_t i = 0; i < s_.size(); ++i) {
            if (s_.flags[i] & PF_FIXED) continue;
            const auto& dr = drift[s_.part[i]];
            if (dr.second > 0) s_.vel[i] -= dr.first / float(dr.second);
        }
    }
    return true;
}

void Simulation::buildBonds() {
    const int n = (int)s_.size();
    const float delta = kHorizonFactor * h_ * 1.0001f;
    const float delta2 = delta * delta;
    HashGrid g;
    g.build(s_.pos.data(), s_.size(), delta);

    auto gather = [&](int i, std::vector<std::pair<float, uint32_t>>& out) {
        out.clear();
        if (s_.flags[i] & PF_NOBOND) return;
        const Vec3 pi = s_.pos[i];
        g.forEachNear(pi, [&](uint32_t j) {
            if (j == uint32_t(i) || s_.group[j] != s_.group[i] || (s_.flags[j] & PF_NOBOND)) return;
            const float d2 = length2(s_.pos[j] - pi);
            if (d2 <= delta2) out.push_back({d2, j});
        });
        if (out.size() > kMaxBonds) {
            std::sort(out.begin(), out.end());
            out.resize(kMaxBonds);
        }
        std::sort(out.begin(), out.end(), [](const auto& a, const auto& b) { return a.second < b.second; });
    };

    parallelChunks(n, 2048, [&](int b, int e, int) {
        std::vector<std::pair<float, uint32_t>> tmp;
        for (int i = b; i < e; ++i) { gather(i, tmp); s_.bCount[i] = (uint8_t)tmp.size(); }
    });
    uint32_t total = 0;
    for (int i = 0; i < n; ++i) { s_.bStart[i] = total; total += s_.bCount[i]; }
    s_.bJ.assign(total, 0); s_.bTwin.assign(total, 0); s_.bXi.assign(total, 0);
    s_.bEdp.assign(total, 0); s_.bT.assign(total, 0);
    parallelChunks(n, 2048, [&](int b, int e, int) {
        std::vector<std::pair<float, uint32_t>> tmp;
        for (int i = b; i < e; ++i) {
            gather(i, tmp);
            uint32_t k = s_.bStart[i];
            for (const auto& pr : tmp) { s_.bJ[k] = pr.second; s_.bXi[k] = std::sqrt(pr.first); ++k; }
        }
    });
    // Twins: binary search i in j's sorted list.
    parallelChunks(n, 2048, [&](int b, int e, int) {
        for (int i = b; i < e; ++i)
            for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                const uint32_t j = s_.bJ[k];
                const uint32_t* beg = s_.bJ.data() + s_.bStart[j];
                const uint32_t* end = beg + s_.bCount[j];
                const uint32_t* it = std::lower_bound(beg, end, uint32_t(i));
                if (it != end && *it == uint32_t(i)) s_.bTwin[k] = uint32_t(it - s_.bJ.data());
                else { s_.bTwin[k] = k; s_.bJ[k] |= kBondBroken; }
            }
    });
    // Weighted volume, intact count, contact flags.
    parallelChunks(n, 2048, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            double m = 0;
            int intact = 0;
            for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                if (s_.bJ[k] & kBondBroken) continue;
                m += double(s_.bXi[k]) * s_.bXi[k] * s_.vol[s_.bJ[k]];
                ++intact;
            }
            s_.mw[i] = (float)m;
            s_.intact[i] = (uint8_t)intact;
            const bool surface = intact < s_.bulkBonds[i];
            s_.contact[i] = ((s_.flags[i] & (PF_NOBOND | PF_PROJECTILE)) || surface) ? 1 : 0;
        }
    });
}

void Simulation::configureAdvancedMaterials() {
    eosTables_.clear();
    const bool on = set_.advancedMaterials && !atomic() && !subAtomic();

    for (size_t k = 0; k < mats_.size(); ++k) {
        MatConst& c = mc_[k];
        const Material& m = mats_[k];
        c.adv = on;
        if (!on) continue;
        c.dmg = std::clamp(int(std::lround(m.damageModel)), 0, 3);
        if (c.dmg == 1) {
            c.jc[0] = m.jcD1; c.jc[1] = m.jcD2; c.jc[2] = m.jcD3; c.jc[3] = m.jcD4; c.jc[4] = m.jcD5;
            c.erosion = 1.5f; // geometric erosion of metals (typical hydrocode practice: 1.5 - 2)
        } else if (c.dmg >= 2) {
            if (c.dmg == 2) { c.sSig = 1.5f * (m.ssHEL - m.ssPHEL); c.sP = m.ssPHEL; }
            else { c.sSig = m.ssHEL; c.sP = m.ssHEL; }
            if (!(c.sSig > 0.f && c.sP > 0.f)) c.dmg = 0; // incomplete parameter set: legacy failure model
            else {
                c.sA = m.ssA; c.sN = m.ssN; c.sB = m.ssB; c.sM = m.ssM; c.sC = m.ssC;
                c.sRate = std::max(1e-12f, m.ssRateRef); c.sFmax = m.ssFracMax;
                c.sT = m.ssTensile / c.sP;
                c.cD1 = m.crushD1; c.cD2 = m.crushD2; c.cEf = m.crushEfMin;
                c.erosion = 1.0f;
                // comminuted material keeps flowing under pressure; only the strength cap of the
                // legacy model is dropped (JH-2 / RHT surfaces bound the strength themselves)
                c.maxStrength = 1e30f;
                if (c.dmg == 2) {
                    eosTables_.push_back(polynomialTable(m.bulkModulus, m.eosK2, m.eosK3));
                    c.tab = eosTables_.back().get();
                }
            }
        }
        if (m.erosionStrain > 0.f) c.erosion = m.erosionStrain;
        if (m.mgC0 > 0.f && m.mgS1 > 0.f && c.dmg != 2) {
            eosTables_.push_back(mieGruneisenTable(m.density, m.mgC0, m.mgS1, m.mgGamma0));
            c.tab = eosTables_.back().get();
            // Grueneisen thermal pressure p_th = Gamma0 rho0 cp dT enters through the thermal
            // dilatation: confined, K 3 alpha dT = Gamma0 rho0 cp dT with K = rho0 C0^2.
            if (m.mgGamma0 > 0.f) c.alpha = m.mgGamma0 * m.specificHeat / (3.f * m.mgC0 * m.mgC0);
        }
    }
}

void Simulation::initDerived() {
    const int n = (int)s_.size();
    mc_.clear();
    for (const Material& m : mats_) mc_.push_back(makeMatConst(m));
    configureAdvancedMaterials();
    if (s_.damage.size() != size_t(n)) s_.damage.assign(n, 0.f);
    dampC_.assign(n, 0.f);
    wake_.assign(n, 0);
    halo_.assign(n, 0);
    tau_.assign(n, 0.f);
    thermPrev_.assign(n, 0.f);
    snapTh_.assign(n, 0.f);
    snapEp_.assign(s_.epsP.begin(), s_.epsP.end());
    snapD_.assign(s_.damage.begin(), s_.damage.end());
    for (int i = 0; i < n; ++i) {
        const MatConst& c = mc_[s_.mat[i]];
        tau_[i] = c.granular ? 1e30f : (s_.melt[i] >= 1.f ? 0.f : 0.57735f * c.A);
    }
    float maxC2 = 0, maxV2 = 0;
    double ke = 0, massTotal = 0;
    for (int i = 0; i < n; ++i) {
        const MatConst& c = mc_[s_.mat[i]];
        const float rhoEff = s_.mass[i] / std::max(1e-40f, s_.vol[i]);
        maxC2 = std::max(maxC2, (c.K + 4.f / 3.f * c.G) / rhoEff);
        const float kb = s_.mw[i] > 0 ? std::max(30.f * c.G, 3.f * c.K) * s_.vol[i] * s_.vol[i] / s_.mw[i]
                                      : 3.f * c.K * std::max(h_, 2.f * s_.radius[i]);
        dampC_[i] = 2.f * std::sqrt(kb * s_.mass[i] * 0.5f);
        maxV2 = std::max(maxV2, length2(s_.vel[i]));
        ke += 0.5 * s_.mass[i] * length2(s_.vel[i]);
        massTotal += s_.mass[i];
    }
    maxC2_ = maxC2;
    maxV2_ = maxV2;
    initialKE_ = ke;
    settleEnergyRef_ = massTotal * kGravity * std::max(1e-9f, length(bmax_ - bmin_));

    if (atomic()) {
        pots_.clear();
        float rcMax = 0;
        for (const Material& m : mats_) {
            const LatticeDef lat = latticeFor(resolveLattice(LatticeKind::Auto, m, true), nullptr, m);
            MorseParams p = fitMorse(m, lat);
            if (!p.ok) { p.D = 1e-19; p.a = 1.5e10; p.r0 = 3e-10; p.rc = 5.5e-10; p.rnn = 2.8e-10; p.dtStable = 1e-15; p.ok = true; }
            // Tersoff crystals (diamond, Si, SiC) are much softer than their fitted Morse stand-in
            // suggests: use the many-body step (0.077 -> 0.26 fs for diamond). EAM metals keep the
            // Morse estimate, which is the safe side for Morse cross pairs at interfaces.
            pot::SpeciesDef sp[2];
            if (manyBodySpecies(m, sp) && (sp[0].model == pot::Model::Tersoff || sp[1].model == pot::Model::Tersoff))
                if (const double dtMb = manyBodyStableDt(m, lat); dtMb > 0) p.dtStable = dtMb;
            pots_.push_back(p);
            rcMax = std::max(rcMax, (float)p.rc);
        }
        const size_t nm = mats_.size();
        pairs_.assign(nm * nm, PairPot{});
        for (size_t a = 0; a < nm; ++a)
            for (size_t b = 0; b < nm; ++b) {
                const MorseParams& A = pots_[a];
                const MorseParams& B = pots_[b];
                const double D = std::sqrt(A.D * B.D), al = 0.5 * (A.a + B.a), r0 = 0.5 * (A.r0 + B.r0);
                const double rc = std::max(A.rc, B.rc);
                const double e = std::exp(-al * (rc - r0));
                PairPot& pp = pairs_[a * nm + b];
                pp.D = (float)D; pp.a = (float)al; pp.r0 = (float)r0; pp.rc2 = float(rc * rc);
                pp.dphiC = float(2.0 * al * D * (e - e * e));
                pp.rc = (float)rc;
                pp.phiC = float(D * ((1.0 - e) * (1.0 - e) - 1.0));
            }
        skin_ = 0.15f * rcMax;
        gridCell_ = rcMax + skin_;
        // Initial coordination for the damage display.
        grid_.build(s_.pos.data(), s_.size(), gridCell_, s_.flags.data(), PF_DEAD);
        parallelChunks(n, 1024, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) {
                const float rn = (float)pots_[s_.mat[i]].rnn * 1.2f;
                int c = 0;
                grid_.forEachNear(s_.pos[i], [&](uint32_t j) { if (j != uint32_t(i) && length2(s_.pos[j] - s_.pos[i]) < rn * rn) ++c; });
                s_.coord0[i] = (uint8_t)std::min(c, 255);
                s_.intact[i] = s_.coord0[i];
            }
        });
    } else {
        skin_ = kSkinFraction * h_;
        gridCell_ = h_ + skin_;
    }
    gridDirty_ = true;
    settling_ = set_.mode == TestMode::Structure && set_.settleFirst && set_.gravity && !atomic() && !subAtomic();
    if (settling_)
        for (int i = 0; i < n; ++i)
            if (s_.flags[i] & PF_PROJECTILE) s_.awake[i] = 0;
}

// ---------------------------------------------------------------------------
// Time stepping
// ---------------------------------------------------------------------------
float Simulation::chooseDt() {
    if (atomic()) {
        double dt = 1e-12;
        double rmin = 1e30;
        for (const MorseParams& p : pots_) { dt = std::min(dt, p.dtStable); rmin = std::min(rmin, p.rnn); }
        const double v = std::sqrt(std::max(0.f, maxV2_));
        if (v > 0) dt = std::min(dt, 0.05 * rmin / v);
        return (float)dt;
    }
    const float c = std::sqrt(std::max(1.f, maxC2_));
    float dt = set_.courant * h_ / c;
    const float v = std::sqrt(std::max(0.f, maxV2_));
    if (v > 0) dt = std::min(dt, set_.maxStepTravel * h_ / v);
    // Contacts stiffen with overlap; keep omega*dt well inside the explicit limit of 2.
    if (maxW2_ > 0) dt = std::min(dt, set_.contactCourant / std::sqrt(maxW2_));
    if (air_ && air_->active()) dt = std::min(dt, air_->maxStableDt());
    return dt;
}

// Thermal dilatation, capped at the melting point (molten particles carry no bonds).
static inline float thermalDilatation(const Simulation::MatConst& c, float T, float Tref) {
    return 3.f * c.alpha * (std::min(T, c.Tm) - Tref);
}

float Simulation::thetaMech(uint32_t i) const {
    return s_.theta[i] - thermalDilatation(mc_[s_.mat[i]], s_.temp[i], s_.tRef[i]);
}

bool Simulation::hasIntactBond(uint32_t i, uint32_t j) const {
    for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k)
        if (s_.bJ[k] == j) return true; // broken bonds carry the high bit and never match
    return false;
}

// Symmetric failure test: identical inputs from both ends of the bond. The state it reads (mechanical
// dilatation, plastic strain, damage) is the snapshot taken in pass A: pass B overwrites theta / epsP /
// damage of a particle while its neighbours are testing their bonds to it, and a decision taken from
// different inputs at the two ends cut a bond on one side only (the other side's energy change was then
// never booked: welded multi-part stacks gained energy under impact).
bool Simulation::shouldBreak(uint32_t i, uint32_t j, float s) const {
    if (s_.melt[i] >= 1.f || s_.melt[j] >= 1.f) return true;
    const MatConst& a = mc_[s_.mat[i]];
    const MatConst& b = mc_[s_.mat[j]];
    const float ep = 0.5f * (snapEp_[i] + snapEp_[j]);
    const float fail = std::min(a.failStrain, b.failStrain);
    if (a.adv) {
        // Advanced models: damage decides fracture, plus geometric erosion of grossly distorted bonds.
        // Damage and erosion only separate bonds that are not significantly compressed: a bond
        // cut deep inside contact range would hand a large overlap to the (much stiffer, nonlinear)
        // contact spring and fire the pair apart. Compressed material has to shear first.
        const bool opening = s > -0.02f;
        if (opening && ep > std::min(a.erosion, b.erosion)) return true;
        const float D = 0.5f * (snapD_[i] + snapD_[j]);
        if (a.brittle || b.brittle) {
            float crit = std::min(a.sCrit, b.sCrit);
            if (a.dmg >= 2 || b.dmg >= 2) {
                // JH-2 / RHT: tensile strength falls with damage, but only where the material is
                // actually in tension; under confinement comminuted material is held by pressure
                // (granular flow on the fractured strength surface) and only fails like intact.
                const float th = 0.5f * (snapTh_[i] + snapTh_[j]);
                if (s > (th > 0.f ? crit * std::max(0.f, 1.f - D) : crit)) return true;
            } else {
                if (s > crit) return true;
                if (ep > fail) return true;
            }
        } else if (a.dmg == 1 || b.dmg == 1) {
            if (opening && D >= 1.f) return true;             // Johnson-Cook fracture
            if (s > 1.f) return true;                         // gross separation
        } else {
            if (s > 0.f && ep > fail) return true;
            if (s > fail + 0.5f) return true;
        }
        if (s > 0.f) {
            const float th = 0.5f * (snapTh_[i] + snapTh_[j]);
            if (th > std::min(a.spallTheta, b.spallTheta)) return true;
        }
        return false;
    }
    if (a.brittle || b.brittle) {
        if (s > std::min(a.sCrit, b.sCrit)) return true;
        if (ep > fail) return true; // crushing / shear failure
    } else {
        if (s > 0.f && ep > fail) return true;
        if (s > fail + 0.5f) return true;
    }
    if (s > 0.f) {
        const float th = 0.5f * (snapTh_[i] + snapTh_[j]);
        if (th > std::min(a.spallTheta, b.spallTheta)) return true;
    }
    return false;
}

// Enthalpy bookkeeping with melting and vaporisation plateaus.
// Phase variable f: 0..1 = fraction melted, 1..2 = 1 + fraction vaporised.
double Simulation::applyHeat(size_t i, float q) {
    const MatConst& c = mc_[s_.mat[i]];
    const double m = s_.mass[i];
    const double mc = m * c.cp, mL = m * c.Lf, mV = m * c.Lv, Tm = c.Tm, Tb = c.Tb;
    double T = s_.temp[i], f = s_.melt[i];
    double H;
    if (T < Tm) H = mc * T;
    else if (f < 1.0) H = mc * Tm + f * mL;
    else if (T < Tb) H = mc * T + mL;
    else if (f < 2.0) H = mc * Tb + mL + (f - 1.0) * mV;
    else H = mc * T + mL + mV;
    // Nothing here can cool material below the lower of its current and starting
    // temperature (energy-accounting debits from bond failure must not create cold spots).
    const double floorT = std::min(T, double(s_.tRef[i]));
    const double floorH = floorT < Tm ? mc * floorT : (f < 1.0 ? mc * Tm + f * mL : mc * floorT + mL);
    const double wanted = H + q;
    H = std::max(std::min(floorH, H), wanted);
    const double unbooked = H - wanted; // > 0 when the floor stopped a debit
    const double h1 = mc * Tm, h2 = h1 + mL, h3 = mc * Tb + mL, h4 = h3 + mV;
    if (H < h1) { T = H / mc; f = 0; }
    else if (H < h2) { T = Tm; f = (H - h1) / mL; }
    else if (H < h3) { T = (H - mL) / mc; f = 1; }
    else if (H < h4) { T = Tb; f = 1.0 + (H - h3) / mV; }
    else { T = (H - mL - mV) / mc; f = 2; }
    s_.temp[i] = (float)T;
    s_.melt[i] = (float)f;
    return unbooked;
}

void Simulation::step() {
    if (s_.size() == 0) return;
    const auto t0 = std::chrono::steady_clock::now();
    if (thermalMode_) stepThermal();
    else if (subAtomic()) {
        if (sub_) { dtLast_ = (float)sub_->step(*this); time_ += dtLast_; ++steps_; }
    } else if (atomic()) stepAtomic();
    else stepContinuum();
    stats_.stepMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

void Simulation::stepContinuum() {
    auto tick = std::chrono::steady_clock::now();
    auto lap = [&](int k) {
        const auto now = std::chrono::steady_clock::now();
        prof_[k] += std::chrono::duration<double, std::milli>(now - tick).count();
        tick = now;
    };
    const int n = (int)s_.size();
    // Pass B (strain rates) uses the previous step; the step itself is chosen after
    // pass B so it reflects the current shock-stiffened wave speed.
    const float dtPrev = dtLast_ > 0.f ? dtLast_ : chooseDt();
    const float h = h_, h2 = h * h;
    const bool projMode = set_.mode == TestMode::Projectile;
    const bool gravityOn = set_.gravity;
    const float wake2 = set_.wakeSpeed * set_.wakeSpeed;
    const float sleep2 = 0.0025f * wake2;
    const float Ta = set_.ambientTemp;
    for (ThreadAcc& a : acc_) a = ThreadAcc{};

    if (gridDirty_) {
        grid_.build(s_.pos.data(), s_.size(), gridCell_, s_.flags.data(), PF_DEAD);
        gridPos_ = s_.pos;
        gridDirty_ = false;
    }

    lap(6);
    // ---- active sets ----
    if (touch_.size() != size_t(n)) touch_.assign(n, 0);
    parallelChunks(n, 65536, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            if (wake_[i]) { s_.awake[i] = 1; wake_[i] = 0; }
            halo_[i] = 0;
            touch_[i] = 0;
        }
    });
    // Rigid blocks (auto-optimizer): interior members are skipped entirely; boundary
    // members compute their external bonds/contacts and the block integrates as one body.
    const bool useBlocks = !blocks_.empty();
    auto rigidBlockOf = [&](uint32_t i) -> int32_t {
        if (!useBlocks) return -1;
        const int32_t b = blockOf_[i];
        return (b >= 0 && blocks_[b].rigid) ? b : -1;
    };
    compactIndices(n, [&](int i) {
        if (!s_.awake[i] || (s_.flags[i] & PF_DEAD)) return false;
        return rigidBlockOf(uint32_t(i)) < 0 || isBoundary_[i] != 0;
    }, awakeList_);
    const int nAwake = (int)awakeList_.size();
    parallelChunks(nAwake, 8192, [&](int b, int e, int) {
        for (int ii = b; ii < e; ++ii) {
            const uint32_t i = awakeList_[ii];
            storeRelaxed(halo_[i], 1);
            const int32_t rb = rigidBlockOf(i);
            for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                const uint32_t j = s_.bJ[k];
                if (j & kBondBroken) continue;
                if (rb >= 0 && blockOf_[j] == rb) continue;
                storeRelaxed(halo_[j], 1);
            }
        }
    });
    compactIndices(n, [&](int i) { return halo_[i] != 0; }, haloList_);
    const int nHalo = (int)haloList_.size();

    lap(0);
    // ---- pass A: dilatation ----
    parallelChunks(nHalo, 1024, [&](int b, int e, int) {
        for (int ii = b; ii < e; ++ii) {
            const uint32_t i = haloList_[ii];
            snapEp_[i] = s_.epsP[i];
            snapD_[i] = s_.damage[i];
            if (s_.flags[i] & PF_DEAD) { s_.theta[i] = 0; snapTh_[i] = 0; continue; }
            const Vec3 pi = s_.pos[i];
            float sum = 0.f;
            for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                const uint32_t j = loadBond(s_.bJ[k]);
                if (j & kBondBroken) continue;
                const float xi = s_.bXi[k];
                sum += xi * (length(s_.pos[j] - pi) - xi) * s_.vol[j];
            }
            s_.theta[i] = s_.mw[i] > 0.f ? 3.f * sum / s_.mw[i] : 0.f;
            snapTh_[i] = thetaMech(i);
        }
    });

    lap(1);
    // ---- pass B: force states, failure, plasticity ----
    const float tq = set_.taylorQuinney;
    parallelChunks(nHalo, 512, [&](int b, int e, int t) {
        ThreadAcc& acc = acc_[t];
        for (int ii = b; ii < e; ++ii) {
            const uint32_t i = haloList_[ii];
            if (s_.flags[i] & PF_DEAD) continue;
            const MatConst& M = mc_[s_.mat[i]];
            const float thM = thetaMech(i);
            float p, Kt, pc;
            eos(M, thM, p, Kt, &pc);
            if (!chargeOf_.empty() && chargeOf_[i] >= 0 && (s_.flags[i] & PF_EXPLOSIVE) && !charges_[chargeOf_[i]].initiated) {
                // Reactive charge: record this step's pressure for the Walker-Wasley integral (updateCharges).
                if (pc > wwPeak_[i]) wwPeak_[i] = pc;
                wwP_[i] = std::max(0.f, pc);
                wwStamp_[i] = uint32_t(steps_);
                chargeTrip_.store(true, std::memory_order_relaxed);
            }
            {
                // Heating a confined particle raises its stored elastic energy by p dV_thermal;
                // that energy comes out of its internal (thermal) energy.
                const float th = thermalDilatation(M, s_.temp[i], s_.tRef[i]);
                if (s_.bCount[i]) {
                    const float dq = -p * s_.vol[i] * (th - thermPrev_[i]);
                    s_.heat[i] += dq;
                    acc.eThermal += dq;
                }
                thermPrev_[i] = th;
            }
            const float rhoEff = s_.mass[i] / s_.vol[i];
            acc.maxC2 = std::max(acc.maxC2, (Kt + 4.f / 3.f * M.G) / rhoEff);
            const float Y = yieldStress(M, s_.epsP[i], s_.rate[i], s_.temp[i], pc, s_.melt[i], s_.damage[i]);
            tau_[i] = M.granular ? 1e30f : 0.57735f * Y;
            const uint32_t k0 = s_.bStart[i], k1 = k0 + s_.bCount[i];
            if (k0 == k1) continue;
            // The force state scales like 1/h^4 and its square like 1/h^8, so the
            // return mapping runs in double; bT stores the resulting bond force in
            // newtons (force state x Vi x Vj), which stays in float range at any level.
            const double mi = s_.mw[i];
            if (mi <= 0.0) continue;
            const double alphaD = 15.0 * M.G / mi;
            const double psi0 = 2.5 * double(Y) * Y / mi;
            const Vec3 pi = s_.pos[i];
            double th3 = s_.theta[i] / 3.0;
            thread_local std::vector<double> td, extv;
            td.assign(k1 - k0, 0.0);
            extv.assign(k1 - k0, 0.0);
            double norm2 = 0.0, devBefore = 0.0;
            int intact = 0;
            bool broke = false;
            for (uint32_t k = k0; k < k1; ++k) {
                const uint32_t jb = loadBond(s_.bJ[k]);
                if (jb & kBondBroken) continue;
                const uint32_t j = jb;
                const float xi = s_.bXi[k];
                const float ext = length(s_.pos[j] - pi) - xi;
                const double ed = double(ext) - th3 * xi - s_.bEdp[k];
                devBefore += 0.5 * alphaD * ed * ed * s_.vol[j];
                if ((s_.flags[j] & PF_DEAD) || shouldBreak(i, j, ext / xi)) {
                    storeBond(s_.bJ[k], jb | kBondBroken);
                    broke = true;
                    // A pair that is already inside contact range starts with energy in its
                    // contact spring the moment the bond is gone; that energy also comes from heat.
                    const float d = xi + ext, rc = std::min(h_, xi); // contact distance of this pair (see pass C)
                    if (d < rc && !(s_.flags[j] & PF_DEAD)) {
                        const double ov = rc - d;
                        const double kc = 3.0 * set_.contactStiffness * harmonic(M.K, mc_[s_.mat[j]].K) * h_;
                        const double uc = 0.5 * kc * (0.5 * ov * ov + 2.0 * ov * ov * ov / (3.0 * h_)); // this side's half
                        s_.heat[i] -= float(uc);
                        acc.eRelease -= uc;
                    }
                    continue;
                }
                ++intact;
                extv[k - k0] = ext;
                const double t = alphaD * ed;
                td[k - k0] = t;
                norm2 += t * t * s_.vol[j];
            }
            s_.intact[i] = (uint8_t)intact;
            float thMFinal = thM;
            if (broke) {
                s_.contact[i] = 1;
                // Removing bonds changes this particle's dilatation, and with it the stored
                // elastic energy (compression-shear failure removes the stretched bonds, which
                // would otherwise raise the volumetric energy out of nothing). Re-evaluate the
                // state with the surviving bonds now and book the exact energy jump to heat.
                double sum = 0.0;
                for (uint32_t k = k0; k < k1; ++k)
                    if (!(s_.bJ[k] & kBondBroken)) sum += double(s_.bXi[k]) * extv[k - k0] * s_.vol[s_.bJ[k]];
                const float thetaNew = float(3.0 * sum / mi);
                const float thMNew = thetaNew - (s_.theta[i] - thM);
                s_.theta[i] = thetaNew;
                th3 = thetaNew / 3.0;
                eos(M, thMNew, p, Kt, &pc);
                norm2 = 0.0;
                double devAfter = 0.0;
                for (uint32_t k = k0; k < k1; ++k) {
                    if (s_.bJ[k] & kBondBroken) continue;
                    const double ed = extv[k - k0] - th3 * s_.bXi[k] - s_.bEdp[k];
                    const double Vj = s_.vol[s_.bJ[k]];
                    devAfter += 0.5 * alphaD * ed * ed * Vj;
                    td[k - k0] = alphaD * ed;
                    norm2 += td[k - k0] * td[k - k0] * Vj;
                }
                // Energy per particle: Vi * (W_vol(theta) + W_dev), W_dev = 1/2 alpha sum ed^2 Vj.
                const double Vi0 = s_.vol[i];
                const double dW = Vi0 * ((eosEnergy(M, thMNew) - eosEnergy(M, thM)) + (devAfter - devBefore));
                s_.heat[i] -= float(dW);
                acc.eRelease -= dW;
                thMFinal = thMNew;
            }
            // Nonlocal J2 radial return (Mitchell 2011): ||t_d||^2 / 2 <= psi0.
            double wp = 0.0;
            if (alphaD > 0.0 && 0.5 * norm2 > psi0) {
                if (psi0 <= 1e-300) { // no strength left: deviatoric state fully relaxes
                    for (uint32_t k = k0; k < k1; ++k) {
                        if (s_.bJ[k] & kBondBroken) continue;
                        s_.bEdp[k] += float(td[k - k0] / alphaD);
                        td[k - k0] = 0.0;
                    }
                } else {
                    const double scale = std::sqrt(2.0 * psi0 / norm2);
                    const double dl = (1.0 / scale - 1.0) / alphaD;
                    for (uint32_t k = k0; k < k1; ++k) {
                        if (s_.bJ[k] & kBondBroken) continue;
                        const double t = td[k - k0] * scale;
                        const double dedp = dl * t;
                        s_.bEdp[k] += float(dedp);
                        wp += t * dedp * s_.vol[s_.bJ[k]];
                        td[k - k0] = t;
                    }
                }
            }
            // With broken bonds the deviatoric state is no longer orthogonal to the
            // dilatation (sum td*xi*V != 0); subtracting that projection makes the
            // force the exact gradient of the stored energy (energy-conserving).
            double proj = 0.0;
            for (uint32_t k = k0; k < k1; ++k)
                if (!(s_.bJ[k] & kBondBroken)) proj += td[k - k0] * s_.bXi[k] * s_.vol[s_.bJ[k]];
            const double projCoef = proj / mi;
            const double tv = -3.0 * p / mi;
            const double Vi = s_.vol[i];
            double wDev = 0;
            for (uint32_t k = k0; k < k1; ++k) {
                if (s_.bJ[k] & kBondBroken) { s_.bT[k] = 0.f; continue; }
                const double Vj = s_.vol[s_.bJ[k]];
                const double t = td[k - k0];
                if (alphaD > 0.0) wDev += 0.5 * t * t / alphaD * Vj;
                s_.bT[k] = float((t + (tv - projCoef) * s_.bXi[k]) * Vi * Vj);
            }
            acc.eElastic += (wDev + eosEnergy(M, thMFinal)) * Vi;
            if (wp > 0.0 && Y > 0.f) {
                const float dep = float(wp / Y);
                s_.epsP[i] += dep;
                s_.rate[i] = 0.7f * s_.rate[i] + 0.3f * dep / dtPrev;
                s_.heat[i] += float(tq * wp * Vi);
                acc.ePlastic += tq * wp * Vi;
                acc.eColdWork += (1.0 - tq) * wp * Vi;
                if (M.dmg > 0) {
                    // Damage accumulation D += d(eps_p) / eps_f.
                    float ef;
                    if (M.dmg == 1) { // Johnson-Cook: triaxiality s* = -p / s_eq (s_eq = Y while yielding)
                        const float tri = std::clamp(-pc / Y, -3.f, 3.f);
                        const float Ts = std::clamp((s_.temp[i] - kRoomTemp) / std::max(1.f, M.Tm - kRoomTemp), 0.f, 1.f);
                        ef = (M.jc[0] + M.jc[1] * std::exp(M.jc[2] * tri)) *
                             (1.f + M.jc[3] * std::log(std::max(1.f, s_.rate[i]))) * (1.f + M.jc[4] * Ts);
                        ef = std::max(ef, 0.01f);
                    } else { // JH-2 / RHT: eps_f = D1 (P* + T*)^D2
                        const float PT = pc / M.sP + M.sT;
                        ef = std::max(PT > 0.f ? M.cD1 * std::pow(PT, M.cD2) : 0.f, M.cEf);
                    }
                    s_.damage[i] = ef > 0.f ? std::min(1.f, s_.damage[i] + dep / ef) : 1.f;
                }
            } else {
                s_.rate[i] *= 0.7f;
            }
        }
    });
    {
        float maxC2 = 0;
        for (const ThreadAcc& a : acc_) maxC2 = std::max(maxC2, a.maxC2);
        if (maxC2 > 0) maxC2_ = maxC2;
    }
    if (chargeTrip_.load(std::memory_order_relaxed)) checkChargeInitiation(dtPrev);
    // State-dependent step sizes pump energy into a leapfrog integrator; let the
    // step shrink immediately but grow by at most 1% per step.
    const float dtTarget = chooseDt();
    const float dt = dtLast_ > 0.f ? std::min(dtTarget, dtLast_ * 1.01f) : dtTarget;
    // Variable-step leapfrog: the kick spans half of the previous and half of this step.
    const float kick = dtLast_ > 0.f ? 0.5f * (dtLast_ + dt) : dt;
    dtLast_ = dt;

    lap(2);
    // ---- pass C: forces ----
    const float bondZeta = set_.bondDamping, contactZeta = set_.contactDamping, qv = set_.shockViscosity;
    const float kcScale = 3.f * set_.contactStiffness;
    const bool conduction = set_.heatConduction, cooling = set_.surfaceCooling;
    const float hconv = set_.convectionCoeff;
    parallelChunks(nAwake, 256, [&](int b, int e, int t) {
        ThreadAcc& tacc = acc_[t];
        for (int ii = b; ii < e; ++ii) {
            const uint32_t i = awakeList_[ii];
            const uint8_t fi = s_.flags[i];
            const MatConst& Mi = mc_[s_.mat[i]];
            const Vec3 pi = s_.pos[i], vi = s_.vel[i];
            const float Vi = s_.vol[i], mi = s_.mass[i], Ti = s_.temp[i], rhoI = mi / Vi;
            // Per-bond viscosity normalised to ~6 face neighbours so the summed
            // artificial viscosity does not grow with the horizon's bond count.
            const float qBond = qv * 6.f / std::max(6.f, float(s_.bulkBonds[i]));
            Vec3 F(0, 0, 0);
            float Qb = 0.f, Qc = 0.f, Qf = 0.f, Qk = 0.f, Qr = 0.f; // bond visc, contact, friction, conduction, cooling
            float kContact = 0.f; // summed tangent stiffness of contacts (N/m)
            const int32_t rbi = rigidBlockOf(i);
            for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                const uint32_t jb = loadBond(s_.bJ[k]);
                if (jb & kBondBroken) continue;
                const uint32_t tw = s_.bTwin[k];
                if (loadBond(s_.bJ[tw]) & kBondBroken) { storeBond(s_.bJ[k], jb | kBondBroken); continue; }
                const uint32_t j = jb;
                if (rbi >= 0 && blockOf_[j] == rbi) continue; // internal to a rigid block: no relative motion
                const Vec3 d = s_.pos[j] - pi;
                const float r2 = dot(d, d);
                if (r2 <= 1e-30f) continue;
                const float r = std::sqrt(r2);
                const Vec3 M = d * (1.f / r);
                const float Vj = s_.vol[j];
                float f = s_.bT[k] + s_.bT[tw]; // N (force states already scaled by Vi*Vj)
                const float vn = dot(s_.vel[j] - vi, M);
                const float c = 0.5f * (dampC_[i] + dampC_[j]) * bondZeta;
                f += c * vn;
                float diss = c * vn * vn;
                if (vn < 0.f) {
                    const float q = qBond * 0.5f * (rhoI + s_.mass[j] / Vj) * h2 * vn * vn;
                    f -= q;
                    diss -= q * vn;
                }
                F += M * f;
                Qb += 0.5f * diss * dt;
                if (conduction) {
                    const float G = 6.f * harmonic(Mi.k, mc_[s_.mat[j]].k) * Vi * Vj /
                                    std::max(1e-30f, std::max(s_.mw[i], s_.mw[j]));
                    Qk += G * (s_.temp[j] - Ti) * dt;
                }
            }
            if (loadRelaxed(s_.contact[i]) || (fi & PF_NOBOND)) {
                grid_.forEachNear(pi, [&](uint32_t j) {
                    if (j == i) return;
                    const uint8_t fj = s_.flags[j];
                    if (fj & PF_DEAD) return;
                    const Vec3 d = s_.pos[j] - pi;
                    const float r2 = dot(d, d);
                    if (r2 >= h2) return;
                    if (rbi >= 0 && blockOf_[j] == rbi) return;
                    // Contact distance: one spacing, except for pairs that were bonded closer than that (where two
                    // parts' lattices meet): they touch at their bond length, so cutting that bond hands nothing to
                    // a pre-loaded contact spring (welded multi-part stacks used to gain energy when they failed).
                    float rc = h;
                    if (s_.group[j] == s_.group[i]) {
                        bool intactBond = false;
                        for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                            const uint32_t jb = loadBond(s_.bJ[k]);
                            if ((jb & kBondIndexMask) != j) continue;
                            if (jb & kBondBroken) rc = std::min(h, s_.bXi[k]);
                            else intactBond = true;
                            break;
                        }
                        if (intactBond || r2 >= rc * rc) return;
                    }
                    if (!s_.awake[j]) storeRelaxed(wake_[j], 1);
                    if (!loadRelaxed(s_.contact[j])) storeRelaxed(s_.contact[j], 1);
                    if ((fi ^ fj) & PF_PROJECTILE) contactFlag_.store(true, std::memory_order_relaxed);
                    if (s_.group[j] != s_.group[i]) touch_[i] = 1;
                    const float r = std::sqrt(r2);
                    const Vec3 nrm = r > 1e-6f * h ? d * (1.f / r) : Vec3(0.f, i < j ? 1.f : -1.f, 0.f);
                    const MatConst& Mj = mc_[s_.mat[j]];
                    const float kc = kcScale * harmonic(Mi.K, Mj.K) * h;
                    const float ov = rc - r;
                    float N = kc * ov * (1.f + 2.f * ov / h);
                    kContact += kc * (1.f + 4.f * ov / h);
                    // Stored contact energy (each side books half): U = kc (ov^2/2 + 2 ov^3 / 3h)
                    tacc.eElastic += 0.5 * double(kc) * (0.5 * double(ov) * ov + 2.0 * double(ov) * ov * ov / (3.0 * h));
                    const Vec3 dv = s_.vel[j] - vi;
                    const float vn = dot(dv, nrm);
                    const float mj = s_.mass[j];
                    const float cn = 2.f * contactZeta * std::sqrt(kc * mi * mj / (mi + mj));
                    N -= cn * vn;
                    float diss = 0.f;
                    if (vn < 0.f) {
                        const float q = qv * 0.5f * (rhoI + mj / s_.vol[j]) * h2 * vn * vn;
                        N += q;
                        diss -= q * vn;
                    }
                    if (N <= 0.f) return;
                    diss += cn * vn * vn;
                    F -= nrm * N;
                    Qc += 0.5f * diss * dt;
                    const Vec3 vt = dv - nrm * vn;
                    const float vtl = length(vt);
                    if (vtl > 1e-6f) {
                        // Coulomb friction, but never more than the weaker side can carry in shear
                        // (hot / molten / yielding metal flows instead of jamming like sand).
                        const float cap = std::min(tau_[i], tau_[j]) * h2;
                        const float Ft = std::min({0.5f * (Mi.friction + Mj.friction) * N, cn * vtl, cap});
                        F += vt * (Ft / vtl);
                        Qf += 0.5f * Ft * vtl * dt;
                    }
                    if (conduction) Qk += 0.25f * harmonic(Mi.k, Mj.k) * h * (s_.temp[j] - Ti) * dt;
                });
            }
            if (gravityOn) F.y -= mi * kGravity;
            if (groundOn_) {
                const float pen = groundY_ + 0.5f * h - pi.y;
                if (pen > 0.f) {
                    const float kg = kcScale * Mi.K * h;
                    const float cg = 2.f * contactZeta * std::sqrt(kg * mi);
                    float N = kg * pen * (1.f + 2.f * pen / h) - cg * vi.y;
                    if (N > 0.f) {
                        F.y += N;
                        touch_[i] = 1;
                        const Vec3 vt(vi.x, 0.f, vi.z);
                        const float vtl = length(vt);
                        if (vtl > 1e-6f) {
                            const float Ft = std::min(set_.groundFriction * N, cg * vtl);
                            F -= vt * (Ft / vtl);
                            Qf += Ft * vtl * dt;
                        }
                    }
                }
            }
            if (cooling && Ti > Ta + 1.f) {
                const float bulk = std::max<float>(1.f, s_.bulkBonds[i]);
                const float exposure = (fi & PF_NOBOND) ? 1.f : clampf(1.f - s_.intact[i] / bulk, 0.f, 1.f);
                if (exposure > 0.f) {
                    const float A = 3.f * h2 * exposure;
                    const float T2 = Ti * Ti, Ta2 = Ta * Ta;
                    Qr -= A * (hconv * (Ti - Ta) + Mi.emiss * float(kStefanBoltzmann) * (T2 * T2 - Ta2 * Ta2)) * dt;
                }
            }
            s_.force[i] = F;
            s_.heat[i] += Qb + Qc + Qf + Qk + Qr;
            tacc.eBondVisc += Qb; tacc.eContact += Qc; tacc.eFriction += Qf; tacc.eCond += Qk; tacc.eCool += Qr;
            if (kContact > 0.f) tacc.maxW2 = std::max(tacc.maxW2, kContact / mi);
        }
    });
    {
        float w2 = 0;
        double el = 0;
        for (const ThreadAcc& a : acc_) {
            w2 = std::max(w2, a.maxW2);
            ledger_[0] += a.ePlastic; ledger_[1] += a.eBondVisc; ledger_[2] += a.eContact; ledger_[3] += a.eFriction;
            ledger_[4] += a.eCond; ledger_[5] += a.eThermal; ledger_[6] += a.eCool; ledger_[7] += a.eRelease;
            ledger_[8] += a.eColdWork;
            el += a.eElastic;
        }
        maxW2_ = w2;
        elastic_ = el;
    }

    lap(3);
    // ---- vehicles: traction toward the target speed, limited by tyre friction (mu g) ----
    for (const Drive& d : drives_) {
        if (d.members.empty() || d.mass <= 0) continue;
        Vec3 mom(0, 0, 0);
        double mass = 0, touchMass = 0;
        for (uint32_t i : d.members) {
            if (s_.flags[i] & PF_DEAD) continue;
            mom += s_.vel[i] * s_.mass[i];
            mass += s_.mass[i];
            if (touch_[i]) touchMass += s_.mass[i];
        }
        if (mass <= 0 || touchMass <= 0) continue; // airborne: no traction
        Vec3 dv = d.velocity - mom / float(mass);
        dv.y = 0.f;
        const float tau = 0.05f;
        Vec3 a = dv / tau;
        const float aMax = d.traction * kGravity;
        if (length(a) > aMax) a = normalize(a) * aMax;
        const Vec3 Ftot = a * float(mass);
        for (uint32_t i : d.members)
            if (touch_[i] && !(s_.flags[i] & PF_DEAD)) s_.force[i] += Ftot * float(s_.mass[i] / touchMass);
    }

    // ---- electricity: Joule heat + Lorentz forces ----
    if (electric_ && electric_->active()) electric_->step(*this, dt);
    // ---- air: gas pressure / drag / blast loading ----
    if (air_ && air_->active()) air_->step(*this, dt);

    // ---- fuse / detonation ----
    if (firstContactTime_ < 0 && contactFlag_.load(std::memory_order_relaxed)) firstContactTime_ = time_;
    if (hasExplosive_ && !detonated_ && firstContactTime_ >= 0 && time_ - firstContactTime_ >= fuseDelay_) detonate();
    // ---- reactive armour: detonation fronts sweeping through initiated charges ----
    if (!chargePlan_.empty()) applyChargeKicks();

    lap(7);
    // ---- pass D: heat + integration ----
    const float settleFactor = settling_ ? std::exp(-set_.settleDamping * std::sqrt(std::max(1.f, maxC2_)) /
                                                    std::max(1e-6f, length(bmax_ - bmin_)) * dt)
                                         : 1.f;
    const float arena2 = arenaRadius_ * arenaRadius_;
    const bool resleep = anySleep_ && set_.allowResleep;
    parallelChunks(nHalo, 1024, [&](int b, int e, int t) {
        ThreadAcc& acc = acc_[t];
        for (int ii = b; ii < e; ++ii) {
            const uint32_t i = haloList_[ii];
            if (s_.heat[i] != 0.f) {
                float q = s_.heat[i];
                if (q > 0.f) {
                    acc.posHeat += q;
                    if (heatScale_ < 1.f) { acc.paid += q * (1.f - heatScale_); q *= heatScale_; }
                }
                acc.debt += applyHeat(i, q);
                s_.heat[i] = 0.f;
            }
            if (!s_.awake[i] || (s_.flags[i] & PF_DEAD)) continue;
            if (rigidBlockOf(i) >= 0) continue; // moved by its block
            if (s_.flags[i] & PF_FIXED) { s_.vel[i] = Vec3(); continue; }
            Vec3 v = s_.vel[i] + s_.force[i] * (kick / s_.mass[i]);
            if (settling_) v *= settleFactor;
            const float v2 = length2(v);
            if (isBad(v.x) || isBad(v.y) || isBad(v.z) || v2 > kKillSpeed2) {
                s_.flags[i] |= PF_DEAD;
                s_.vel[i] = Vec3();
                continue;
            }
            s_.vel[i] = v;
            s_.pos[i] += v * dt;
            if (length2(s_.pos[i] - sceneCenter_) > arena2) { s_.flags[i] |= PF_DEAD; continue; }
            acc.maxV2 = std::max(acc.maxV2, v2);
            acc.ke += 0.5 * s_.mass[i] * v2;
            acc.maxDisp2 = std::max(acc.maxDisp2, length2(s_.pos[i] - gridPos_[i]));
            if (anySleep_) {
                if (v2 > wake2)
                    for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                        const uint32_t j = s_.bJ[k];
                        if (!(j & kBondBroken) && !s_.awake[j]) storeRelaxed(wake_[j], 1);
                    }
                if (resleep && sleepy_[i] && !(s_.flags[i] & (PF_PROJECTILE | PF_NOBOND)) &&
                    s_.intact[i] == s_.bCount[i] && v2 < sleep2) {
                    if (++s_.quiet[i] > 200) { s_.awake[i] = 0; s_.vel[i] = Vec3(); s_.quiet[i] = 0; }
                } else {
                    s_.quiet[i] = 0;
                }
            }
        }
    });

    lap(4);
    if (useBlocks) integrateBlocks(dt, kick);
    lap(5);

    float maxV2 = 0, maxDisp2 = 0;
    double ke = 0, debt = 0, paid = 0, posHeat = 0;
    for (const ThreadAcc& a : acc_) {
        maxV2 = std::max(maxV2, a.maxV2);
        maxDisp2 = std::max(maxDisp2, a.maxDisp2);
        ke += a.ke;
        debt += a.debt; paid += a.paid; posHeat += a.posHeat;
    }
    heatDebt_ = std::max(0.0, heatDebt_ + debt - paid);
    // Next step trims at most 90% of new dissipative heat until the debt is repaid.
    heatScale_ = posHeat > 0.0 ? float(1.0 - std::clamp(heatDebt_ / posHeat, 0.0, 0.9)) : 1.f;
    maxV2_ = maxV2;
    if (std::sqrt(maxDisp2) > 0.5f * skin_) gridDirty_ = true;
    time_ += dt;
    ++steps_;

    if (settling_ && steps_ > 200 && (ke < 1e-7 * settleEnergyRef_ || steps_ > 400000)) {
        settling_ = false;
        time_ = 0;
        history_.clear();
        lastHistoryTime_ = -1;
        for (size_t i = 0; i < s_.size(); ++i)
            if (s_.flags[i] & PF_PROJECTILE) s_.awake[i] = 1;
    }
}

void Simulation::detonate() {
    detonated_ = true;
    if (air_ && air_->active()) { // detonation products as high-pressure gas drive the casing
        air_->detonate(*this);
        return;
    }
    const size_t n = s_.size();
    Vec3 c(0, 0, 0);
    double C = 0, Mcase = 0, egy = 0;
    for (size_t i = 0; i < n; ++i) {
        if (!(s_.flags[i] & PF_PROJECTILE) || (s_.flags[i] & PF_DEAD)) continue;
        if (s_.flags[i] & PF_EXPLOSIVE) {
            c += s_.pos[i] * s_.mass[i];
            C += s_.mass[i];
            egy += s_.mass[i] * mc_[s_.mat[i]].gurney;
        } else {
            Mcase += s_.mass[i];
        }
    }
    if (C <= 0) return;
    c = c / float(C);
    const Vec3 axis = shot_.dir;
    const double Eg = egy / C;
    // Cylindrical Gurney equation: V = sqrt(2E) / sqrt(M/C + 1/2)
    const float vG = float(std::sqrt(2.0 * Eg) / std::sqrt(Mcase / C + 0.5));
    float rCharge = 1e-9f;
    for (size_t i = 0; i < n; ++i)
        if ((s_.flags[i] & PF_EXPLOSIVE) && (s_.flags[i] & PF_PROJECTILE)) { // target charges are not part of the shell
            const Vec3 r = s_.pos[i] - c;
            rCharge = std::max(rCharge, length(r - axis * dot(r, axis)));
        }
    // Energy of the shell before / after the kick: the difference is the chemical energy released.
    auto shellEnergy = [&]() {
        double e = 0;
        for (size_t i = 0; i < n; ++i) {
            if (!(s_.flags[i] & PF_PROJECTILE) || (s_.flags[i] & PF_DEAD)) continue;
            const MatConst& mc = mc_[s_.mat[i]];
            const float ph = s_.melt[i];
            e += 0.5 * s_.mass[i] * length2(s_.vel[i]) +
                 s_.mass[i] * (mc.cp * double(s_.temp[i] - s_.tRef[i]) + std::min(ph, 1.f) * mc.Lf + std::max(ph - 1.f, 0.f) * mc.Lv);
        }
        return e;
    };
    const double eBefore = shellEnergy();
    for (size_t i = 0; i < n; ++i) {
        if (!(s_.flags[i] & PF_PROJECTILE) || (s_.flags[i] & PF_DEAD)) continue;
        const Vec3 r = s_.pos[i] - c;
        const Vec3 lateral = r - axis * dot(r, axis);
        Vec3 dir = normalize(lateral + axis * (0.4f * dot(r, axis)));
        if (length2(dir) < 0.5f) dir = axis;
        if (s_.flags[i] & PF_EXPLOSIVE) {
            s_.vel[i] += dir * (vG * clampf(length(lateral) / rCharge, 0.2f, 1.f));
            s_.flags[i] = uint8_t((s_.flags[i] & ~PF_EXPLOSIVE) | PF_NOBOND);
            // Detonation products: hot gas (phase 2 = fully vaporised, consistent with T > Tb, so the
            // enthalpy bookkeeping in applyHeat keeps this energy instead of snapping to the plateau).
            s_.temp[i] = std::max(3000.f, mc_[s_.mat[i]].Tb + 1.f);
            s_.melt[i] = 2.f;
            for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                s_.bJ[k] |= kBondBroken;
                s_.bJ[s_.bTwin[k]] |= kBondBroken;
            }
        } else {
            s_.vel[i] += dir * vG;
        }
        s_.awake[i] = 1;
        s_.contact[i] = 1;
    }
    chemReleased_ += shellEnergy() - eBefore;
}

void Simulation::stepAtomic() {
    const int n = (int)s_.size();
    const float dt = chooseDt();
    dtLast_ = dt;
    for (ThreadAcc& a : acc_) a = ThreadAcc{};
    if (gridDirty_) {
        grid_.build(s_.pos.data(), s_.size(), gridCell_, s_.flags.data(), PF_DEAD);
        gridPos_ = s_.pos;
        gridDirty_ = false;
    }
    const int nm = (int)mats_.size();
    double pe = 0.0;
    if (atomPot_) {
        atomPot_->computeForces(*this);
        pe = atomPot_->potentialEnergy();
    } else {
        parallelChunks(n, 256, [&](int b, int e, int t) {
            double peLocal = 0.0;
            for (int i = b; i < e; ++i) {
                if (s_.flags[i] & PF_DEAD) { s_.force[i] = Vec3(); continue; }
                const bool fixed = (s_.flags[i] & PF_FIXED) != 0;
                const Vec3 pi = s_.pos[i];
                const PairPot* row = &pairs_[size_t(s_.mat[i]) * nm];
                Vec3 F(0, 0, 0);
                grid_.forEachNear(pi, [&](uint32_t j) {
                    if (j == uint32_t(i) || (s_.flags[j] & PF_DEAD)) return;
                    const Vec3 d = s_.pos[j] - pi;
                    const float r2 = dot(d, d);
                    const PairPot& pp = row[s_.mat[j]];
                    if (r2 >= pp.rc2 || r2 <= 0.f) return;
                    const float r = std::sqrt(r2);
                    const float ex = std::exp(-pp.a * (r - pp.r0));
                    const float dphi = 2.f * pp.a * pp.D * (ex - ex * ex) - pp.dphiC;
                    F += d * (dphi / r);
                    // force-shifted pair energy, half per side
                    peLocal += 0.5 * (double(pp.D) * ((1.0 - ex) * (1.0 - ex) - 1.0) - pp.phiC - double(r - pp.rc) * pp.dphiC);
                });
                s_.force[i] = fixed ? Vec3() : F;
            }
            acc_[t].eElastic += peLocal;
        });
        for (const ThreadAcc& a : acc_) pe += a.eElastic;
    }
    // Potential energy relative to the start (the ledger's "elastic" term at the atomic level).
    if (!atomPE0Set_) { atomPE0_ = pe; atomPE0Set_ = true; }
    elastic_ = pe - atomPE0_;
    const float arena2 = arenaRadius_ * arenaRadius_;
    parallelChunks(n, 1024, [&](int b, int e, int t) {
        ThreadAcc& acc = acc_[t];
        for (int i = b; i < e; ++i) {
            if (s_.flags[i] & (PF_DEAD | PF_FIXED)) continue;
            const Vec3 v = s_.vel[i] + s_.force[i] * (dt / s_.mass[i]);
            const float v2 = length2(v);
            if (isBad(v.x) || isBad(v.y) || isBad(v.z) || v2 > kKillSpeed2) { s_.flags[i] |= PF_DEAD; continue; }
            s_.vel[i] = v;
            s_.pos[i] += v * dt;
            if (length2(s_.pos[i] - sceneCenter_) > arena2) { s_.flags[i] |= PF_DEAD; continue; }
            acc.maxV2 = std::max(acc.maxV2, v2);
            acc.ke += 0.5 * s_.mass[i] * v2;
            acc.maxDisp2 = std::max(acc.maxDisp2, length2(s_.pos[i] - gridPos_[i]));
        }
    });
    float maxV2 = 0, maxDisp2 = 0;
    for (const ThreadAcc& a : acc_) { maxV2 = std::max(maxV2, a.maxV2); maxDisp2 = std::max(maxDisp2, a.maxDisp2); }
    maxV2_ = maxV2;
    if (std::sqrt(maxDisp2) > 0.5f * skin_) gridDirty_ = true;
    time_ += dt;
    ++steps_;
}

void Simulation::setThermalFastForward(bool on) {
    if (atomic() || subAtomic()) return;
    thermalMode_ = on;
    gridDirty_ = true;
}

void Simulation::stepThermal() {
    const int n = (int)s_.size();
    const float h = h_, h2 = h * h;
    if (gridDirty_) {
        grid_.build(s_.pos.data(), s_.size(), gridCell_, s_.flags.data(), PF_DEAD);
        gridPos_ = s_.pos;
        gridDirty_ = false;
    }
    // Stable explicit step: dt < m c / sum(G).
    std::vector<float>& sumG = tmpF_;
    sumG.assign(n, 0.f);
    const float Ta = set_.ambientTemp, hconv = set_.convectionCoeff;
    const bool cooling = set_.surfaceCooling;
    parallelChunks(n, 512, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            if (s_.flags[i] & PF_DEAD) continue;
            const MatConst& Mi = mc_[s_.mat[i]];
            const float Vi = s_.vol[i], Ti = s_.temp[i];
            float P = 0.f, G = 0.f;
            for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                const uint32_t j = s_.bJ[k];
                if (j & kBondBroken) continue;
                const float g = 6.f * harmonic(Mi.k, mc_[s_.mat[j]].k) * Vi * s_.vol[j] / std::max(s_.mw[i], s_.mw[j]);
                P += g * (s_.temp[j] - Ti);
                G += g;
            }
            grid_.forEachNear(s_.pos[i], [&](uint32_t j) {
                if (j == uint32_t(i) || (s_.flags[j] & PF_DEAD)) return;
                if (length2(s_.pos[j] - s_.pos[i]) >= 1.1f * h2) return;
                if (s_.group[j] == s_.group[i] && hasIntactBond(i, j)) return;
                const float g = 0.25f * harmonic(Mi.k, mc_[s_.mat[j]].k) * h;
                P += g * (s_.temp[j] - Ti);
                G += g;
            });
            if (cooling && Ti > Ta + 0.1f) {
                const float bulk = std::max<float>(1.f, s_.bulkBonds[i]);
                const float exposure = (s_.flags[i] & PF_NOBOND) ? 1.f : clampf(1.f - s_.intact[i] / bulk, 0.f, 1.f);
                const float A = 3.f * h2 * exposure;
                const float T2 = Ti * Ti, Ta2 = Ta * Ta;
                P -= A * (hconv * (Ti - Ta) + Mi.emiss * float(kStefanBoltzmann) * (T2 * T2 - Ta2 * Ta2));
                G += A * (hconv + 4.f * Mi.emiss * float(kStefanBoltzmann) * T2 * Ti);
            }
            s_.heat[i] = P;
            sumG[i] = G;
        }
    });
    float dt = 1e30f;
    for (int i = 0; i < n; ++i)
        if (sumG[i] > 0.f && !(s_.flags[i] & PF_DEAD))
            dt = std::min(dt, 0.25f * s_.mass[i] * mc_[s_.mat[i]].cp / sumG[i]);
    if (dt > 1e29f) dt = 1.f;
    dt = std::min(dt, 60.f);
    parallelChunks(n, 2048, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            if (s_.flags[i] & PF_DEAD) { s_.heat[i] = 0.f; continue; }
            applyHeat(i, s_.heat[i] * dt);
            s_.heat[i] = 0.f;
        }
    });
    dtLast_ = dt;
    time_ += dt;
    ++steps_;
}

// ---------------------------------------------------------------------------
// Tools
// ---------------------------------------------------------------------------
size_t Simulation::demolishBox(const Vec3& center, const Vec3& he, const Mat3& R) {
    const Mat3 Rt = R.transposed();
    size_t count = 0;
    for (size_t i = 0; i < s_.size(); ++i) {
        if (s_.flags[i] & PF_DEAD) continue;
        const Vec3 l = Rt * (s_.pos[i] - center);
        if (std::fabs(l.x) > he.x || std::fabs(l.y) > he.y || std::fabs(l.z) > he.z) continue;
        s_.flags[i] |= PF_DEAD;
        s_.vel[i] = Vec3();
        if (!blockOf_.empty() && blockOf_[i] >= 0) blocks_[blockOf_[i]].rigid = false;
        for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
            const uint32_t j = s_.bJ[k] & kBondIndexMask;
            if (!(s_.bJ[k] & kBondBroken)) { s_.awake[j] = 1; s_.contact[j] = 1; }
            s_.bJ[k] |= kBondBroken;
            s_.bJ[s_.bTwin[k]] |= kBondBroken;
        }
        ++count;
    }
    gridDirty_ = true;
    return count;
}

size_t Simulation::heatBox(const Vec3& center, const Vec3& he, const Mat3& R, float temperature) {
    const Mat3 Rt = R.transposed();
    size_t count = 0;
    for (size_t i = 0; i < s_.size(); ++i) {
        if (s_.flags[i] & PF_DEAD) continue;
        const Vec3 l = Rt * (s_.pos[i] - center);
        if (std::fabs(l.x) > he.x || std::fabs(l.y) > he.y || std::fabs(l.z) > he.z) continue;
        const MatConst& c = mc_[s_.mat[i]];
        s_.temp[i] = temperature;
        s_.melt[i] = temperature > c.Tb ? 2.f : (temperature > c.Tm ? 1.f : 0.f);
        s_.awake[i] = 1;
        if (!blockOf_.empty() && blockOf_[i] >= 0) blocks_[blockOf_[i]].rigid = false;
        for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) s_.awake[s_.bJ[k] & kBondIndexMask] = 1;
        ++count;
    }
    return count;
}

void Simulation::wakeAll() {
    for (size_t i = 0; i < s_.size(); ++i)
        if (!(s_.flags[i] & PF_DEAD)) s_.awake[i] = 1;
}

// ---------------------------------------------------------------------------
// Diagnostics
// ---------------------------------------------------------------------------
void Simulation::computeAtomicTemperatures() {
    const int n = (int)s_.size();
    if (grid_.empty()) return;
    tmpV_.resize(n);
    tmpF_.resize(n);
    const float kB = float(kBoltzmann);
    parallelChunks(n, 512, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            const float rc = (float)pots_[s_.mat[i]].rc, rn = (float)pots_[s_.mat[i]].rnn * 1.2f;
            Vec3 p(0, 0, 0);
            float m = 0;
            int coord = 0;
            grid_.forEachNear(s_.pos[i], [&](uint32_t j) {
                if (s_.flags[j] & PF_DEAD) return;
                const float d2 = length2(s_.pos[j] - s_.pos[i]);
                if (d2 > rc * rc) return;
                if (j != uint32_t(i) && d2 < rn * rn) ++coord;
                // Thermal motion is measured against the local flow of the same body only;
                // mixing bodies at an impact interface would read their relative speed as heat.
                if (s_.group[j] != s_.group[i]) return;
                p += s_.vel[j] * s_.mass[j];
                m += s_.mass[j];
            });
            tmpV_[i] = m > 0 ? p / m : s_.vel[i];
            s_.intact[i] = (uint8_t)std::min(coord, 255);
        }
    });
    parallelChunks(n, 2048, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) tmpF_[i] = s_.mass[i] * length2(s_.vel[i] - tmpV_[i]) / (3.f * kB);
    });
    parallelChunks(n, 512, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            const float rc = (float)pots_[s_.mat[i]].rc;
            float sum = 0;
            int c = 0;
            grid_.forEachNear(s_.pos[i], [&](uint32_t j) {
                if ((s_.flags[j] & PF_DEAD) || s_.group[j] != s_.group[i] || length2(s_.pos[j] - s_.pos[i]) > rc * rc) return;
                sum += tmpF_[j];
                ++c;
            });
            s_.temp[i] = c ? sum / c : tmpF_[i];
        }
    });
}

void Simulation::computeStats() {
    SimStats& st = stats_;
    const double stepMs = st.stepMs;
    st = SimStats{};
    st.stepMs = stepMs;
    st.time = time_;
    st.dt = dtLast_;
    st.steps = steps_;
    st.detonated = detonated_;
    st.settling = settling_;
    const size_t n = s_.size();
    st.particles = n;
    if (n == 0) return;
    if (subAtomic() && sub_) sub_->updateDerived(*this);
    if (atomic()) computeAtomicTemperatures();

    const int nt = maxThreads() + 1;
    struct alignas(64) Acc {
        size_t awake = 0, dead = 0, molten = 0, proj = 0, broken = 0, bad = 0;
        float maxT = 0, maxTP = 0, maxTT = 0, depth = -1e30f;
        double ke = 0, heat = 0, pke = 0, intactMass = 0, intactMomentum = 0, escaped = 0;
        bool perforated = false;
    };
    std::vector<Acc> acc(nt);
    const Vec3 dir = shot_.dir, entry = shot_.entry, aim = shot_.aim;
    const float exitS = shot_.sExit + 2.f * h_;
    const bool continuum = !atomic() && !subAtomic();
    parallelChunks((int)n, 4096, [&](int b, int e, int t) {
        Acc& a = acc[t];
        for (int i = b; i < e; ++i) {
            const uint8_t f = s_.flags[i];
            if (f & PF_DEAD) {
                ++a.dead;
                // Removed particles carry their energy out of the books (explosive converted to gas
                // by the air solver is accounted there instead).
                if ((!(f & PF_EXPLOSIVE) || reactiveChargeOf(size_t(i)) >= 0) && !atomic() && !subAtomic()) {
                    const MatConst& c = mc_[s_.mat[i]];
                    const float ph = s_.melt[i];
                    a.escaped += 0.5 * s_.mass[i] * length2(s_.vel[i]) +
                                 s_.mass[i] * (c.cp * double(s_.temp[i] - s_.tRef[i]) + std::min(ph, 1.f) * c.Lf +
                                               std::max(ph - 1.f, 0.f) * c.Lv);
                }
                continue;
            }
            if (s_.awake[i]) ++a.awake;
            const float T = s_.temp[i];
            const float v2 = length2(s_.vel[i]);
            a.ke += 0.5 * s_.mass[i] * v2;
            a.maxT = std::max(a.maxT, T);
            if (continuum) {
                const MatConst& c = mc_[s_.mat[i]];
                if (s_.melt[i] >= 1.f) ++a.molten;
                const float f = s_.melt[i];
                a.heat += s_.mass[i] * (c.cp * double(T - s_.tRef[i]) + std::min(f, 1.f) * c.Lf +
                                        std::max(f - 1.f, 0.f) * c.Lv);
                a.broken += s_.bCount[i] - s_.intact[i];
            }
            if (f & PF_PROJECTILE) {
                ++a.proj;
                a.maxTP = std::max(a.maxTP, T);
                a.pke += 0.5 * s_.mass[i] * v2;
                if (shot_.valid) {
                    if (cols_.empty()) {
                        a.depth = std::max(a.depth, dot(s_.pos[i] - entry, dir));
                        if (shot_.hit && dot(s_.pos[i] - aim, dir) > exitS) a.perforated = true;
                    } else {
                        const Vec3 r = s_.pos[i] - aim;
                        const auto it = cols_.find(colKey(r));
                        if (it != cols_.end()) {
                            const float sA = dot(r, dir);
                            a.depth = std::max(a.depth, sA - it->second.first);
                            if (sA > it->second.second + 2.f * h_) a.perforated = true;
                        }
                    }
                    const bool intactP = continuum ? ((f & PF_NOBOND) || s_.intact[i] * 2 >= s_.bCount[i])
                                                   : s_.intact[i] * 2 >= s_.coord0[i];
                    if (intactP) {
                        a.intactMass += s_.mass[i];
                        a.intactMomentum += s_.mass[i] * dot(s_.vel[i], dir);
                    }
                }
            } else {
                a.maxTT = std::max(a.maxTT, T);
                if (shot_.valid && shot_.hit) {
                    const Vec3 r = s_.pos[i] - aim;
                    if (cols_.empty()) { if (dot(r, dir) > exitS) ++a.bad; }
                    else {
                        const auto it = cols_.find(colKey(r));
                        if (it != cols_.end() && dot(r, dir) > it->second.second + 2.f * h_) ++a.bad;
                    }
                }
            }
        }
    });
    double intactMass = 0, intactMom = 0;
    float depth = -1e30f;
    for (const Acc& a : acc) {
        st.awake += a.awake; st.dead += a.dead; st.molten += a.molten; st.projectileParticles += a.proj;
        st.brokenBonds += a.broken; st.behindArmorDebris += a.bad;
        st.maxTemp = std::max(st.maxTemp, a.maxT);
        st.maxTempProjectile = std::max(st.maxTempProjectile, a.maxTP);
        st.maxTempTarget = std::max(st.maxTempTarget, a.maxTT);
        st.kineticEnergy += a.ke; st.heatEnergy += a.heat; st.projectileKE += a.pke; st.escapedEnergy += a.escaped;
        intactMass += a.intactMass; intactMom += a.intactMomentum;
        depth = std::max(depth, a.depth);
        st.perforated = st.perforated || a.perforated;
        perforated_ = perforated_ || a.perforated; // sticky: a shell that exits and drifts sideways still perforated
    }
    st.bonds = s_.bJ.size() / 2;
    st.brokenBonds /= 2;
    st.elasticEnergy = elastic_;
    st.plasticHeat = ledger_[0];
    st.viscousHeat = ledger_[1];
    st.contactHeat = ledger_[2];
    st.frictionHeat = ledger_[3];
    st.conductionNet = ledger_[4];
    st.thermalWork = ledger_[5];
    st.radiated = -ledger_[6];
    st.bondRelease = ledger_[7];
    st.coldWork = ledger_[8];
    st.chemicalReleased = chemReleased_;
    st.reactiveCharges = charges_.size();
    for (ReactiveCharge& ch : charges_) {
        st.chargesInitiated += ch.initiated ? 1 : 0;
        if (ch.initiated) continue;
        float pk = 0.f, fl = 0.f;
        for (uint32_t i : ch.members) { pk = std::max(pk, wwPeak_[i]); fl = std::max(fl, wwFluence_[i]); }
        ch.peakPressure = pk;
        ch.peakFluence = fl;
    }
    if (air_ && air_->active()) {
        const AirSolver::Stats& as = air_->stats();
        st.chemicalReleased += as.released;
        st.gasEnergyChange = as.energy - airE0_;
        st.gasOutflow = as.outEnergy + as.outsideEnergy;
    }
    st.heatDebt = heatDebt_;
    for (int k = 0; k < 8; ++k) st.phaseMs[k] = prof_[k];
    st.initialEnergy = initialKE_;
    st.penetration = shot_.valid && shot_.hit ? std::max(0.f, depth) : 0.f;
    st.perforated = st.perforated || perforated_;
    st.projectileVelocity = intactMass > 0 ? float(intactMom / intactMass) : 0.f;
    st.projectileMassFraction = projMass0_ > 0 ? float(intactMass / projMass0_) : 0.f;
}

void Simulation::recordHistory() {
    if (time_ <= lastHistoryTime_) return;
    const double minGap = autoStop_ > 0 ? autoStop_ / 2000.0 : 0.0;
    if (lastHistoryTime_ >= 0 && time_ - lastHistoryTime_ < minGap) return;
    lastHistoryTime_ = time_;
    const SimStats& st = stats_;
    history_.push_back({float(time_ * 1e6), st.penetration * 1e3f, st.projectileVelocity, st.maxTemp,
                        st.projectileMassFraction, float(st.heatEnergy * 1e-3), float(st.kineticEnergy * 1e-3)});
    if (history_.size() > 6000) {
        std::vector<HistoryPoint> half;
        half.reserve(history_.size() / 2 + 1);
        for (size_t i = 0; i < history_.size(); i += 2) half.push_back(history_[i]);
        history_.swap(half);
    }
}

// ---------------------------------------------------------------------------
// Reactive armour (ERA)
//
// Every connected explosive region of a target part whose material has a shock-
// initiation threshold (Material::shockInitEnergy > 0) is a reactive charge. Each
// one accumulates the Walker-Wasley energy fluence E = integral p^2 / (rho0 Us) dt
// (pass B, while the pressure exceeds Material::shockInitPressure) and initiates on
// its own when one of its particles passes the critical fluence, independent of the
// projectile fuze and of other charges.
//
// The layers are millimetres thin, far below any air-grid cell, so the detonation
// drives the plates by the asymmetric Gurney sandwich (Kennedy 1970):
//   A = (1 + 2M/C) / (1 + 2N/C),  V_M = sqrt(2E) / sqrt((1 + A^3) / (3(1 + A)) + (N/C) A^2 + M/C),  V_N = A V_M
// with M / N the confining masses on either side of the layer and C the charge,
// evaluated per particle from areal masses within 1.5 spacings of it (so tapered
// edges, holes and plates larger than the layer are handled). Products get the
// linear velocity profile -V_N .. +V_M across the layer. The front starts at the
// initiation point and sweeps at the detonation velocity D; each particle is kicked
// when the front reaches its footprint position, plates tilted by the Taylor angle
// theta/2 = asin(V / 2D) toward the direction of propagation. The planned kicks carry
// zero net momentum (residual absorbed by the products) and exactly E C of kinetic
// energy; the actual energy change (including the hot products) is booked as
// chemical release.
// ---------------------------------------------------------------------------
namespace {

// Symmetric 3x3 eigen-decomposition (cyclic Jacobi). Eigenvalues ascending, vec[k] the k-th eigenvector.
void symEigen3(const double A[3][3], double val[3], Vec3 vec[3]) {
    double a[3][3], v[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    std::memcpy(a, A, sizeof a);
    for (int sweep = 0; sweep < 60; ++sweep) {
        const double off = a[0][1] * a[0][1] + a[0][2] * a[0][2] + a[1][2] * a[1][2];
        const double diag = a[0][0] * a[0][0] + a[1][1] * a[1][1] + a[2][2] * a[2][2];
        if (off <= 1e-24 * diag || off < 1e-300) break;
        for (int p = 0; p < 2; ++p)
            for (int q = p + 1; q < 3; ++q) {
                if (std::fabs(a[p][q]) < 1e-300) continue;
                const double th = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                const double t = (th >= 0 ? 1.0 : -1.0) / (std::fabs(th) + std::sqrt(th * th + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < 3; ++k) {
                    const double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for (int k = 0; k < 3; ++k) {
                    const double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for (int k = 0; k < 3; ++k) {
                    const double vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
    }
    int idx[3] = {0, 1, 2};
    std::sort(idx, idx + 3, [&](int x, int y) { return a[x][x] < a[y][y]; });
    for (int k = 0; k < 3; ++k) {
        val[k] = a[idx[k]][idx[k]];
        vec[k] = normalize(Vec3(float(v[0][idx[k]]), float(v[1][idx[k]]), float(v[2][idx[k]])));
    }
}

} // namespace

void Simulation::buildCharges() {
    charges_.clear(); chargeOf_.clear(); wwFluence_.clear(); wwPeak_.clear(); chargePlan_.clear(); chargeNext_.clear();
    chargeTrip_ = false;
    const size_t n = s_.size();
    std::vector<uint32_t> cand;
    for (size_t i = 0; i < n; ++i) {
        const uint8_t f = s_.flags[i];
        if ((f & PF_EXPLOSIVE) && !(f & (PF_PROJECTILE | PF_DEAD)) && mc_[s_.mat[i]].wwE > 0.f) cand.push_back(uint32_t(i));
    }
    if (cand.empty()) return;
    chargeOf_.assign(n, -1);
    wwFluence_.assign(n, 0.f);
    wwPeak_.assign(n, 0.f);
    wwP_.assign(n, 0.f);
    wwStamp_.assign(n, 0xffffffffu);
    // Connected regions: explosive particles of the same part within the bond horizon of each other.
    std::vector<Vec3> cp(cand.size());
    for (size_t k = 0; k < cand.size(); ++k) cp[k] = s_.pos[cand[k]];
    const float link = 1.01f * kHorizonFactor * h_;
    HashGrid g;
    g.build(cp.data(), cp.size(), link);
    std::vector<int32_t> lab(cand.size(), -1);
    std::vector<uint32_t> stack;
    for (size_t k0 = 0; k0 < cand.size(); ++k0) {
        if (lab[k0] >= 0) continue;
        const int32_t id = (int32_t)charges_.size();
        charges_.emplace_back();
        ReactiveCharge& ch = charges_.back();
        ch.part = s_.part[cand[k0]];
        lab[k0] = id;
        stack.assign(1, uint32_t(k0));
        while (!stack.empty()) {
            const uint32_t k = stack.back();
            stack.pop_back();
            ch.members.push_back(cand[k]);
            g.forEachNear(cp[k], [&](uint32_t j) {
                if (lab[j] >= 0 || s_.part[cand[j]] != s_.part[cand[k]] || length2(cp[j] - cp[k]) > link * link) return;
                lab[j] = id;
                stack.push_back(j);
            });
        }
        double m = 0, x = 0, y = 0, z = 0;
        for (uint32_t i : ch.members) {
            chargeOf_[i] = id;
            const double mi = s_.mass[i];
            m += mi; x += mi * s_.pos[i].x; y += mi * s_.pos[i].y; z += mi * s_.pos[i].z;
        }
        ch.mass = m;
        ch.centroid = m > 0 ? Vec3(float(x / m), float(y / m), float(z / m)) : cp[k0];
    }
    chargePlan_.assign(charges_.size(), {});
    chargeNext_.assign(charges_.size(), 0);
    // Reference positions + grids for the critical-diameter (disc) average of the pressure.
    chargeRef_.assign(charges_.size(), {});
    chargeGrid_.assign(charges_.size(), HashGrid{});
    for (size_t c = 0; c < charges_.size(); ++c) {
        const ReactiveCharge& ch = charges_[c];
        float dc = 0.f;
        for (uint32_t i : ch.members) dc = std::max(dc, mc_[s_.mat[i]].wwD);
        if (!(dc > 0.f)) continue;
        std::vector<Vec3>& ref = chargeRef_[c];
        ref.resize(ch.members.size());
        for (size_t k = 0; k < ch.members.size(); ++k) ref[k] = s_.pos[ch.members[k]];
        chargeGrid_[c].build(ref.data(), ref.size(), std::max(0.5f * dc, 0.51f * h_));
    }
}

bool Simulation::initiateCharge(int c, int particle) {
    if (c < 0 || c >= (int)charges_.size() || charges_[c].initiated) return false;
    const ReactiveCharge& ch = charges_[c];
    int best = -1;
    if (particle >= 0 && reactiveChargeOf(size_t(particle)) == c && !(s_.flags[particle] & PF_DEAD)) best = particle;
    else {
        float d2 = 1e30f;
        for (uint32_t i : ch.members) {
            if (s_.flags[i] & PF_DEAD) continue;
            const float e = length2(s_.pos[i] - ch.centroid);
            if (e < d2) { d2 = e; best = int(i); }
        }
    }
    if (best < 0) return false;
    planCharge(c, uint32_t(best));
    return true;
}

// Walker-Wasley integral for every loaded, unfired charge. With a critical diameter d_c > 0 the pressure
// that enters the integral is the RMS over the charge particles within d_c / 2 of the particle (reference
// positions): a load smaller than d_c (a bullet core) counts for less than one spread over d_c (a rod or
// the crater of a jet), the size effect of Held's v^2 d criterion that single coarse particles cannot see.
void Simulation::checkChargeInitiation(float dt) {
    chargeTrip_.store(false, std::memory_order_relaxed);
    const uint32_t now = uint32_t(steps_);
    for (size_t c = 0; c < charges_.size(); ++c) {
        ReactiveCharge& ch = charges_[c];
        if (ch.initiated) continue;
        const std::vector<uint32_t>& mem = ch.members;
        const bool disc = !chargeRef_[c].empty();
        // Shock pressure: the larger of the EOS pressure and the Hugoniot pressure rho0 (C0 + S up) up implied by
        // the particle velocity relative to the charge (a coarse particle hit by a jet cannot hold the ~100 GPa of
        // the impact shock in its EOS state, but it does pick up the shock's particle velocity).
        double mv[3] = {0, 0, 0}, mm = 0;
        for (uint32_t i : mem) {
            if (s_.flags[i] & PF_DEAD) continue;
            const double m = s_.mass[i];
            mv[0] += m * s_.vel[i].x; mv[1] += m * s_.vel[i].y; mv[2] += m * s_.vel[i].z; mm += m;
        }
        const Vec3 vbar = mm > 0 ? Vec3(float(mv[0] / mm), float(mv[1] / mm), float(mv[2] / mm)) : Vec3(0, 0, 0);
        for (uint32_t i : mem) {
            if (wwStamp_[i] != now || (s_.flags[i] & PF_DEAD)) continue;
            const MatConst& M = mc_[s_.mat[i]];
            const float up = length(s_.vel[i] - vbar);
            const float pH = M.rho * (M.hugC0 + M.hugS * up) * up;
            if (pH > wwP_[i]) wwP_[i] = pH;
            if (wwP_[i] > wwPeak_[i]) wwPeak_[i] = wwP_[i];
        }
        auto pNow = [&](uint32_t i) { return wwStamp_[i] == now && !(s_.flags[i] & PF_DEAD) ? wwP_[i] : 0.f; };
        int fire = -1;
        float best = 0.f;
        for (size_t k = 0; k < mem.size(); ++k) {
            const uint32_t i = mem[k];
            if (wwStamp_[i] != now || (s_.flags[i] & PF_DEAD) || !(s_.flags[i] & PF_EXPLOSIVE)) continue;
            const MatConst& M = mc_[s_.mat[i]];
            float P = wwP_[i];
            if (disc) {
                if (P < 0.25f * M.wwP) continue; // the disc around an unloaded particle stays below the floor
                const Vec3 x = chargeRef_[c][k];
                const float r2 = 0.25f * M.wwD * M.wwD;
                double sum = 0;
                int cnt = 0;
                chargeGrid_[c].forEachNear(x, [&](uint32_t q) {
                    if (length2(chargeRef_[c][q] - x) > r2) return;
                    const double pq = pNow(mem[q]);
                    sum += pq * pq;
                    ++cnt;
                });
                P = cnt ? float(std::sqrt(sum / cnt)) : P;
            }
            if (!(P > M.wwP)) continue;
            const float up = (std::sqrt(M.hugC0 * M.hugC0 + 4.f * M.hugS * P / M.rho) - M.hugC0) / (2.f * M.hugS);
            wwFluence_[i] += P * (P / (M.rho * (M.hugC0 + M.hugS * up))) * dt;
            if (wwFluence_[i] >= M.wwE && wwFluence_[i] > best) { best = wwFluence_[i]; fire = int(i); }
        }
        if (fire >= 0) planCharge(int(c), uint32_t(fire));
    }
}

double Simulation::particleEnergy(size_t i) const {
    const MatConst& c = mc_[s_.mat[i]];
    const float ph = s_.melt[i];
    return 0.5 * s_.mass[i] * length2(s_.vel[i]) +
           s_.mass[i] * (c.cp * double(s_.temp[i] - s_.tRef[i]) + std::min(ph, 1.f) * c.Lf + std::max(ph - 1.f, 0.f) * c.Lv);
}

// Energy (J) of the contact springs that the intact bonds of particle i would leave loaded if cut now
// (pairs closer than one spacing). planning = count product-product pairs once (lower index only).
double Simulation::bondContactEnergy(uint32_t i, bool planning) const {
    double u = 0;
    const MatConst& mi = mc_[s_.mat[i]];
    for (uint32_t b = s_.bStart[i], b1 = b + s_.bCount[i]; b < b1; ++b) {
        const uint32_t jb = s_.bJ[b];
        if (jb & kBondBroken) continue;
        const uint32_t j = jb;
        if (s_.flags[j] & PF_DEAD) continue;
        if (planning && (s_.flags[j] & PF_EXPLOSIVE) && reactiveChargeOf(j) == reactiveChargeOf(i) && j < i) continue;
        const float d = length(s_.pos[j] - s_.pos[i]), rc = std::min(h_, s_.bXi[b]); // contact distance (pass C)
        if (d >= rc) continue;
        const double ov = rc - d;
        const double kc = 3.0 * set_.contactStiffness * harmonic(mi.K, mc_[s_.mat[j]].K) * h_;
        u += kc * (0.5 * ov * ov + 2.0 * ov * ov * ov / (3.0 * h_));
    }
    return u;
}

void Simulation::planCharge(int ci, uint32_t initParticle) {
    ReactiveCharge& ch = charges_[ci];
    if (ch.initiated) return;
    ch.initiated = true;
    ch.tInit = time_;
    {
        float pk = 0.f, fl = 0.f;
        for (uint32_t i : ch.members) { pk = std::max(pk, wwPeak_[i]); fl = std::max(fl, wwFluence_[i]); }
        ch.peakPressure = pk;
        ch.peakFluence = fl;
    }
    std::vector<ChargeKick>& plan = chargePlan_[ci];
    plan.clear();
    chargeNext_[ci] = 0;
    std::vector<uint32_t> mem;
    mem.reserve(ch.members.size());
    for (uint32_t i : ch.members)
        if ((s_.flags[i] & PF_EXPLOSIVE) && !(s_.flags[i] & PF_DEAD)) mem.push_back(i);
    ch.initPoint = s_.pos[initParticle];
    if (mem.empty()) return;

    // ---- charge mass, energy, detonation velocity, layer frame (PCA) ----
    double C = 0, eg = 0, dsum = 0, cx = 0, cy = 0, cz = 0;
    for (uint32_t i : mem) {
        const double m = s_.mass[i];
        const MatConst& mc = mc_[s_.mat[i]];
        C += m; eg += m * mc.gurney; dsum += m * mc.detV;
        cx += m * s_.pos[i].x; cy += m * s_.pos[i].y; cz += m * s_.pos[i].z;
    }
    const double Eg = eg / C;
    const float D = std::max(100.f, float(dsum / C));
    const Vec3 cen(float(cx / C), float(cy / C), float(cz / C));
    double cov[3][3] = {};
    for (uint32_t i : mem) {
        const double m = s_.mass[i];
        const double r[3] = {double(s_.pos[i].x) - cen.x, double(s_.pos[i].y) - cen.y, double(s_.pos[i].z) - cen.z};
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) cov[a][b] += m * r[a] * r[b];
    }
    double val[3];
    Vec3 ev[3];
    symEigen3(cov, val, ev);
    Vec3 nrm = ev[0], u = ev[2], v = ev[1];
    if (mem.size() < 3 || val[1] <= 1e-6 * C * double(h_) * h_) { // a point or a line: no layer plane
        nrm = shot_.valid ? -shot_.dir : Vec3(0, 0, 1);
        const Mat3 F = frameFromForward(nrm);
        u = F.column(0); v = F.column(1);
    }
    if (shot_.valid && dot(nrm, shot_.dir) > 0.f) nrm = -nrm; // +normal faces the threat: M = front plate
    ch.normal = nrm;
    const Vec3 p0 = ch.initPoint;
    float sLo = 1e30f, sHi = -1e30f;
    for (uint32_t i : mem) {
        const float sj = dot(s_.pos[i] - cen, nrm);
        sLo = std::min(sLo, sj); sHi = std::max(sHi, sj);
    }

    // ---- sandwich members: the charge, then the confinement reached through bonds from it ----
    struct Item { uint32_t i; float a, b, s; uint8_t cls; }; // cls 0 charge, 1 M (+normal), 2 N (-normal)
    std::vector<Item> items;
    items.reserve(mem.size() * 3);
    const float R = 1.5f * h_, R2 = R * R;
    auto cellKey = [&](int64_t ia, int64_t ib) { return (ia << 32) ^ (ib & 0xffffffffLL); };
    auto cellOf = [&](float a) { return (int64_t)std::floor(a / R); };
    for (uint32_t i : mem) {
        const Vec3 r = s_.pos[i] - cen;
        items.push_back({i, dot(r, u), dot(r, v), dot(r, nrm), 0});
    }
    std::unordered_map<int64_t, std::vector<uint32_t>> footprint;
    for (uint32_t k = 0; k < (uint32_t)items.size(); ++k)
        footprint[cellKey(cellOf(items[k].a), cellOf(items[k].b))].push_back(k);
    auto inFootprint = [&](float a, float b) {
        const int64_t ia = cellOf(a), ib = cellOf(b);
        for (int64_t da = -1; da <= 1; ++da)
            for (int64_t db = -1; db <= 1; ++db) {
                const auto it = footprint.find(cellKey(ia + da, ib + db));
                if (it == footprint.end()) continue;
                for (uint32_t k : it->second) {
                    const float ea = items[k].a - a, eb = items[k].b - b;
                    if (ea * ea + eb * eb < R2) return true;
                }
            }
        return false;
    };
    const float depthMax = 0.5f * (sHi - sLo) + 0.5f * h_ + 0.05f; // at most 50 mm of confinement per side
    std::vector<uint8_t> mark(s_.size(), 0);
    for (uint32_t i : mem) mark[i] = 1;
    std::vector<uint32_t> queue;
    auto consider = [&](uint32_t j) {
        if (mark[j]) return;
        mark[j] = 1;
        const uint8_t f = s_.flags[j];
        if (f & (PF_DEAD | PF_PROJECTILE | PF_EXPLOSIVE)) return;
        const Vec3 r = s_.pos[j] - cen;
        const float sj = dot(r, nrm);
        if (std::fabs(sj) > depthMax) return;
        const float a = dot(r, u), b = dot(r, v);
        if (!inFootprint(a, b)) return;
        queue.push_back(j);
        if (!(f & PF_FIXED)) items.push_back({j, a, b, sj, uint8_t(sj >= 0.f ? 1 : 2)});
    };
    const float seed2 = (1.3f * h_) * (1.3f * h_);
    for (uint32_t i : mem) {
        for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k)
            if (!(s_.bJ[k] & kBondBroken)) consider(s_.bJ[k]);
        const Vec3 pi = s_.pos[i];
        grid_.forEachNear(pi, [&](uint32_t j) { if (length2(s_.pos[j] - pi) < seed2) consider(j); });
    }
    for (size_t q = 0; q < queue.size(); ++q) {
        const uint32_t j = queue[q];
        for (uint32_t k = s_.bStart[j], k1 = k + s_.bCount[j]; k < k1; ++k)
            if (!(s_.bJ[k] & kBondBroken)) consider(s_.bJ[k]);
    }

    // ---- local areal masses (kernel-weighted over the footprint) ----
    std::unordered_map<int64_t, std::vector<uint32_t>> cells;
    for (uint32_t k = 0; k < (uint32_t)items.size(); ++k) cells[cellKey(cellOf(items[k].a), cellOf(items[k].b))].push_back(k);
    std::vector<float> wsum(items.size() * 3, 0.f);
    parallelChunks((int)items.size(), 1024, [&](int b0, int e0, int) {
        for (int k = b0; k < e0; ++k) {
            const Item& it = items[k];
            const int64_t ia = cellOf(it.a), ib = cellOf(it.b);
            double w[3] = {0, 0, 0};
            for (int64_t da = -1; da <= 1; ++da)
                for (int64_t db = -1; db <= 1; ++db) {
                    const auto f = cells.find(cellKey(ia + da, ib + db));
                    if (f == cells.end()) continue;
                    for (uint32_t q : f->second) {
                        const float ea = items[q].a - it.a, eb = items[q].b - it.b, d2 = ea * ea + eb * eb;
                        if (d2 >= R2) continue;
                        const float x = 1.f - d2 / R2;
                        w[items[q].cls] += double(x) * x * s_.mass[items[q].i];
                    }
                }
            for (int c = 0; c < 3; ++c) wsum[size_t(k) * 3 + c] = float(w[c]);
        }
    });

    // ---- kicks ----
    const double sqrt2E = std::sqrt(2.0 * Eg);
    auto gurney = [&](double MC, double NC, float& vM, float& vN) {
        const double A = (1.0 + 2.0 * MC) / (1.0 + 2.0 * NC);
        const double den = (1.0 + A * A * A) / (3.0 * (1.0 + A)) + NC * A * A + MC;
        vM = float(sqrt2E / std::sqrt(den));
        vN = float(A * vM);
    };
    const float layer = sHi - sLo + h_;
    double Mtot = 0, Ntot = 0, Cprod = 0;
    size_t plates = 0;
    float sweep = 0.f;
    plan.reserve(items.size());
    for (size_t k = 0; k < items.size(); ++k) {
        const Item& it = items[k];
        const float wC = wsum[k * 3 + 0];
        if (!(wC > 0.f)) continue;
        float vM, vN;
        gurney(wsum[k * 3 + 1] / wC, wsum[k * 3 + 2] / wC, vM, vN);
        const Vec3 rr = s_.pos[it.i] - p0;
        const Vec3 lat = rr - nrm * dot(rr, nrm);
        const float dist = length(lat);
        const Vec3 dhat = dist > 0.5f * h_ ? lat * (1.f / dist) : Vec3(0, 0, 0);
        const float t = dist / D;
        sweep = std::max(sweep, t);
        Vec3 dv;
        const double m = s_.mass[it.i];
        if (it.cls == 0) {
            const float xi = clampf((it.s - sLo + 0.5f * h_) / layer, 0.f, 1.f);
            dv = nrm * (-vN + (vM + vN) * xi);
            Cprod += m;
        } else {
            const float V = it.cls == 1 ? vM : vN;
            const float sa = std::min(0.5f, V / (2.f * D)), ca = std::sqrt(1.f - sa * sa);
            dv = (it.cls == 1 ? nrm : -nrm) * (V * ca) + dhat * (V * sa);
            (it.cls == 1 ? Mtot : Ntot) += m;
            ++plates;
        }
        plan.push_back({t, it.i, dv, uint8_t(it.cls == 0 ? 1 : 0)});
    }
    // zero net momentum (the products take the residual), then exactly E C of kinetic energy
    double P[3] = {0, 0, 0};
    for (const ChargeKick& q : plan) {
        const double m = s_.mass[q.i];
        P[0] += m * q.dv.x; P[1] += m * q.dv.y; P[2] += m * q.dv.z;
    }
    if (Cprod > 0) {
        const Vec3 corr(float(P[0] / Cprod), float(P[1] / Cprod), float(P[2] / Cprod));
        for (ChargeKick& q : plan)
            if (q.product) q.dv -= corr;
    }
    // Cutting the products' bonds hands pairs closer than one spacing to the contact springs, which then push
    // the layer apart: that energy is part of the Gurney work, so the kicks carry the rest.
    double Uc = 0;
    for (const ChargeKick& q : plan)
        if (q.product) Uc += bondContactEnergy(q.i, true);
    double K = 0;
    for (const ChargeKick& q : plan) K += 0.5 * s_.mass[q.i] * length2(q.dv);
    const double Kt = std::max(0.5 * Eg * C, Eg * C - Uc);
    const float scale = K > 0 ? float(std::sqrt(Kt / K)) : 1.f;
    for (ChargeKick& q : plan) q.dv *= scale;
    std::sort(plan.begin(), plan.end(), [](const ChargeKick& a, const ChargeKick& b) { return a.t < b.t; });
    ch.massC = C; ch.massM = Mtot; ch.massN = Ntot;
    gurney(Mtot / C, Ntot / C, ch.vM, ch.vN);
    ch.scale = scale;
    ch.sweepTime = sweep;
    ch.plateParticles = plates;
}

void Simulation::applyChargeKicks() {
    for (size_t c = 0; c < charges_.size(); ++c) {
        ReactiveCharge& ch = charges_[c];
        if (!ch.initiated) continue;
        const std::vector<ChargeKick>& plan = chargePlan_[c];
        size_t& k = chargeNext_[c];
        if (k >= plan.size()) continue;
        const float tl = float(time_ - ch.tInit);
        double dE = 0, uc = 0;
        while (k < plan.size() && plan[k].t <= tl) {
            const ChargeKick& q = plan[k++];
            const uint32_t i = q.i;
            if (s_.flags[i] & PF_DEAD) continue;
            if (q.product && !(s_.flags[i] & PF_EXPLOSIVE)) continue; // already consumed
            const double e0 = particleEnergy(i);
            s_.vel[i] += q.dv;
            if (q.product) {
                // Detonation products: hot unbonded gas (phase 2, T > Tb so applyHeat keeps the energy).
                const MatConst& mc = mc_[s_.mat[i]];
                float T = std::max(3000.f, mc.Tb + 1.f);
                if (mc.detQ > mc.gurney) // what the Gurney work leaves in the products (Q - E_G)
                    T = std::max(mc.Tb + 1.f, s_.tRef[i] + (mc.detQ - mc.gurney - mc.Lf - mc.Lv) / mc.cp);
                s_.temp[i] = T;
                s_.melt[i] = 2.f;
                s_.flags[i] = uint8_t((s_.flags[i] & ~PF_EXPLOSIVE) | PF_NOBOND);
                // contact springs that start loaded once the bonds are gone: released chemical work too
                uc += bondContactEnergy(i, false);
                for (uint32_t b = s_.bStart[i], b1 = b + s_.bCount[i]; b < b1; ++b) {
                    const uint32_t j = s_.bJ[b] & kBondIndexMask;
                    s_.bJ[b] |= kBondBroken;
                    s_.bJ[s_.bTwin[b]] |= kBondBroken;
                    s_.contact[j] = 1;
                    if (!s_.awake[j]) wake_[j] = 1;
                }
                s_.intact[i] = 0;
            }
            s_.awake[i] = 1;
            s_.contact[i] = 1;
            if (!blockOf_.empty() && blockOf_[i] >= 0) blocks_[blockOf_[i]].rigid = false;
            dE += particleEnergy(i) - e0;
        }
        ch.released += dE + uc;
        chemReleased_ += dE + uc;
    }
}

bool Simulation::chargePlateVelocity(int c, float& vFront, float& vRear) const {
    vFront = vRear = 0.f;
    if (c < 0 || c >= (int)charges_.size() || !charges_[c].initiated) return false;
    const Vec3 nrm = charges_[c].normal;
    double mf = 0, pf = 0, mr = 0, pr = 0;
    for (const ChargeKick& q : chargePlan_[c]) {
        if (q.product || (s_.flags[q.i] & PF_DEAD)) continue;
        const double m = s_.mass[q.i];
        if (dot(q.dv, nrm) > 0.f) { mf += m; pf += m * dot(s_.vel[q.i], nrm); }
        else { mr += m; pr -= m * dot(s_.vel[q.i], nrm); }
    }
    vFront = mf > 0 ? float(pf / mf) : 0.f;
    vRear = mr > 0 ? float(pr / mr) : 0.f;
    return true;
}

// ---------------------------------------------------------------------------
// Auto-optimizer: rigid blocks
//
// Quiet regions of a structure are grouped into B^3-particle blocks that move as
// rigid bodies. Bonds inside a rigid block carry no relative motion and are not
// evaluated; bonds and contacts that leave the block are computed normally on
// its boundary particles, and their forces/torques drive the block's 6-DOF
// motion. Small loads therefore propagate through the structure as whole-block
// motion. A block dissolves into individual particles once any boundary bond
// strains past `optimizeStrain` (or something in it breaks, melts or is
// removed) and re-forms when its region has been quiet for a while.
// ---------------------------------------------------------------------------
namespace {

void quatToMat(const float q[4], Mat3& R) {
    const float w = q[0], x = q[1], y = q[2], z = q[3];
    R.m[0][0] = 1 - 2 * (y * y + z * z); R.m[0][1] = 2 * (x * y - w * z); R.m[0][2] = 2 * (x * z + w * y);
    R.m[1][0] = 2 * (x * y + w * z); R.m[1][1] = 1 - 2 * (x * x + z * z); R.m[1][2] = 2 * (y * z - w * x);
    R.m[2][0] = 2 * (x * z - w * y); R.m[2][1] = 2 * (y * z + w * x); R.m[2][2] = 1 - 2 * (x * x + y * y);
}

bool invert3(const double a[3][3], double inv[3][3]) {
    const double det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0]) +
                       a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
    if (std::fabs(det) < 1e-300) return false;
    const double id = 1.0 / det;
    inv[0][0] = (a[1][1] * a[2][2] - a[1][2] * a[2][1]) * id;
    inv[0][1] = (a[0][2] * a[2][1] - a[0][1] * a[2][2]) * id;
    inv[0][2] = (a[0][1] * a[1][2] - a[0][2] * a[1][1]) * id;
    inv[1][0] = (a[1][2] * a[2][0] - a[1][0] * a[2][2]) * id;
    inv[1][1] = (a[0][0] * a[2][2] - a[0][2] * a[2][0]) * id;
    inv[1][2] = (a[0][2] * a[1][0] - a[0][0] * a[1][2]) * id;
    inv[2][0] = (a[1][0] * a[2][1] - a[1][1] * a[2][0]) * id;
    inv[2][1] = (a[0][1] * a[2][0] - a[0][0] * a[2][1]) * id;
    inv[2][2] = (a[0][0] * a[1][1] - a[0][1] * a[1][0]) * id;
    return true;
}

} // namespace

size_t Simulation::rigidBlockCount() const {
    size_t c = 0;
    for (const Block& b : blocks_) c += b.rigid ? 1 : 0;
    return c;
}

void Simulation::buildBlocks() {
    const size_t n = s_.size();
    blockOf_.assign(n, -1);
    isBoundary_.assign(n, 0);
    blocks_.clear();
    const int B = std::clamp(set_.optimizeBlock, 2, 16);
    const float cell = B * h_;
    std::unordered_map<uint64_t, int32_t> index;
    for (size_t i = 0; i < n; ++i) {
        const uint8_t f = s_.flags[i];
        // Projectiles, loose material, vehicles, terminals and rigid-until-hit
        // objects (which already sleep) are never blocked.
        if (f & (PF_PROJECTILE | PF_NOBOND | PF_DEAD | PF_TERMINAL | PF_EXPLOSIVE)) continue;
        if (sleepy_[i] || driveOf_[i] >= 0 || s_.bCount[i] == 0) continue;
        const int64_t ix = (int64_t)std::floor(s_.pos[i].x / cell), iy = (int64_t)std::floor(s_.pos[i].y / cell),
                      iz = (int64_t)std::floor(s_.pos[i].z / cell);
        const uint64_t key = (uint64_t(s_.group[i]) << 48) ^ (uint64_t(ix & 0xFFFF) << 32) ^ (uint64_t(iy & 0xFFFF) << 16) ^
                             uint64_t(iz & 0xFFFF);
        auto it = index.find(key);
        int32_t b;
        if (it == index.end()) {
            b = (int32_t)blocks_.size();
            blocks_.emplace_back();
            index.emplace(key, b);
        } else {
            b = it->second;
        }
        blocks_[b].members.push_back(uint32_t(i));
        blockOf_[i] = b;
    }
    // Tiny blocks are not worth it: leave them as free particles.
    const int minMembers = std::max(8, B * B * B / 4);
    std::vector<Block> kept;
    for (Block& blk : blocks_) {
        if ((int)blk.members.size() < minMembers) {
            for (uint32_t i : blk.members) blockOf_[i] = -1;
            continue;
        }
        kept.push_back(std::move(blk));
    }
    blocks_.swap(kept);
    for (int32_t b = 0; b < (int32_t)blocks_.size(); ++b) {
        Block& blk = blocks_[b];
        for (uint32_t i : blk.members) {
            blockOf_[i] = b;
            if (s_.flags[i] & PF_FIXED) blk.fixed = true;
        }
    }
    for (Block& blk : blocks_) lockBlock(blk);
}

void Simulation::lockBlock(Block& b) {
    const int32_t self = blockOf_[b.members.front()];
    double M = 0;
    Vec3 X(0, 0, 0), P(0, 0, 0);
    for (uint32_t i : b.members) {
        M += s_.mass[i];
        X += s_.pos[i] * s_.mass[i];
        P += s_.vel[i] * s_.mass[i];
    }
    b.mass = M;
    b.X = X / float(M);
    b.V = P / float(M);
    b.q[0] = 1; b.q[1] = b.q[2] = b.q[3] = 0;
    b.ref.resize(b.members.size());
    b.boundary.clear();
    b.interiorMoment = Vec3(0, 0, 0);
    b.interiorMass = 0;
    Vec3 L(0, 0, 0);
    double I[3][3] = {};
    const double selfI = h_ * double(h_) / 6.0; // each particle as a small cube
    for (size_t k = 0; k < b.members.size(); ++k) {
        const uint32_t i = b.members[k];
        const Vec3 r = s_.pos[i] - b.X;
        b.ref[k] = r;
        const double m = s_.mass[i];
        L += cross(r, s_.vel[i] - b.V) * float(m);
        const double rr = dot(r, r);
        for (int a = 0; a < 3; ++a)
            for (int c = 0; c < 3; ++c) I[a][c] += m * ((a == c ? rr + selfI : 0.0) - double(r[a]) * r[c]);
        // Boundary: any intact bond leaving the block, a surface particle, or a contact searcher.
        bool boundary = s_.contact[i] != 0 || s_.intact[i] < s_.bulkBonds[i];
        for (uint32_t kk = s_.bStart[i], k1 = kk + s_.bCount[i]; kk < k1 && !boundary; ++kk) {
            const uint32_t j = s_.bJ[kk];
            if (!(j & kBondBroken) && blockOf_[j] != self) boundary = true;
        }
        isBoundary_[i] = boundary ? 1 : 0;
        if (boundary) b.boundary.push_back(i);
        else { b.interiorMoment += r * float(m); b.interiorMass += m; }
    }
    b.L = L;
    std::memcpy(b.Ibody, I, sizeof I);
    if (!invert3(b.Ibody, b.IbodyInv)) std::memset(b.IbodyInv, 0, sizeof b.IbodyInv);
    b.rigid = true;
    b.quietSteps = 0;
}

void Simulation::integrateBlocks(float dt, float kick) {
    const float strainLimit = std::max(1e-7f, set_.optimizeStrain);
    const bool gravityOn = set_.gravity;
    const float relockSpeed2 = std::pow(0.01f * set_.wakeSpeed, 2.f);
    const bool relockTick = (steps_ % 32) == 0;
    std::atomic<size_t> rigidCount{0};
    parallelChunks((int)blocks_.size(), 32, [&](int bb, int be, int t) {
        ThreadAcc& acc = acc_[t];
        size_t localRigid = 0;
        for (int bi = bb; bi < be; ++bi) {
            Block& b = blocks_[bi];
            if (!b.rigid) {
                // Re-form once the region is undamaged and moving almost rigidly again.
                if (!relockTick) continue;
                bool ok = true;
                Vec3 P(0, 0, 0);
                double M = 0;
                for (uint32_t i : b.members) {
                    if ((s_.flags[i] & PF_DEAD) || s_.intact[i] != s_.bCount[i] || s_.melt[i] >= 1.f) { ok = false; break; }
                    P += s_.vel[i] * s_.mass[i];
                    M += s_.mass[i];
                }
                if (!ok || M <= 0) { b.quietSteps = 0; continue; }
                const Vec3 Vm = P / float(M);
                for (uint32_t i : b.members)
                    if (length2(s_.vel[i] - Vm) > relockSpeed2) { ok = false; break; }
                if (ok && ++b.quietSteps >= 4) lockBlock(b);
                else if (!ok) b.quietSteps = 0;
                continue;
            }
            // Dissolve when an outgoing bond strains past the limit or anything in it fails.
            bool unlock = false;
            Vec3 F(0, 0, 0), T(0, 0, 0);
            for (uint32_t i : b.boundary) {
                if ((s_.flags[i] & PF_DEAD) || s_.melt[i] >= 1.f) { unlock = true; break; }
                F += s_.force[i];
                T += cross(s_.pos[i] - b.X, s_.force[i]);
                for (uint32_t k = s_.bStart[i], k1 = k + s_.bCount[i]; k < k1; ++k) {
                    const uint32_t jb = s_.bJ[k];
                    const uint32_t j = jb & kBondIndexMask;
                    if (jb & kBondBroken) {
                        if (blockOf_[j] == bi) { unlock = true; break; } // internal damage
                        continue;
                    }
                    if (blockOf_[j] == bi) continue;
                    const float xi = s_.bXi[k];
                    const float s = (length(s_.pos[j] - s_.pos[i]) - xi) / xi;
                    if (std::fabs(s) > strainLimit) { unlock = true; break; }
                }
                if (unlock) break;
            }
            if (unlock) { b.rigid = false; b.quietSteps = 0; continue; }
            ++localRigid;
            Mat3 R;
            quatToMat(b.q, R);
            if (gravityOn) {
                const Vec3 g(0.f, -kGravity, 0.f);
                F += g * float(b.interiorMass);
                T += cross(R * b.interiorMoment, g);
            }
            if (b.fixed) { b.V = Vec3(); b.L = Vec3(); continue; }
            b.V += F * float(kick / b.mass);
            b.X += b.V * dt;
            b.L += T * kick;
            // omega = R Ibody^-1 R^T L
            const Vec3 Lb = R.transposed() * b.L;
            const Vec3 wb(float(b.IbodyInv[0][0] * Lb.x + b.IbodyInv[0][1] * Lb.y + b.IbodyInv[0][2] * Lb.z),
                          float(b.IbodyInv[1][0] * Lb.x + b.IbodyInv[1][1] * Lb.y + b.IbodyInv[1][2] * Lb.z),
                          float(b.IbodyInv[2][0] * Lb.x + b.IbodyInv[2][1] * Lb.y + b.IbodyInv[2][2] * Lb.z));
            const Vec3 w = R * wb;
            // q += 0.5 * (0, w) * q * dt
            float* q = b.q;
            const float h = 0.5f * dt;
            const float dw = -(w.x * q[1] + w.y * q[2] + w.z * q[3]) * h;
            const float dx = (w.x * q[0] + w.y * q[3] - w.z * q[2]) * h;
            const float dy = (w.y * q[0] + w.z * q[1] - w.x * q[3]) * h;
            const float dz = (w.z * q[0] + w.x * q[2] - w.y * q[1]) * h;
            q[0] += dw; q[1] += dx; q[2] += dy; q[3] += dz;
            const float qn = 1.f / std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
            for (int c = 0; c < 4; ++c) q[c] *= qn;
            quatToMat(b.q, R);
            const float arena2 = arenaRadius_ * arenaRadius_;
            for (size_t k = 0; k < b.members.size(); ++k) {
                const uint32_t i = b.members[k];
                const Vec3 r = R * b.ref[k];
                s_.pos[i] = b.X + r;
                s_.vel[i] = b.V + cross(w, r);
                const float v2 = length2(s_.vel[i]);
                acc.maxV2 = std::max(acc.maxV2, v2);
                acc.ke += 0.5 * s_.mass[i] * v2;
                acc.maxDisp2 = std::max(acc.maxDisp2, length2(s_.pos[i] - gridPos_[i]));
                if (length2(s_.pos[i] - sceneCenter_) > arena2) s_.flags[i] |= PF_DEAD;
            }
        }
        rigidCount += localRigid;
    });
    size_t members = 0;
    for (const Block& b : blocks_) if (b.rigid) members += b.members.size();
    rigidParticles_ = members;
}

} // namespace ap
