#pragma once
#include "Air.h"
#include "Electric.h"
#include "HashGrid.h"
#include "Potentials.h"
#include "Lattice.h"
#include "Materials.h"
#include "MathUtil.h"
#include "Scene.h"
#include "SimSettings.h"
#include "SubAtomic.h"
#include <atomic>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace ap {

enum ParticleFlag : uint8_t {
    PF_FIXED = 1 << 0,       // never moves (anchors, crop boundary)
    PF_PROJECTILE = 1 << 1,
    PF_NOBOND = 1 << 2,      // granular / loose / molten-at-start: contact forces only
    PF_DEAD = 1 << 3,        // removed (demolished, unstable or left the arena)
    PF_EXPLOSIVE = 1 << 4,   // HE filler awaiting detonation
    PF_ELECTRON = 1 << 5,    // sub-atomic: explicit electron
    PF_TERMINAL = 1 << 6,    // bound to an electrical terminal
    PF_SPINUP = 1 << 7,      // sub-atomic: electron spin up
};

constexpr uint32_t kBondBroken = 0x80000000u;
constexpr uint32_t kBondIndexMask = 0x7FFFFFFFu;

// Structure-of-arrays particle state shared with the optional solvers.
struct ParticleStore {
    std::vector<Vec3> pos, vel, force;
    std::vector<float> mass;      // kg (coarse particle = all the atoms it stands for)
    std::vector<float> vol;       // m^3 represented volume
    std::vector<float> radius;    // m, display / contact radius
    std::vector<float> temp;      // K
    std::vector<float> melt;      // phase: 0..1 melted fraction, 1..2 vaporised fraction (+1)
    std::vector<float> epsP;      // equivalent plastic strain
    std::vector<float> rate;      // plastic strain rate (1/s, smoothed)
    std::vector<float> theta;     // dilatation (volumetric strain)
    std::vector<float> mw;        // peridynamic weighted volume (m^5)
    std::vector<float> tRef;      // stress-free reference temperature
    std::vector<float> heat;      // J accumulated this step (applied at integration)
    std::vector<float> charge;    // C (sub-atomic)
    std::vector<float> potential; // V (electric)
    std::vector<float> currentDensity; // A/m^2 magnitude (electric, display)
    std::vector<uint16_t> mat;    // index into Simulation::materials()
    std::vector<uint16_t> group;  // bonding group
    std::vector<uint16_t> part;   // source part (projectile parts are numbered after scene parts)
    std::vector<uint8_t> flags;
    std::vector<uint8_t> awake;   // integrated this step
    std::vector<uint8_t> contact; // searches for contacts (surface / damaged / loose)
    std::vector<uint8_t> intact;  // intact bond count
    std::vector<uint8_t> bulkBonds; // bond count of an interior particle of its lattice
    std::vector<uint8_t> quiet;   // consecutive slow steps (re-sleep counter)
    std::vector<uint8_t> coord0;  // atomic: initial coordination
    std::vector<uint8_t> site;    // lattice basis index the particle was built on (sublattice; 0 for meshes)
    std::vector<float> damage;    // continuum damage D in [0,1] (Johnson-Cook / JH-2 / RHT; advanced materials)
    // Bonds (both directions stored; CSR by particle)
    std::vector<uint32_t> bStart;
    std::vector<uint8_t> bCount;
    std::vector<uint32_t> bJ;     // neighbour | kBondBroken
    std::vector<uint32_t> bTwin;  // index of the reverse bond
    std::vector<float> bXi;       // reference length (m)
    std::vector<float> bEdp;      // deviatoric plastic extension (m)
    std::vector<float> bT;        // scalar force state this step (N/m^6)

    size_t size() const { return pos.size(); }
    void resize(size_t n);
};

struct ShotInfo {
    bool valid = false, hit = false;
    Vec3 dir{0, 0, 1}, aim{0, 0, 0}, entry{0, 0, 0}, targetCenter{0, 0, 0};
    float sEntry = 0, sExit = 0;        // along dir from aim
    float losThickness = 0;             // m, material along the shot line
    int firstMaterial = -1;             // sim material index
    float projectileMass = 0, projectileLength = 0, velocity = 0;
};

struct SimStats {
    double time = 0, dt = 0;
    uint64_t steps = 0;
    size_t particles = 0, awake = 0, dead = 0, molten = 0, projectileParticles = 0;
    size_t bonds = 0, brokenBonds = 0;
    float maxTemp = 0, maxTempProjectile = 0, maxTempTarget = 0;
    float penetration = 0;              // m beyond the entry point (projectile nose)
    float projectileVelocity = 0;       // m/s along the shot line (intact core)
    float projectileMassFraction = 1;   // intact projectile mass / initial
    bool perforated = false;
    size_t behindArmorDebris = 0;
    double kineticEnergy = 0, heatEnergy = 0, projectileKE = 0; // J
    bool detonated = false;
    bool settling = false;
    double stepMs = 0;
    // Energy budget (J): where the kinetic energy went.
    double elasticEnergy = 0;
    double plasticHeat = 0, viscousHeat = 0, contactHeat = 0, frictionHeat = 0, conductionNet = 0, thermalWork = 0,
           radiated = 0;
    double initialEnergy = 0;
    double bondRelease = 0;          // elastic energy released (+) / absorbed (-) by failing bonds
    double heatDebt = 0;             // energy corrections not yet repaid from dissipative heating
    double escapedEnergy = 0;        // kinetic + thermal energy of particles removed (left the arena, demolished)
    double coldWork = 0;             // plastic work stored as dislocation energy (1 - Taylor-Quinney), J
    double chemicalReleased = 0;     // explosive energy released so far (Gurney kick or JWL products), J
    double gasEnergyChange = 0;      // air: change of the gas energy since the start, J
    double gasOutflow = 0;           // air: energy carried out of the grid / to ambient air outside it, J
    double phaseMs[8] = {};          // cumulative wall ms: lists, A, B, C, D, blocks, grid, electric
    size_t reactiveCharges = 0, chargesInitiated = 0; // reactive armour (target explosive charges)
};

// A reactive (shock-initiated) charge: one connected explosive region of a target part whose
// material has a shock-initiation threshold (ERA explosive layers). See Simulation::planCharge.
struct ReactiveCharge {
    int part = -1;                   // source part
    std::vector<uint32_t> members;   // explosive particles
    double mass = 0;                 // kg of explosive (at build)
    Vec3 centroid{0, 0, 0};
    bool initiated = false;
    double tInit = -1;               // s
    Vec3 initPoint{0, 0, 0};
    float peakPressure = 0;          // Pa, highest pressure seen in the charge before initiation
    float peakFluence = 0;           // J/m^2, highest Walker-Wasley fluence of one particle
    // Gurney sandwich summary (whole footprint) planned at initiation
    Vec3 normal{0, 0, 0};            // layer normal; the M (front) plate lies on +normal
    double massC = 0, massM = 0, massN = 0; // kg: charge, plate on +normal, plate on -normal
    float vM = 0, vN = 0;            // m/s, asymmetric-sandwich Gurney velocities from the totals
    float scale = 1;                 // energy normalisation applied to the planned kicks
    float sweepTime = 0;             // s, detonation front from the initiation point to the far edge
    size_t plateParticles = 0;
    double released = 0;             // J booked so far
};

struct HistoryPoint {
    float timeUs, depthMm, projVel, maxTemp, massFrac, heatKJ, keKJ;
};

struct BuildReport {
    size_t particles = 0, bonds = 0;
    double spacing = 0, particleMass = 0, atomsPerParticle = 0;
    double buildSeconds = 0;
    std::string summary;
};

struct LevelEstimate {
    double particles = 0;
    double memoryMB = 0;
    double spacing = 0;           // m (atomic: largest atomic spacing)
    double atomsPerParticle = 1;
};

// Tabulated compression curve p(J), J = V/V0 < 1, with its exact energy integral
// (per reference volume, E(1) = 0) so forces stay the gradient of the stored energy.
// Built from a Mie-Grueneisen Hugoniot (cold curve) or a JH-2 polynomial EOS.
struct EosTable {
    float Jlo = 0.4f, dJ = 0.f, inv = 0.f;
    int n = 0;
    std::vector<float> p, K;   // Cauchy pressure (Pa) and bulk modulus -J dp/dJ at the nodes
    std::vector<double> E;     // J/m^3 of reference volume
    float slopeLo = 0.f;       // -dp/dJ used below Jlo (linear extrapolation)
    void eval(float J, float& P, float& Kt) const;
    double energy(float J) const;
};

class Simulation {
public:
    Simulation();
    ~Simulation();

    // ---- precision ladder ----
    static double levelSpacing(int level);                 // m (0 for atomic / sub-atomic)
    static std::string levelName(int level);
    static LevelEstimate estimate(const Scene& scene, const MaterialDB& db, int level);
    static int autoLevel(const Scene& scene, const MaterialDB& db, double budget);

    // ---- lifecycle ----
    bool build(const Scene& scene, const MaterialDB& db, const SimSettings& settings, std::string& error,
               std::atomic<float>* progress = nullptr);
    void step();                     // one time step of the active model
    void setThermalFastForward(bool on);
    bool thermalFastForward() const { return thermalMode_; }

    // ---- interactive tools ----
    // Removes all particles inside an oriented box (centre, half extents, rotation).
    size_t demolishBox(const Vec3& center, const Vec3& halfExtents, const Mat3& rotation);
    // Sets particles inside the box to a temperature (applies latent heat accounting).
    size_t heatBox(const Vec3& center, const Vec3& halfExtents, const Mat3& rotation, float temperature);
    // Wakes every particle (projectile mode -> full structural response from now on).
    void wakeAll();
    // Detonates the explosive now (HE shells normally fuze on impact; free charges need this).
    // Reactive armour charges are independent of this and of the projectile fuze.
    void detonateNow() { if (!detonated_) detonate(); }
    // Reactive armour: target explosive regions with a shock-initiation threshold.
    const std::vector<ReactiveCharge>& reactiveCharges() const { return charges_; }
    int reactiveChargeOf(size_t i) const { return i < chargeOf_.size() ? chargeOf_[i] : -1; }
    // Initiates charge c now at `particle` (one of its members; -1 = nearest its centroid).
    bool initiateCharge(int c, int particle = -1);
    // Mean current velocity of an initiated charge's driven plates along +normal (front) / -normal (rear).
    bool chargePlateVelocity(int c, float& vFront, float& vRear) const;
    // Walker-Wasley fluence accumulated by a particle (J/m^2; 0 if not part of a charge).
    float shockFluence(size_t i) const { return i < wwFluence_.size() ? wwFluence_[i] : 0.f; }

    // ---- state ----
    ParticleStore& store() { return s_; }
    const ParticleStore& store() const { return s_; }
    const std::vector<Material>& materials() const { return mats_; }
    SimSettings& settings() { return set_; }
    const SimSettings& settings() const { return set_; }
    const SimStats& stats() const { return stats_; }
    const std::vector<HistoryPoint>& history() const { return history_; }
    const ShotInfo& shot() const { return shot_; }
    const BuildReport& report() const { return report_; }
    void computeStats();             // refreshes stats_ (call once per frame)
    void recordHistory();
    int level() const { return set_.level; }
    bool atomic() const { return set_.level == kAtomicLevel; }
    bool subAtomic() const { return set_.level == kSubAtomicLevel; }
    float spacing() const { return h_; }
    double time() const { return time_; }
    Vec3 boundsMin() const { return bmin_; }
    Vec3 boundsMax() const { return bmax_; }
    float groundY() const { return groundY_; }
    ElectricSolver* electric() { return electric_.get(); }
    const ElectricSolver* electric() const { return electric_.get(); }
    AirSolver* air() { return air_.get(); }
    const AirSolver* air() const { return air_.get(); }
    AtomicPotential* atomicPotential() { return atomPot_.get(); }
    bool groundOn() const { return groundOn_; }
    SubAtomicSolver* subAtomicSolver() { return sub_.get(); }
    size_t partCount() const { return partNames_.size(); }
    const std::string& partName(size_t i) const { return partNames_[i]; }
    const HashGrid& grid() const { return grid_; }
    float autoStopTime() const { return autoStop_; }

    // Per-material constants used in the inner loops (internal).
    struct MatConst {
        float rho, K, G, A, B, n, C, m, pressHard, maxStrength, tensile, failStrain, friction;
        float Tm, Lf, Tb, Lv, cp, k, alpha, emiss, Kp, gurney;
        float detV, detQ;          // detonation velocity (m/s), heat of detonation (J/kg; 0 = unset)
        float wwP, wwE, wwD;       // shock initiation: threshold pressure (Pa), critical fluence (J/m^2; 0 = off),
                                   // critical diameter of the loaded region (m; 0 = per particle)
        float hugC0, hugS;         // unreacted Hugoniot Us = C0 + S up (for the fluence integral)
        bool brittle, granular;
        float sCrit, spallTheta;
        // advanced material models (SimSettings::advancedMaterials)
        bool adv;                  // finite-strain EOS + damage models active for this material
        int dmg;                   // 0 failure strain, 1 Johnson-Cook, 2 JH-2, 3 RHT
        float jc[5];               // Johnson-Cook D1..D5
        float sA, sN, sB, sM, sC, sRate, sFmax; // JH-2 / RHT strength surfaces (normalised)
        float sSig, sP, sT;        // normalising stress, pressure (Pa) and T* = T / sP
        float cD1, cD2, cEf;       // JH-2 / RHT damage
        float erosion;             // plastic strain at which bonds erode (1e30 = never)
        const EosTable* tab;       // compression curve (Mie-Grueneisen or polynomial), null = Murnaghan
    };
    struct PairPot { float D, a, r0, rc2, dphiC, rc, phiC; }; // phiC = phi(rc) (force-shifted energy)
    const std::vector<MatConst>& matConsts() const { return mc_; }
    // Atomic level: fitted Morse parameters (fallback potential) per sim material / material pair.
    const std::vector<MorseParams>& morseParams() const { return pots_; }
    const PairPot& morsePair(int a, int b) const { return pairs_[size_t(a) * mats_.size() + b]; }

private:
    bool buildParticles(const Scene& scene, const MaterialDB& db, std::string& error, std::atomic<float>* progress);
    void buildBonds();
    void initDerived();
    void configureAdvancedMaterials(); // fills the advanced fields of mc_ (damage models, EOS tables)
    float chooseDt();
    void stepContinuum();
    void stepAtomic();
    void stepThermal();
    void detonate();
    // ---- reactive armour ----
    void buildCharges();             // finds the reactive charges (after bonds / derived constants)
    void checkChargeInitiation(float dt); // after pass B: Walker-Wasley integral, initiates charges past E_c
    void planCharge(int c, uint32_t initParticle); // Gurney sandwich + detonation sweep schedule
    void applyChargeKicks();         // applies the scheduled kicks whose detonation time has come
    double particleEnergy(size_t i) const; // kinetic + thermal (J) for the chemical-energy booking
    double bondContactEnergy(uint32_t i, bool planning) const;
    double applyHeat(size_t i, float joules); // returns the part of a debit that could not be applied (J)
    bool shouldBreak(uint32_t i, uint32_t j, float stretch) const;
    float thetaMech(uint32_t i) const;
    bool hasIntactBond(uint32_t i, uint32_t j) const;
    void computeAtomicTemperatures();

    SimSettings set_;
    ParticleStore s_;
    std::vector<Material> mats_;
    std::vector<MatConst> mc_;
    std::vector<std::unique_ptr<EosTable>> eosTables_; // owned by the sim, referenced from mc_
    std::vector<MorseParams> pots_;  // atomic: per sim material
    std::vector<PairPot> pairs_;     // atomic: nm x nm
    std::vector<float> dampC_;       // per particle critical-damping base (N s/m)
    std::vector<Vec3> gridPos_;      // positions at last grid build
    std::vector<uint8_t> wake_, halo_;
    std::vector<uint32_t> awakeList_, haloList_;
    std::vector<Vec3> tmpV_;
    std::vector<float> tmpF_;
    std::vector<float> tau_;         // current shear yield strength per particle (Pa)
    std::vector<uint8_t> sleepy_;    // belongs to a rigid-until-hit object (may fall asleep again)
    std::vector<int16_t> driveOf_;   // vehicle drive index or -1
    std::vector<uint8_t> touch_;     // touching another body this step (traction patch)
    bool anySleep_ = false;
    struct Drive {
        Vec3 velocity{0, 0, 0};
        float traction = 0.8f;
        std::vector<uint32_t> members;
        double mass = 0;
    };
    std::vector<Drive> drives_;

    // ---- auto-optimizer: quiet regions move as rigid blocks ----
    struct Block {
        std::vector<uint32_t> members;
        std::vector<Vec3> ref;            // member offsets from the COM in the block frame
        std::vector<uint32_t> boundary;   // members with bonds leaving the block or touching other bodies
        double mass = 0;
        double Ibody[3][3] = {};          // inertia about the COM (block frame)
        double IbodyInv[3][3] = {};
        Vec3 interiorMoment{0, 0, 0};     // sum over interior members of m * ref (gravity torque)
        double interiorMass = 0;
        Vec3 X{0, 0, 0}, V{0, 0, 0}, L{0, 0, 0};
        float q[4] = {1, 0, 0, 0};        // orientation quaternion (w, x, y, z)
        bool rigid = false, fixed = false;
        int quietSteps = 0;
    };
    std::vector<Block> blocks_;
    std::vector<int32_t> blockOf_;        // block index or -1
    std::vector<uint8_t> isBoundary_;     // boundary member of its block
    size_t rigidParticles_ = 0;
    void buildBlocks();
    void lockBlock(Block& b);
    void integrateBlocks(float dt, float kick);
public:
    size_t rigidBlockCount() const;
    size_t rigidParticleCount() const { return rigidParticles_; }
private:
    std::vector<float> thermPrev_;   // thermal dilatation at the previous step (energy-consistent expansion)
    std::vector<float> snapTh_, snapEp_, snapD_; // pass-A snapshot (mech. dilatation, plastic strain, damage) for shouldBreak
    double settleEnergyRef_ = 0;
    std::vector<std::string> partNames_;
    HashGrid grid_;
    bool gridDirty_ = true;
    float gridCell_ = 0, skin_ = 0;
    float h_ = 0;                    // particle spacing (continuum) / largest atomic spacing
    float maxV2_ = 0, maxC2_ = 0;
    double time_ = 0;
    uint64_t steps_ = 0;
    float dtLast_ = 0;
    bool thermalMode_ = false;
    bool settling_ = false;
    double settleStart_ = 0;
    double initialKE_ = 0;
    float groundY_ = 0;
    bool groundOn_ = false;
    Vec3 bmin_, bmax_, sceneCenter_;
    float arenaRadius_ = 1;
    ShotInfo shot_;
    SimStats stats_;
    BuildReport report_;
    std::vector<HistoryPoint> history_;
    double lastHistoryTime_ = -1;
    float autoStop_ = 0;
    // projectile bookkeeping
    float projMass0_ = 0;
    // Armour "columns" along the shot direction (built once): for each cell of the plane
    // perpendicular to the shot, the front and rear depth of target material. A projectile
    // fragment counts as having perforated only if it is behind the armour in its own column
    // (a ricochet sliding off the edge of a sloped plate does not), and penetration is
    // measured from the armour face in the fragment's column.
    std::unordered_map<int64_t, std::pair<float, float>> cols_;
    Vec3 colU_{1, 0, 0}, colV_{0, 1, 0};
    float colCell_ = 0.f;
    bool perforated_ = false;
    double chemReleased_ = 0;        // Gurney-path chemical energy actually released (J)
    // reactive armour
    std::vector<ReactiveCharge> charges_;
    std::vector<int32_t> chargeOf_;  // per particle: reactive charge index or -1 (empty if none)
    std::vector<float> wwFluence_;   // per particle Walker-Wasley fluence (J/m^2)
    std::vector<float> wwPeak_;      // per particle peak pressure before initiation (Pa)
    std::vector<float> wwP_;         // per particle pressure of the current step (Pa, >= 0)
    std::vector<uint32_t> wwStamp_;  // step at which wwP_ was written
    std::vector<std::vector<Vec3>> chargeRef_; // per charge: reference member positions (disc average; empty = off)
    std::vector<HashGrid> chargeGrid_;
    struct ChargeKick { float t; uint32_t i; Vec3 dv; uint8_t product; };
    std::vector<std::vector<ChargeKick>> chargePlan_; // per charge, sorted by time (t relative to tInit)
    std::vector<size_t> chargeNext_; // per charge: next kick to apply
    std::atomic<bool> chargeTrip_{false};
    double airE0_ = 0;               // gas energy right after the air grid was built (J)
    double atomPE0_ = 0;             // atomic levels: potential energy at the first step (J)
    bool atomPE0Set_ = false;
    int64_t colKey(const Vec3& r) const {
        const int64_t a = (int64_t)std::floor(dot(r, colU_) / colCell_), b = (int64_t)std::floor(dot(r, colV_) / colCell_);
        return (a << 32) ^ (b & 0xffffffffLL);
    }
    double firstContactTime_ = -1;
    std::atomic<bool> contactFlag_{false};
    bool hasExplosive_ = false, detonated_ = false;
    float fuseDelay_ = 0;
    std::unique_ptr<ElectricSolver> electric_;
    std::unique_ptr<SubAtomicSolver> sub_;
    std::unique_ptr<AirSolver> air_;
    std::unique_ptr<AtomicPotential> atomPot_;
    struct alignas(64) ThreadAcc {
        float maxV2 = 0, maxC2 = 0, maxDisp2 = 0, maxW2 = 0;
        double ke = 0;
        double ePlastic = 0, eBondVisc = 0, eContact = 0, eFriction = 0, eCond = 0, eThermal = 0, eCool = 0;
        double eRelease = 0;          // elastic energy released to heat when bonds fail
        double eColdWork = 0;         // plastic work stored in the microstructure (1 - Taylor-Quinney)
        double eElastic = 0;
        double debt = 0, paid = 0, posHeat = 0; // energy-debt bookkeeping (see applyHeat)
    };
    // Energy corrections a particle cannot pay from its own heat (it would cool below its
    // starting temperature) are pooled and repaid by trimming dissipative heating elsewhere.
    double heatDebt_ = 0;
    float heatScale_ = 1.f;
    double prof_[8] = {};            // cumulative ms per step phase (see SimStats::phaseMs)
    double ledger_[9] = {};          // cumulative J: plastic, bond visc, contact, friction, conduction, thermal, cooling, bond release, cold work
    double elastic_ = 0;             // stored elastic energy at the last step (J)
    float maxW2_ = 0;                // max (contact stiffness / mass): explicit stability of contacts
    std::vector<ThreadAcc> acc_;
};

} // namespace ap
