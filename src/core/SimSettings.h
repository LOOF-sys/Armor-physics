#pragma once
#include "MathUtil.h"

namespace ap {

enum class TestMode : int {
    Projectile = 0, // structures stay asleep (static) until disturbed by the projectile
    Structure = 1,  // everything simulated from t = 0, including gravity loading
};

// Precision level: 0 = atomic (molecular dynamics, one particle per atom),
// -1 = sub-atomic (nuclei + electrons), n > 0 = coarse-grained particles with
// spacing 2^n x 0.25 nm (each particle stands in for ~8^n atoms).
constexpr int kSubAtomicLevel = -1;
constexpr int kAtomicLevel = 0;
constexpr int kMaxLevel = 34;
constexpr double kLevelBaseSpacing = 2.5e-10; // m

struct SimSettings {
    int level = 24;
    double particleBudget = 300000;
    // World mode = Structure (everything live) + per-object "rigid until hit".
    // Projectile = legacy: every non-projectile part sleeps until disturbed.
    TestMode mode = TestMode::Structure;
    bool autoOptimize = false;       // rigid-block coarsening of quiet regions (see Simulation)
    float optimizeStrain = 2e-4f;    // block stays rigid while its boundary strain is below this
    int optimizeBlock = 4;           // block edge in particles (4 -> 64-particle blocks)

    float courant = 0.2f;            // time step = courant * spacing / wave speed
    float maxStepTravel = 0.08f;     // max distance (fraction of spacing) a particle moves per step
    float contactCourant = 0.5f;     // dt <= contactCourant / omega_contact (explicit limit is 2)
    float ambientTemp = kRoomTemp;
    bool gravity = true;
    bool groundPlane = true;
    float groundFriction = 0.5f;

    float bondDamping = 0.03f;       // fraction of critical damping on bonds (lattice ringing)
    float contactDamping = 0.05f;    // fraction of critical damping on contacts
    float shockViscosity = 0.15f;    // quadratic artificial viscosity (shock capturing)
    // Multiplier on non-bonded repulsion. 0.5 (contact springs ~1.5 K h) conserves energy
    // within ~1% in long-rod impacts; 1.0 measurably injects energy into the eroding rod.
    float contactStiffness = 0.5f;
    float taylorQuinney = 0.9f;      // fraction of plastic work converted to heat
    // Advanced material models: Johnson-Cook damage (metals), JH-2 (ceramics), RHT (concrete),
    // Mie-Grueneisen cold curves, finite-strain volume ratio J = (1 + theta/3)^3 in the EOS.
    // Off = the original failure-strain / Murnaghan model. On by default (user choice, 2026-11-05).
    bool advancedMaterials = true;
    bool heatConduction = true;
    bool surfaceCooling = true;
    float convectionCoeff = 15.f;    // W/(m^2 K)

    // Projectile mode: a sleeping particle wakes when contacted or when a bonded
    // neighbour moves faster than this (m/s). Sleeping particles act as rigid.
    float wakeSpeed = 2.0f;
    bool allowResleep = true;

    // Structure mode: damped settling under gravity before the test starts.
    bool settleFirst = false;
    float settleDamping = 0.5f;      // global velocity damping rate (1/fundamental period)

    int threads = 0;                 // 0 = all hardware threads
};

} // namespace ap
