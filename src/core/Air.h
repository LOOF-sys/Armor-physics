// Air: a compressible-gas (Euler) solver on a uniform grid around the scene,
// two-way coupled to the particles. Gives aerodynamic drag, blast waves from
// detonations, and gas loading on structures.
//
// Scheme: dimensionally split MUSCL-Hancock + HLLC (Einfeldt wave speeds), first-order
// fallback and floors for positivity; air is an ideal gas (gamma 1.4), detonation
// products follow the TNT JWL EOS, mixed through a products mass-fraction tracer.
// Solids are staircase moving walls: a cell whose centre lies in a particle's (stretch-
// aware) cube is solid, and a face whose centre-to-centre segment crosses a particle cube
// is a wall, so a casing one particle thick still confines its gas. Wall faces get an
// exact moving-piston pressure; the gauge pressure times the face area goes to the exposed
// particles behind the face, the same momentum leaves the gas. Sub-cell fragments get a
// point-particle drag + pressure-gradient force. The gas is sub-cycled: it advances in
// one go (CFL sub-stepped) whenever the accumulated particle steps reach its stable step,
// and the resulting impulses are delivered to the particles as constant forces over the
// next interval with an exact momentum / energy ledger. See AirGrid.h for the gas core.
#pragma once
#include "MathUtil.h"
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace ap {

class Simulation;
struct Scene;
class GasGrid;

class AirSolver {
public:
    AirSolver();
    ~AirSolver();
    // Allocates the grid around the particle bounds (plus scene.air.padding) and
    // marks solid-occupied cells. Called after the particles and bonds exist.
    bool build(const Scene& scene, Simulation& sim, std::string& error);
    bool active() const;
    // Largest time step the gas update tolerates right now (s).
    float maxStableDt() const;
    // Advances the gas by dt and adds gas forces (N) to sim.store().force and any
    // heating (J) to sim.store().heat. Called after the particle force pass.
    void step(Simulation& sim, float dt);
    // Releases the chemical energy of the explosive particles of the projectile
    // (flag PF_EXPLOSIVE, material gurneyEnergy / detonation data) into the gas as
    // high-pressure detonation products; replaces the Gurney shortcut when air is on.
    // Programmed burn from the fuze (nose-most explosive particle of a projectile, else the
    // charge centroid) at the TNT detonation velocity; explosive particles become PF_DEAD
    // (keeping PF_EXPLOSIVE) as the front reaches them and their mass, momentum and chemical
    // energy (JWL E0, scaled by gurneyEnergy for non-TNT fillers) go into the gas as products
    // at the constant-volume state. With no projectile explosive, every explosive particle burns.
    // Gas-to-solid heating is not modelled (store().heat is left untouched).
    void detonate(Simulation& sim);

    // Display: a mid-plane slice (pressure in Pa) of the grid, row-major nx*nz at y = sliceY.
    // pressure[k * nx + i]; solid / ground cells hold -1.
    struct Slice {
        int nx = 0, nz = 0;
        Vec3 origin{0, 0, 0};
        float cell = 0;
        std::vector<float> pressure;
    };
    Slice slice(float worldY) const;
    // Diagnostics
    double gasEnergy() const;       // J, internal + kinetic energy of the gas
    float peakOverpressure() const; // Pa above ambient, max over the grid this step

    // ---- read-only diagnostics ----
    struct Stats {
        int nx = 0, ny = 0, nz = 0;
        float cell = 0;
        Vec3 origin{0, 0, 0};
        uint64_t updates = 0, substeps = 0;     // gas updates / CFL sub-steps so far
        double gasMs = 0, couplingMs = 0;       // cumulative wall time: gas sweeps, rasterise + exchange
        double stepMs = 0;                      // cumulative wall time inside AirSolver::step (all of the above + delivery)
        float dtGas = 0;                        // current stable gas step (s)
        float lastInterval = 0;                 // length of the last gas update (s)
        size_t solidCells = 0, receivers = 0, pointCoupled = 0, burned = 0, pendingBurn = 0;
        // gas totals (all cells, including gas trapped inside solids)
        double mass = 0, momentum[3] = {0, 0, 0}, energy = 0, productsMass = 0;
        // ledger (cumulative)
        double released = 0;                    // chemical energy deposited (J)
        double depositMass = 0, depositMom[3] = {0, 0, 0}, depositKE = 0; // explosive particle state handed to the gas
        double outMass = 0, outMom[3] = {0, 0, 0}, outEnergy = 0;        // through the domain boundary
        double impulseToParticles[3] = {0, 0, 0}, workToParticles = 0;   // delivered to dynamic particles
        double pendingImpulse[3] = {0, 0, 0}, pendingWork = 0;           // computed, not yet delivered
        double impulseToImmovable[3] = {0, 0, 0};                         // fixed / sleeping particles, ground
        double unassignedMom[3] = {0, 0, 0}, unassignedEnergy = 0;       // ambient-pressure part on walls (sums to ~0 on closed bodies)
        double outsideMom[3] = {0, 0, 0}, outsideEnergy = 0;             // drag on particles outside the grid (ambient air)
        double energyReturned = 0, energyUnreturned = 0;                  // work-ledger residuals returned to / not absorbed by the gas
        double floorMass = 0, floorEnergy = 0;                            // positivity floors
        float peakOverpressure = 0;
    };
    const Stats& stats() const;
    // Gas state at a world point (nearest cell). Returns false outside the grid or in a solid.
    bool probe(const Vec3& p, float& pressure, float& density, Vec3& velocity, float& productsFraction) const;
    float probePressure(const Vec3& p) const;  // Pa (absolute), -1 outside / in a solid
    // Cumulative air impulse delivered to each particle (N s), indexed like sim.store().
    const std::vector<Vec3>& particleImpulse() const;
    const GasGrid* grid() const;               // read-only access to the gas core

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace ap
