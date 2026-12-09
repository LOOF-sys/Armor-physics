// Many-body interatomic potentials for the atomic level (precision level 0):
// embedded-atom method (EAM) for metals and Tersoff bond-order potentials for
// covalent crystals, with the fitted Morse pair potential as the fallback for
// materials neither covers.
#pragma once
#include <memory>
#include <string>

namespace ap {

class Simulation;
struct Material;

class AtomicPotential {
public:
    AtomicPotential();
    ~AtomicPotential();
    // Selects a potential for every material in sim.materials(). Returns false when
    // no material is covered (the Simulation then keeps its Morse-only path).
    bool build(Simulation& sim, std::string& error);
    // Writes the total interatomic force (N) on every non-dead, non-fixed atom into
    // sim.store().force, overwriting it. Uses sim.grid() (cell size >= cutoff()).
    void computeForces(Simulation& sim);
    // Largest interaction range (m) across the potentials in use.
    float cutoff() const;
    // Potential energy of the last computeForces call (J).
    double potentialEnergy() const;
    // Human-readable description of the potential used for a sim material index.
    std::string describe(int simMaterial) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace ap
