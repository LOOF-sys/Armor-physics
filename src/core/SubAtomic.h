#pragma once
#include <memory>
#include <string>

namespace ap {

class Simulation;

// Sub-atomic level: every atom is split into an ion core (nucleus plus frozen
// core electrons) and explicit valence electrons, which are treated as Gaussian
// wave packets (electron force field, eFF). Feasible for up to a few thousand
// particles; quantitatively meaningful for light elements.
class SubAtomicSolver {
public:
    struct Stats {
        double kinetic = 0, potential = 0, total = 0; // J
        int nuclei = 0, electrons = 0, ionized = 0;
        double electronTemperature = 0;              // K
    };

    SubAtomicSolver();
    ~SubAtomicSolver();
    // Converts the atoms already placed in sim.store() (positions, velocities,
    // material per atom) into nuclei + electrons in place.
    bool build(Simulation& sim, std::string& error);
    // Advances one step; returns the time step used (s).
    double step(Simulation& sim);
    // Fills per-particle display channels (store().temp) for rendering.
    void updateDerived(Simulation& sim);
    Stats stats() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace ap
