#pragma once
#include "Scene.h"
#include <memory>
#include <string>
#include <vector>

namespace ap {

class Simulation;

struct ElectricComponentState {
    float voltage = 0;       // V across the terminals (capacitor: present charge voltage)
    float current = 0;       // A through the component
    float power = 0;         // W delivered into the particle network
    float energy = 0;        // J delivered so far
    float resistance = 0;    // ohm, network resistance between the terminals
    bool on = false;
    int terminalParticlesA = 0, terminalParticlesB = 0;
};

struct ArcSegment { Vec3 a, b; float current; };

// Quasi-static electrical conduction through the particle network: Kirchhoff
// solve over bonds/contacts each step, temperature-dependent resistivity, Joule
// heating, dielectric breakdown arcs and Lorentz (J x B) forces.
class ElectricSolver {
public:
    ElectricSolver();
    ~ElectricSolver();
    // Binds component terminals to particles; call after the particle system is built.
    bool build(const Scene& scene, Simulation& sim, std::string& error);
    // Adds Joule heat (J) into sim.store().heat and Lorentz forces (N) into
    // sim.store().force for the coming step of length dt.
    void step(Simulation& sim, float dt);
    bool active() const;
    const std::vector<ElectricComponentState>& components() const;
    const std::vector<ArcSegment>& arcs() const;
    double totalJouleEnergy() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace ap
