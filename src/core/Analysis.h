#pragma once
#include "Lattice.h"
#include "Materials.h"
#include <string>

namespace ap {

// Tate-Alekseevskii eroding-rod model (with a rigid-body branch) for a
// semi-infinite target. Used as an independent sanity check on the simulation.
struct PenetrationEstimate {
    bool valid = false;
    double depth = 0;          // m
    double hydrodynamic = 0;   // m, L * sqrt(rho_p / rho_t)
    double targetResistance = 0, penetratorStrength = 0; // Pa
    bool rigid = false;
};
PenetrationEstimate estimatePenetration(const Material& penetrator, const Material& target, double velocity,
                                        double length);

// Cauchy-Born homogenisation: derive the continuum properties of a crystal from
// its atomic structure (lattice + interatomic potential + atomic mass). Coarse
// particles then carry these properties, so an upscaled block behaves like the
// aggregate of its atoms.
struct HomogenizedProps {
    bool ok = false;
    double rnn = 0;            // nearest-neighbour distance (m)
    double density = 0;        // kg/m^3
    double cohesiveEV = 0;     // eV/atom
    double C[6][6] = {};       // elastic stiffness (Voigt notation), Pa (unrelaxed)
    double bulk = 0, shear = 0, youngs = 0, poisson = 0; // Voigt averages, Pa
    double kPrime = 0;         // dK/dP
    double idealTensile = 0;   // Pa, peak stress under uniaxial [100] strain
    double idealStrain = 0;    // strain at that peak
    double specificHeat = 0;   // J/(kg K), Dulong-Petit
    double debyeTemp = 0;      // K
    double meltEstimate = 0;   // K, from cohesive energy (Ecoh ~ 29 kB Tm)
    double thermalExpansion = 0; // 1/K, Gruneisen (Slater gamma)
    double atomsPerM3 = 0;
    std::string note;
};
HomogenizedProps homogenize(const Material& m, const LatticeDef& lattice);
// Copies density, moduli, K', cohesive energy, heat capacity, melt point and
// thermal expansion into the material (strength and failure stay user-defined:
// real crystals yield far below the ideal strength because of defects).
void applyHomogenized(Material& m, const HomogenizedProps& h);

} // namespace ap
