// Low-level many-body potential engine behind AtomicPotential (Potentials.h).
//
// Works in eV / Angstrom on double-precision positions so it can also be driven
// directly (periodic test cells, finite-difference checks, elastic constants).
// The definitions live in Potentials.cpp.
//
//  * EAM: Zhou, Johnson & Wadley, Phys. Rev. B 69, 144113 (2004), analytic
//    functions with the Zhou alloy mixing rule for unlike pairs
//      phi_ab(r) = 1/2 [ f_b(r)/f_a(r) phi_aa(r) + f_a(r)/f_b(r) phi_bb(r) ].
//    Parameters: LAMMPS tools/eam_database/EAM_code (create.f, revised by
//    L. M. Hale, NIST), identical to the NIST repository's 2018 "ipr2" files.
//  * Tersoff: Tersoff, PRB 37, 6991 (1988) / PRB 39, 5566 (1989) for C, Si and
//    the Si-C cross terms (chi = 0.9776, geometric/arithmetic mixing).
//  * Morse: force-shifted pair for every pair not covered by the above.
#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace ap::pot {

// Zhou-Johnson-Wadley 2004 generalised EAM element (eV, Angstrom).
struct ZhouElement {
    const char* symbol;
    int Z;
    double mass;                      // amu
    double re, fe, rhoe, rhos, alpha, beta, A, B, kappa, lambda;
    double Fn[4];                     // embedding, rho < rhol * rhoe
    double Fm[4];                     // embedding, rhol*rhoe <= rho < rhoh*rhoe (Fm[3] below rhoe)
    double Fm4;                       // cubic coefficient above rhoe
    double eta, Fe;                   // embedding, rho >= rhoh * rhoe
    double beta1, lambda1;            // electron density decay (== beta, lambda for all 2004 elements)
    double rhol, rhoh;
};
const ZhouElement* zhouElements(int& count);
int zhouIndexForZ(int Z);             // -1 when not in the set

// Tersoff element (eV, Angstrom).
struct TersoffElement {
    const char* symbol;
    int Z;
    double A, B, lambda, mu, beta, n, c, d, h, R, S;
};
const TersoffElement& tersoffElement(int i); // 0 = C, 1 = Si
constexpr double kTersoffChiSiC = 0.9776;

enum class Model : uint8_t { Morse = 0, EAM, Tersoff };

struct SpeciesDef {
    Model model = Model::Morse;
    int element = -1;                 // Zhou element index (EAM) or Tersoff element (0 = C, 1 = Si)
};

// Morse pair phi(r) = D[(1 - e^{-a(r - r0)})^2 - 1], force-shifted to zero force and energy at rc.
struct MorseDef {
    double D = 0, a = 0, r0 = 0, rc = 0; // eV, 1/A, A, A
};

class Engine {
public:
    Engine();
    ~Engine();
    // species: interaction types. morse: ns x ns pair parameters, used for every pair
    // that is not EAM-EAM or Tersoff-Tersoff (may be empty if no such pair occurs).
    bool setup(const std::vector<SpeciesDef>& species, const std::vector<MorseDef>& morse, std::string& error);
    double cutoff() const;            // A: largest pair range in use
    double skin() const;
    void setSkin(double skinA);       // neighbour-list skin (A), default 0.5
    void setUseTables(bool on);       // cubic-Hermite tables (default) or direct analytic evaluation
    void invalidate();                // force a neighbour-list rebuild on the next compute

    // nReal real atoms followed by nTotal - nReal periodic images (image k copies owner[k - nReal]).
    // x: 3 * nTotal positions (A). spec: species per atom (nTotal entries). active: nReal flags,
    // 0 = excluded (dead); images follow their owner. f: 3 * nReal forces out (eV/A).
    // atomEnergy (optional, nReal): per-atom energy (eV). Returns the total potential energy (eV).
    double compute(int nReal, int nTotal, const double* x, const int* owner, const int* spec, const uint8_t* active,
                   double* f, double* atomEnergy = nullptr);

    int listRebuilds() const;         // neighbour-list rebuilds so far
    double averageNeighbours() const; // list entries per real atom at the last rebuild

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Analytic Zhou functions (for tests): density f(r), pair phi(r) (unlike pairs via the
// alloy rule) and embedding F(rho), each with its derivative.
double zhouDensity(int element, double r, double& dfdr);
double zhouPair(int a, int b, double r, double& dphidr);
double zhouEmbed(int element, double rho, double& dFdrho);

} // namespace ap::pot

namespace ap {
struct Material;
struct LatticeDef;
// Which many-body potential a material gets (the rule AtomicPotential::build applies):
// metals (category "Metal") whose atomicNumber is in the Zhou set -> EAM; diamond-lattice
// Z = 6 -> Tersoff C; diamond-lattice Z = 14 -> Tersoff Si, or Si-C (sites 0-3 Si, 4-7 C)
// when the mean atomic mass is nearer SiC's 20.05 than Si's 28.09. Materials with a
// custom Morse potential, and everything else, keep the fitted Morse pair.
// siteSpecies[0] applies to lattice sites 0-3, siteSpecies[1] to sites 4-7.
bool manyBodySpecies(const Material& m, pot::SpeciesDef siteSpecies[2]);
// Nearest-neighbour distance (m) at which `lattice` (the material's crystal, as built) is in
// static 0 K equilibrium under the material's many-body potential; 0 when the material uses
// the Morse fallback. Cached per material; for building atoms at zero initial stress.
double manyBodySpacing(const Material& m, const LatticeDef& lattice);
// Stable explicit time step (s) for the material under its many-body potential, with the
// convention of MorseParams::dtStable (0.2 / omega, omega^2 = trace of the on-site force
// constant matrix / atom mass, evaluated at manyBodySpacing), halved for Tersoff materials
// (cutoff-crossing neighbours). 0 for Morse-fallback materials.
double manyBodyStableDt(const Material& m, const LatticeDef& lattice);
} // namespace ap
