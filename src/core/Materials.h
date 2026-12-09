#pragma once
#include "MathUtil.h"
#include <string>
#include <vector>

namespace ap {

// Crystal / packing arrangement of particles. At the atomic level this is the
// real crystal lattice; at coarser levels it is the packing of the
// coarse-grained particles (each one standing in for a block of atoms).
enum class LatticeKind : int { Auto = 0, SC, BCC, FCC, HCP, Diamond, Custom, Count };
const char* latticeName(LatticeKind k);

struct Material {
    std::string name;
    std::string category;            // Metal, Ceramic, Geomaterial, Composite, Fluid, Granular, Explosive
    std::string notes;

    // --- elasticity / equation of state ---
    float density = 7850.f;          // kg/m^3
    float bulkModulus = 160e9f;      // Pa
    float shearModulus = 80e9f;      // Pa
    float eosKPrime = 5.f;           // Murnaghan pressure derivative of K (shock stiffening)

    // --- strength: Johnson-Cook  Y = (A + B ep^n)(1 + C ln rate)(1 - T*^m) ---
    float yieldA = 1e9f;             // Pa
    float hardenB = 0.f;             // Pa
    float hardenN = 1.f;
    float rateC = 0.f;
    float thermalM = 1.f;
    float pressureHardening = 0.f;   // dY/dP (Drucker-Prager-like, brittle / geomaterials)
    float maxStrength = 0.f;         // cap on pressure-hardened strength (0 = none)

    // --- failure ---
    float tensileStrength = 1e9f;    // Pa: spall strength (metals) or tensile strength (brittle)
    float failureStrain = 0.3f;      // equivalent plastic strain to fracture (crush strain for brittle)
    bool brittle = false;
    bool granular = false;           // never forms cohesive bonds (sand, powders)
    float friction = 0.2f;           // sliding friction coefficient

    // --- advanced damage / strength models (SimSettings::advancedMaterials) ---
    // 0 = failure strain (legacy), 1 = Johnson-Cook damage (metals),
    // 2 = Johnson-Holmquist JH-2 (ceramics, glass), 3 = RHT (concrete, simplified).
    float damageModel = 0.f;
    // Johnson-Cook fracture strain  eps_f = [D1 + D2 exp(D3 s*)][1 + D4 ln rate*][1 + D5 T*],  s* = -p / s_eq
    float jcD1 = 0.f, jcD2 = 0.f, jcD3 = 0.f, jcD4 = 0.f, jcD5 = 0.f;
    // JH-2 / RHT normalised strength surfaces:
    //   intact / failure      s_i* = A (P* + T*)^N (1 + C ln(rate / rateRef))
    //   fractured / residual  s_f* = B P*^M (1 + C ln(rate / rateRef)) <= fracMax
    //   s* = s_i* - D (s_i* - s_f*)
    // JH-2: s* = s / sigma_HEL with sigma_HEL = 1.5 (HEL - P_HEL), P* = P / P_HEL.  RHT: s* = s / fc, P* = P / fc.
    float ssA = 0.f, ssN = 1.f, ssB = 0.f, ssM = 1.f, ssC = 0.f, ssRateRef = 1.f;
    float ssFracMax = 0.f;           // cap on the fractured strength (normalised; 0 = no cap)
    float ssHEL = 0.f;               // Pa: Hugoniot elastic limit (JH-2) or compressive strength fc (RHT)
    float ssPHEL = 0.f;              // Pa: pressure at the HEL (JH-2; RHT normalises by fc)
    float ssTensile = 0.f;           // Pa: hydrostatic tensile strength T
    float crushD1 = 0.f, crushD2 = 1.f, crushEfMin = 0.f; // damage: eps_f = D1 (P* + T*)^D2 >= EfMin
    float eosK2 = 0.f, eosK3 = 0.f;  // Pa: JH-2 polynomial EOS  P = K mu + K2 mu^2 + K3 mu^3
    float erosionStrain = 0.f;       // equivalent plastic strain at which bonds erode regardless (0 = automatic)
    // --- Mie-Grueneisen EOS from the shock Hugoniot  Us = C0 + S1 up  (C0 = 0: Murnaghan) ---
    float mgC0 = 0.f;                // m/s
    float mgS1 = 0.f;
    float mgGamma0 = 0.f;            // Grueneisen parameter (rho Gamma = const)

    // --- thermal ---
    float meltTemp = 1800.f;         // K
    float latentHeat = 2.7e5f;       // J/kg (fusion)
    float boilTemp = 3100.f;         // K (vaporisation / decomposition)
    float vaporHeat = 6.0e6f;        // J/kg latent heat of vaporisation
    float specificHeat = 470.f;      // J/(kg K)
    float conductivity = 45.f;       // W/(m K)
    float thermalExpansion = 12e-6f; // 1/K (linear)
    float emissivity = 0.7f;

    // --- explosive (0 = inert) ---
    float gurneyEnergy = 0.f;        // J/kg released as kinetic energy on detonation (Gurney energy)
    float detonationVelocity = 0.f;  // m/s (0 = 6930, TNT) - speed of the detonation front through a charge
    float detonationHeat = 0.f;      // J/kg heat of detonation; reactive charges leave (Q - Gurney) in the hot
                                     // products (0 = products at 3000 K, as for projectile fillers)
    // Shock initiation of target charges (reactive armour). A non-projectile explosive part whose
    // material has shockInitEnergy > 0 is a reactive charge: it detonates on its own once the
    // Walker-Wasley energy fluence  E = integral p^2 / (rho0 Us) dt  accumulated while the
    // pressure p exceeds shockInitPressure reaches shockInitEnergy. 0 = no shock initiation
    // (plain charges only go off by the projectile fuze or a manual detonation).
    float shockInitPressure = 0.f;   // Pa: threshold pressure (floor of the Walker-Wasley integral)
    float shockInitEnergy = 0.f;     // J/m^2: critical energy fluence E_c
    float shockInitDiameter = 0.f;   // m: critical diameter of the loaded region; the pressure in the integral is
                                     // the RMS over a disc of this diameter around each particle (0 = per particle)

    // --- electrical ---
    float resistivity = 2.5e-7f;     // ohm*m at 293 K
    float resistivityTempCoeff = 0.003f; // 1/K: rho(T) = rho0 (1 + c (T - 293))
    float dielectricStrength = 0.f;  // V/m breakdown field for insulators (0 = conductor / n.a.)

    // --- atomic level (molecular dynamics) ---
    float cohesiveEnergyEV = 4.f;    // eV per atom
    float atomicMass = 56.f;         // amu (mean atom for compounds)
    LatticeKind crystal = LatticeKind::BCC;
    std::string crystalBasis;        // fractional basis when crystal == Custom ("x y z; x y z")
    Vec3 crystalCell{1, 1, 1};       // relative cell edges when crystal == Custom
    // Optional user-defined interatomic potential (Morse). When enabled the atomic
    // level uses it directly instead of fitting it to the bulk properties.
    bool useCustomPotential = false;
    float morseDepthEV = 0.5f;       // D, eV
    float morseAlphaPerA = 1.4f;     // a, 1/Angstrom
    float morseR0A = 2.8f;           // r0, Angstrom

    // --- sub-atomic level ---
    int atomicNumber = 26;           // Z of the dominant element
    int valenceElectrons = 8;        // electrons treated explicitly (rest frozen into the ion core)

    float color[3] = {0.6f, 0.6f, 0.6f}; // sRGB albedo
    bool builtin = true;

    float youngsModulus() const { return 9.f * bulkModulus * shearModulus / (3.f * bulkModulus + shearModulus); }
    float poissonRatio() const {
        return (3.f * bulkModulus - 2.f * shearModulus) / (2.f * (3.f * bulkModulus + shearModulus));
    }
    float longitudinalWaveSpeed() const {
        return std::sqrt((bulkModulus + 4.f / 3.f * shearModulus) / density);
    }
    double atomVolume() const { return atomicMass * kAmu / density; } // m^3 per atom
};

// Editable float fields, used by the material editor and the scene file format.
struct MaterialField {
    const char* key;
    const char* label;
    const char* unit;
    float Material::*ptr;
    float displayScale;   // shown value = stored * displayScale
    const char* format;
};
const std::vector<MaterialField>& materialFields();

class MaterialDB {
public:
    MaterialDB();
    void loadDefaults();
    int size() const { return (int)mats_.size(); }
    const Material& operator[](int i) const { return mats_[i]; }
    Material& at(int i) { return mats_[i]; }
    int find(const std::string& name) const;       // -1 if missing
    int add(const Material& m);                     // replaces a same-named custom material
    void remove(int i);
    const std::vector<Material>& all() const { return mats_; }
    Material defaultFor(const std::string& name) const; // built-in values (for "reset")

private:
    std::vector<Material> mats_;
};

// Morse pair potential  phi(r) = D[(1 - e^{-a(r-r0)})^2 - 1], force-shifted at rc.
// Fitted so the chosen lattice is in equilibrium at the material's real atomic
// spacing with the material's cohesive energy and bulk modulus.
struct MorseParams {
    double D = 0, a = 0, r0 = 0, rc = 0;  // J, 1/m, m, m
    double rnn = 0;                        // nearest-neighbour distance (m)
    double atomMass = 0;                   // kg
    double dtStable = 1e-15;               // s
    bool ok = false;
};
struct LatticeDef;
MorseParams fitMorse(const Material& m, const LatticeDef& lattice);
// Energy per atom (J) of a lattice with nearest-neighbour distance rnn under a Morse potential.
double morseLatticeEnergy(const LatticeDef& lattice, double D, double a, double r0, double rnn);
// Nearest-neighbour distance minimising morseLatticeEnergy.
double morseEquilibriumSpacing(const LatticeDef& lattice, double D, double a, double r0);

} // namespace ap
