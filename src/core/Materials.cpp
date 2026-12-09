#include "Materials.h"
#include "Lattice.h"
#include <cmath>

namespace ap {

const char* latticeName(LatticeKind k) {
    switch (k) {
    case LatticeKind::Auto: return "Auto";
    case LatticeKind::SC: return "Simple cubic";
    case LatticeKind::BCC: return "Body-centred cubic";
    case LatticeKind::FCC: return "Face-centred cubic";
    case LatticeKind::HCP: return "Hexagonal close-packed";
    case LatticeKind::Diamond: return "Diamond cubic";
    case LatticeKind::Custom: return "Custom";
    default: return "?";
    }
}

const std::vector<MaterialField>& materialFields() {
    static const std::vector<MaterialField> f = {
        {"density", "Density", "kg/m3", &Material::density, 1.f, "%.0f"},
        {"K", "Bulk modulus", "GPa", &Material::bulkModulus, 1e-9f, "%.2f"},
        {"G", "Shear modulus", "GPa", &Material::shearModulus, 1e-9f, "%.2f"},
        {"Kp", "EOS K' (dK/dP)", "", &Material::eosKPrime, 1.f, "%.2f"},
        {"A", "Yield strength A", "MPa", &Material::yieldA, 1e-6f, "%.1f"},
        {"B", "Hardening B", "MPa", &Material::hardenB, 1e-6f, "%.1f"},
        {"n", "Hardening exponent n", "", &Material::hardenN, 1.f, "%.3f"},
        {"C", "Strain-rate C", "", &Material::rateC, 1.f, "%.4f"},
        {"m", "Thermal softening m", "", &Material::thermalM, 1.f, "%.3f"},
        {"pressHard", "Pressure hardening dY/dP", "", &Material::pressureHardening, 1.f, "%.3f"},
        {"maxStrength", "Strength cap", "MPa", &Material::maxStrength, 1e-6f, "%.0f"},
        {"tensile", "Tensile / spall strength", "MPa", &Material::tensileStrength, 1e-6f, "%.1f"},
        {"failStrain", "Failure strain", "", &Material::failureStrain, 1.f, "%.4f"},
        {"friction", "Friction coefficient", "", &Material::friction, 1.f, "%.2f"},
        {"Tm", "Melting point", "K", &Material::meltTemp, 1.f, "%.0f"},
        {"Lf", "Latent heat of fusion", "kJ/kg", &Material::latentHeat, 1e-3f, "%.1f"},
        {"Tb", "Boiling point", "K", &Material::boilTemp, 1.f, "%.0f"},
        {"Lv", "Latent heat of vaporisation", "MJ/kg", &Material::vaporHeat, 1e-6f, "%.2f"},
        {"cp", "Specific heat", "J/kgK", &Material::specificHeat, 1.f, "%.0f"},
        {"k", "Thermal conductivity", "W/mK", &Material::conductivity, 1.f, "%.2f"},
        {"alpha", "Thermal expansion", "1e-6/K", &Material::thermalExpansion, 1e6f, "%.2f"},
        {"emissivity", "Emissivity", "", &Material::emissivity, 1.f, "%.2f"},
        {"gurney", "Gurney energy (explosive)", "MJ/kg", &Material::gurneyEnergy, 1e-6f, "%.2f"},
        {"detVel", "Detonation velocity (0 = 6.93 km/s)", "m/s", &Material::detonationVelocity, 1.f, "%.0f"},
        {"detQ", "Heat of detonation (0 = products at 3000 K)", "MJ/kg", &Material::detonationHeat, 1e-6f, "%.2f"},
        {"initP", "Shock initiation: threshold pressure", "GPa", &Material::shockInitPressure, 1e-9f, "%.2f"},
        {"initE", "Shock initiation: critical energy (0 = off)", "MJ/m2", &Material::shockInitEnergy, 1e-6f, "%.2f"},
        {"initD", "Shock initiation: critical diameter", "mm", &Material::shockInitDiameter, 1e3f, "%.1f"},
        {"resist", "Electrical resistivity", "ohm*m", &Material::resistivity, 1.f, "%.3g"},
        {"resistTC", "Resistivity temp. coeff.", "1/K", &Material::resistivityTempCoeff, 1.f, "%.4f"},
        {"dielectric", "Dielectric strength", "MV/m", &Material::dielectricStrength, 1e-6f, "%.1f"},
        {"Ecoh", "Cohesive energy (atomic)", "eV", &Material::cohesiveEnergyEV, 1.f, "%.2f"},
        {"amu", "Mean atomic mass", "amu", &Material::atomicMass, 1.f, "%.2f"},
        {"morseD", "Morse depth D", "eV", &Material::morseDepthEV, 1.f, "%.4f"},
        {"morseA", "Morse width a", "1/A", &Material::morseAlphaPerA, 1.f, "%.4f"},
        {"morseR0", "Morse r0", "A", &Material::morseR0A, 1.f, "%.4f"},
        // advanced models (Simulation settings > advanced material models)
        {"dmgModel", "Damage model (0 strain, 1 JC, 2 JH-2, 3 RHT)", "", &Material::damageModel, 1.f, "%.0f"},
        {"jcD1", "JC damage D1", "", &Material::jcD1, 1.f, "%.3f"},
        {"jcD2", "JC damage D2", "", &Material::jcD2, 1.f, "%.3f"},
        {"jcD3", "JC damage D3", "", &Material::jcD3, 1.f, "%.3f"},
        {"jcD4", "JC damage D4 (rate)", "", &Material::jcD4, 1.f, "%.4f"},
        {"jcD5", "JC damage D5 (temperature)", "", &Material::jcD5, 1.f, "%.3f"},
        {"ssA", "JH-2/RHT intact strength A", "", &Material::ssA, 1.f, "%.3f"},
        {"ssN", "JH-2/RHT intact exponent N", "", &Material::ssN, 1.f, "%.3f"},
        {"ssB", "JH-2/RHT fractured strength B", "", &Material::ssB, 1.f, "%.3f"},
        {"ssM", "JH-2/RHT fractured exponent M", "", &Material::ssM, 1.f, "%.3f"},
        {"ssC", "JH-2/RHT rate coefficient C", "", &Material::ssC, 1.f, "%.4f"},
        {"ssRate", "JH-2/RHT reference rate", "1/s", &Material::ssRateRef, 1.f, "%.3g"},
        {"ssFmax", "JH-2 fractured strength cap", "", &Material::ssFracMax, 1.f, "%.3f"},
        {"ssHEL", "HEL (JH-2) / fc (RHT)", "GPa", &Material::ssHEL, 1e-9f, "%.4g"},
        {"ssPHEL", "Pressure at HEL (JH-2)", "GPa", &Material::ssPHEL, 1e-9f, "%.4g"},
        {"ssT", "Hydrostatic tensile strength", "MPa", &Material::ssTensile, 1e-6f, "%.4g"},
        {"crD1", "JH-2/RHT damage D1", "", &Material::crushD1, 1.f, "%.4f"},
        {"crD2", "JH-2/RHT damage D2", "", &Material::crushD2, 1.f, "%.3f"},
        {"crEfMin", "JH-2/RHT min. fracture strain", "", &Material::crushEfMin, 1.f, "%.4f"},
        {"eosK2", "Polynomial EOS K2", "GPa", &Material::eosK2, 1e-9f, "%.4g"},
        {"eosK3", "Polynomial EOS K3", "GPa", &Material::eosK3, 1e-9f, "%.4g"},
        {"erosion", "Erosion strain (0 = auto)", "", &Material::erosionStrain, 1.f, "%.3f"},
        {"mgC0", "Mie-Grueneisen C0 (0 = Murnaghan)", "m/s", &Material::mgC0, 1.f, "%.0f"},
        {"mgS1", "Mie-Grueneisen S1", "", &Material::mgS1, 1.f, "%.3f"},
        {"mgG0", "Grueneisen gamma0", "", &Material::mgGamma0, 1.f, "%.3f"},
    };
    return f;
}

namespace {

void color(Material& m, float r, float g, float b) { m.color[0] = r; m.color[1] = g; m.color[2] = b; }

std::vector<Material> builtinMaterials() {
    std::vector<Material> v;

    // ---------------- Steels ----------------
    {
        Material m; m.name = "RHA Steel"; m.category = "Metal";
        m.density = 7850; m.bulkModulus = 159e9f; m.shearModulus = 80e9f; m.eosKPrime = 5.0f;
        m.yieldA = 950e6f; m.hardenB = 560e6f; m.hardenN = 0.26f; m.rateC = 0.014f; m.thermalM = 1.0f;
        m.tensileStrength = 3.0e9f; m.failureStrain = 0.30f; m.friction = 0.15f;
        m.meltTemp = 1793; m.latentHeat = 2.7e5f; m.specificHeat = 477; m.conductivity = 44.5f;
        m.thermalExpansion = 12e-6f; m.emissivity = 0.7f;
        m.cohesiveEnergyEV = 4.28f; m.atomicMass = 55.85f; m.crystal = LatticeKind::BCC;
        color(m, 0.52f, 0.56f, 0.60f);
        m.notes = "Rolled homogeneous armour (4340-class, ~300 BHN). Johnson-Cook strength.";
        v.push_back(m);
    }
    {
        Material m = v.back(); m.name = "Cast Armour Steel";
        m.yieldA = 800e6f; m.hardenB = 500e6f; m.hardenN = 0.26f; m.rateC = 0.012f;
        m.tensileStrength = 2.5e9f; m.failureStrain = 0.20f;
        color(m, 0.47f, 0.50f, 0.47f);
        m.notes = "Cast homogeneous armour: slightly weaker and less tough than rolled plate (turrets, cast hull fronts).";
        v.push_back(m);
    }
    {
        Material m = v.front(); m.name = "High-Hardness Steel";
        m.yieldA = 1400e6f; m.hardenB = 480e6f; m.hardenN = 0.18f; m.rateC = 0.010f;
        m.tensileStrength = 3.5e9f; m.failureStrain = 0.12f;
        color(m, 0.44f, 0.48f, 0.56f);
        m.notes = "~500 BHN armour / AP-shot steel. Harder, less ductile.";
        v.push_back(m);
    }
    {
        Material m = v.front(); m.name = "Mild Steel";
        m.yieldA = 286e6f; m.hardenB = 500e6f; m.hardenN = 0.228f; m.rateC = 0.017f; m.thermalM = 0.92f;
        m.tensileStrength = 1.5e9f; m.failureStrain = 0.50f;
        color(m, 0.60f, 0.60f, 0.60f);
        m.notes = "Structural steel (A36-class).";
        v.push_back(m);
    }

    // ---------------- Penetrator metals ----------------
    {
        Material m; m.name = "Tungsten (pure)"; m.category = "Metal";
        m.density = 19300; m.bulkModulus = 310e9f; m.shearModulus = 161e9f; m.eosKPrime = 4.3f;
        m.yieldA = 1300e6f; m.hardenB = 200e6f; m.hardenN = 0.12f; m.rateC = 0.016f; m.thermalM = 1.0f;
        m.tensileStrength = 1.2e9f; m.failureStrain = 0.04f; m.friction = 0.2f;
        m.meltTemp = 3695; m.latentHeat = 2.84e5f; m.specificHeat = 134; m.conductivity = 173;
        m.thermalExpansion = 4.5e-6f; m.emissivity = 0.35f;
        m.cohesiveEnergyEV = 8.90f; m.atomicMass = 183.84f; m.crystal = LatticeKind::BCC;
        color(m, 0.42f, 0.43f, 0.46f);
        m.notes = "Pure W: very strong and dense but brittle at room temperature.";
        v.push_back(m);
    }
    {
        Material m; m.name = "Tungsten Heavy Alloy"; m.category = "Metal";
        m.density = 17600; m.bulkModulus = 285e9f; m.shearModulus = 140e9f; m.eosKPrime = 4.5f;
        m.yieldA = 1506e6f; m.hardenB = 177e6f; m.hardenN = 0.12f; m.rateC = 0.016f; m.thermalM = 1.0f;
        m.tensileStrength = 3.0e9f; m.failureStrain = 0.20f; m.friction = 0.2f;
        m.meltTemp = 1723; m.latentHeat = 2.6e5f; m.specificHeat = 140; m.conductivity = 75;
        m.thermalExpansion = 5.1e-6f; m.emissivity = 0.35f;
        m.cohesiveEnergyEV = 8.0f; m.atomicMass = 159.5f; m.crystal = LatticeKind::BCC;
        color(m, 0.50f, 0.50f, 0.53f);
        m.notes = "93W-Ni-Fe long-rod penetrator alloy (Johnson-Cook 1983 tungsten alloy; Tm is the binder melt).";
        v.push_back(m);
    }
    {
        Material m; m.name = "Depleted Uranium"; m.category = "Metal";
        m.density = 18600; m.bulkModulus = 120e9f; m.shearModulus = 75e9f; m.eosKPrime = 5.0f;
        m.yieldA = 1079e6f; m.hardenB = 1120e6f; m.hardenN = 0.25f; m.rateC = 0.007f; m.thermalM = 1.0f;
        m.tensileStrength = 3.5e9f; m.failureStrain = 0.15f; m.friction = 0.2f;
        m.meltTemp = 1405; m.latentHeat = 3.84e4f; m.specificHeat = 116; m.conductivity = 27.5f;
        m.thermalExpansion = 13.9e-6f; m.emissivity = 0.4f;
        m.cohesiveEnergyEV = 5.55f; m.atomicMass = 238.0f; m.crystal = LatticeKind::BCC;
        color(m, 0.32f, 0.36f, 0.30f);
        m.notes = "U-0.75Ti. Low thermal-softening threshold drives adiabatic shear (self-sharpening).";
        v.push_back(m);
    }
    {
        Material m; m.name = "Tungsten Carbide (WC-Co)"; m.category = "Ceramic";
        m.density = 15000; m.bulkModulus = 380e9f; m.shearModulus = 270e9f; m.eosKPrime = 4.5f;
        m.yieldA = 4.5e9f; m.pressureHardening = 0.3f; m.maxStrength = 8e9f; m.rateC = 0.005f;
        m.tensileStrength = 1.5e9f; m.failureStrain = 0.01f; m.brittle = true; m.friction = 0.3f;
        m.meltTemp = 3058; m.latentHeat = 3.0e5f; m.specificHeat = 200; m.conductivity = 85;
        m.thermalExpansion = 5.5e-6f; m.emissivity = 0.4f;
        m.cohesiveEnergyEV = 8.3f; m.atomicMass = 98.0f; m.crystal = LatticeKind::HCP;
        color(m, 0.36f, 0.37f, 0.41f);
        m.notes = "Cemented carbide APCR / HVAP core material.";
        v.push_back(m);
    }

    // ---------------- Light metals ----------------
    {
        Material m; m.name = "Aluminium 7039"; m.category = "Metal";
        m.density = 2770; m.bulkModulus = 76e9f; m.shearModulus = 26.6e9f; m.eosKPrime = 4.5f;
        m.yieldA = 337e6f; m.hardenB = 343e6f; m.hardenN = 0.41f; m.rateC = 0.010f; m.thermalM = 1.0f;
        m.tensileStrength = 1.2e9f; m.failureStrain = 0.25f; m.friction = 0.25f;
        m.meltTemp = 877; m.latentHeat = 3.9e5f; m.specificHeat = 875; m.conductivity = 130;
        m.thermalExpansion = 23.4e-6f; m.emissivity = 0.15f;
        m.cohesiveEnergyEV = 3.39f; m.atomicMass = 27.5f; m.crystal = LatticeKind::FCC;
        color(m, 0.78f, 0.79f, 0.82f);
        m.notes = "Aluminium armour alloy (M113-class hulls).";
        v.push_back(m);
    }
    {
        Material m = v.back(); m.name = "Aluminium 6061-T6";
        m.yieldA = 324e6f; m.hardenB = 114e6f; m.hardenN = 0.42f; m.rateC = 0.002f; m.thermalM = 1.34f;
        m.density = 2700; m.meltTemp = 925; m.conductivity = 167; m.failureStrain = 0.30f;
        m.tensileStrength = 1.0e9f;
        color(m, 0.82f, 0.83f, 0.85f);
        m.notes = "General structural aluminium (engine blocks, fittings, space-debris impactors).";
        v.push_back(m);
    }
    {
        Material m; m.name = "Titanium Ti-6Al-4V"; m.category = "Metal";
        m.density = 4430; m.bulkModulus = 118e9f; m.shearModulus = 43e9f; m.eosKPrime = 3.8f;
        m.yieldA = 1098e6f; m.hardenB = 1092e6f; m.hardenN = 0.93f; m.rateC = 0.014f; m.thermalM = 1.1f;
        m.tensileStrength = 2.5e9f; m.failureStrain = 0.15f; m.friction = 0.3f;
        m.meltTemp = 1878; m.latentHeat = 2.96e5f; m.specificHeat = 526; m.conductivity = 6.7f;
        m.thermalExpansion = 8.6e-6f; m.emissivity = 0.5f;
        m.cohesiveEnergyEV = 4.85f; m.atomicMass = 46.0f; m.crystal = LatticeKind::HCP;
        color(m, 0.62f, 0.60f, 0.56f);
        v.push_back(m);
    }
    {
        Material m; m.name = "Copper (OFHC)"; m.category = "Metal";
        m.density = 8960; m.bulkModulus = 137e9f; m.shearModulus = 46e9f; m.eosKPrime = 5.5f;
        m.yieldA = 90e6f; m.hardenB = 292e6f; m.hardenN = 0.31f; m.rateC = 0.025f; m.thermalM = 1.09f;
        m.tensileStrength = 1.3e9f; m.failureStrain = 0.8f; m.friction = 0.3f;
        m.meltTemp = 1356; m.latentHeat = 2.09e5f; m.specificHeat = 385; m.conductivity = 401;
        m.thermalExpansion = 16.5e-6f; m.emissivity = 0.1f;
        m.cohesiveEnergyEV = 3.49f; m.atomicMass = 63.55f; m.crystal = LatticeKind::FCC;
        color(m, 0.85f, 0.50f, 0.30f);
        m.notes = "Shaped-charge liner copper. Very ductile.";
        v.push_back(m);
    }
    {
        Material m; m.name = "Lead"; m.category = "Metal";
        m.density = 11340; m.bulkModulus = 46e9f; m.shearModulus = 5.6e9f; m.eosKPrime = 5.5f;
        m.yieldA = 10e6f; m.hardenB = 40e6f; m.hardenN = 0.5f; m.rateC = 0.1f; m.thermalM = 1.0f;
        m.tensileStrength = 0.6e9f; m.failureStrain = 1.0f; m.friction = 0.4f;
        m.meltTemp = 600.6f; m.latentHeat = 2.3e4f; m.specificHeat = 129; m.conductivity = 35;
        m.thermalExpansion = 28.9e-6f; m.emissivity = 0.1f;
        m.cohesiveEnergyEV = 2.03f; m.atomicMass = 207.2f; m.crystal = LatticeKind::FCC;
        color(m, 0.42f, 0.45f, 0.52f);
        v.push_back(m);
    }

    // ---------------- Ceramics ----------------
    {
        Material m; m.name = "Alumina Ceramic"; m.category = "Ceramic";
        m.density = 3890; m.bulkModulus = 231e9f; m.shearModulus = 152e9f; m.eosKPrime = 4.0f;
        m.yieldA = 2.6e9f; m.pressureHardening = 0.6f; m.maxStrength = 7e9f; m.rateC = 0.007f;
        m.tensileStrength = 0.26e9f; m.failureStrain = 0.01f; m.brittle = true; m.friction = 0.5f;
        m.meltTemp = 2345; m.latentHeat = 1.07e6f; m.specificHeat = 880; m.conductivity = 30;
        m.thermalExpansion = 8.1e-6f; m.emissivity = 0.7f;
        m.cohesiveEnergyEV = 6.2f; m.atomicMass = 20.4f; m.crystal = LatticeKind::FCC;
        color(m, 0.92f, 0.90f, 0.84f);
        m.notes = "AD-995 Al2O3. Compressive strength grows with confinement; comminutes to granular flow.";
        v.push_back(m);
    }
    {
        Material m; m.name = "Boron Carbide"; m.category = "Ceramic";
        m.density = 2510; m.bulkModulus = 235e9f; m.shearModulus = 197e9f; m.eosKPrime = 4.0f;
        m.yieldA = 3.5e9f; m.pressureHardening = 0.5f; m.maxStrength = 9e9f; m.rateC = 0.005f;
        m.tensileStrength = 0.35e9f; m.failureStrain = 0.006f; m.brittle = true; m.friction = 0.5f;
        m.meltTemp = 2723; m.latentHeat = 1.0e6f; m.specificHeat = 950; m.conductivity = 30;
        m.thermalExpansion = 5.6e-6f; m.emissivity = 0.85f;
        m.cohesiveEnergyEV = 6.7f; m.atomicMass = 11.05f; m.crystal = LatticeKind::FCC;
        color(m, 0.18f, 0.18f, 0.20f);
        v.push_back(m);
    }
    {
        Material m; m.name = "Silicon Carbide"; m.category = "Ceramic";
        m.density = 3210; m.bulkModulus = 220e9f; m.shearModulus = 190e9f; m.eosKPrime = 4.0f;
        m.yieldA = 4.0e9f; m.pressureHardening = 0.5f; m.maxStrength = 9e9f; m.rateC = 0.005f;
        m.tensileStrength = 0.4e9f; m.failureStrain = 0.006f; m.brittle = true; m.friction = 0.5f;
        m.meltTemp = 3003; m.latentHeat = 1.2e6f; m.specificHeat = 750; m.conductivity = 120;
        m.thermalExpansion = 4.0e-6f; m.emissivity = 0.85f;
        m.cohesiveEnergyEV = 6.34f; m.atomicMass = 20.05f; m.crystal = LatticeKind::Diamond;
        color(m, 0.30f, 0.33f, 0.32f);
        m.notes = "Zincblende (3C) SiC: diamond-cubic arrangement.";
        v.push_back(m);
    }
    {
        Material m; m.name = "Diamond"; m.category = "Ceramic";
        m.density = 3510; m.bulkModulus = 443e9f; m.shearModulus = 478e9f; m.eosKPrime = 4.0f;
        m.yieldA = 50e9f; m.pressureHardening = 0.3f; m.maxStrength = 100e9f;
        m.tensileStrength = 2.8e9f; m.failureStrain = 0.002f; m.brittle = true; m.friction = 0.1f;
        m.meltTemp = 4000; m.latentHeat = 4.2e6f; m.specificHeat = 509; m.conductivity = 2200;
        m.thermalExpansion = 1.0e-6f; m.emissivity = 0.3f;
        m.cohesiveEnergyEV = 7.37f; m.atomicMass = 12.01f; m.crystal = LatticeKind::Diamond;
        color(m, 0.85f, 0.95f, 1.0f);
        v.push_back(m);
    }
    {
        Material m; m.name = "Soda-lime Glass"; m.category = "Ceramic";
        m.density = 2500; m.bulkModulus = 43e9f; m.shearModulus = 30e9f; m.eosKPrime = 4.0f;
        m.yieldA = 1.0e9f; m.pressureHardening = 0.5f; m.maxStrength = 4e9f;
        m.tensileStrength = 50e6f; m.failureStrain = 0.003f; m.brittle = true; m.friction = 0.4f;
        m.meltTemp = 1300; m.latentHeat = 3.0e5f; m.specificHeat = 840; m.conductivity = 1.0f;
        m.thermalExpansion = 9e-6f; m.emissivity = 0.9f;
        m.cohesiveEnergyEV = 6.0f; m.atomicMass = 20.0f; m.crystal = LatticeKind::SC;
        color(m, 0.70f, 0.85f, 0.90f);
        v.push_back(m);
    }

    // ---------------- Geomaterials ----------------
    {
        Material m; m.name = "Concrete (C40)"; m.category = "Geomaterial";
        m.density = 2400; m.bulkModulus = 16.7e9f; m.shearModulus = 12.5e9f; m.eosKPrime = 4.0f;
        m.yieldA = 40e6f; m.pressureHardening = 1.0f; m.maxStrength = 1.0e9f; m.rateC = 0.03f;
        m.tensileStrength = 4e6f; m.failureStrain = 0.004f; m.brittle = true; m.friction = 0.6f;
        m.meltTemp = 1600; m.latentHeat = 4.0e5f; m.specificHeat = 880; m.conductivity = 1.7f;
        m.thermalExpansion = 12e-6f; m.emissivity = 0.9f;
        m.cohesiveEnergyEV = 5.0f; m.atomicMass = 20.0f; m.crystal = LatticeKind::SC;
        color(m, 0.68f, 0.66f, 0.62f);
        m.notes = "40 MPa concrete: 10x weaker in tension than compression, confinement-hardening.";
        v.push_back(m);
    }
    {
        Material m; m.name = "Granite"; m.category = "Geomaterial";
        m.density = 2650; m.bulkModulus = 40e9f; m.shearModulus = 24e9f; m.eosKPrime = 4.0f;
        m.yieldA = 200e6f; m.pressureHardening = 1.0f; m.maxStrength = 2e9f; m.rateC = 0.02f;
        m.tensileStrength = 10e6f; m.failureStrain = 0.005f; m.brittle = true; m.friction = 0.6f;
        m.meltTemp = 1500; m.latentHeat = 4.0e5f; m.specificHeat = 790; m.conductivity = 2.8f;
        m.thermalExpansion = 8e-6f; m.emissivity = 0.9f;
        m.cohesiveEnergyEV = 5.5f; m.atomicMass = 20.5f; m.crystal = LatticeKind::SC;
        color(m, 0.62f, 0.55f, 0.55f);
        v.push_back(m);
    }
    {
        Material m; m.name = "Sand (dry)"; m.category = "Granular";
        m.density = 1600; m.bulkModulus = 1.0e9f; m.shearModulus = 0.f; m.eosKPrime = 6.0f;
        m.yieldA = 0.f; m.tensileStrength = 0.f; m.failureStrain = 0.f; m.granular = true; m.friction = 0.6f;
        m.meltTemp = 1986; m.latentHeat = 1.4e5f; m.specificHeat = 830; m.conductivity = 0.3f;
        m.thermalExpansion = 1e-5f; m.emissivity = 0.9f;
        m.cohesiveEnergyEV = 6.0f; m.atomicMass = 20.0f; m.crystal = LatticeKind::SC;
        color(m, 0.82f, 0.72f, 0.50f);
        m.notes = "Cohesionless granular medium: contact stiffness + friction only.";
        v.push_back(m);
    }
    {
        Material m; m.name = "Aramid Composite"; m.category = "Composite";
        m.density = 1440; m.bulkModulus = 20e9f; m.shearModulus = 12e9f; m.eosKPrime = 5.0f;
        m.yieldA = 200e6f; m.rateC = 0.02f;
        m.tensileStrength = 600e6f; m.failureStrain = 0.03f; m.brittle = true; m.friction = 0.3f;
        m.meltTemp = 700; m.latentHeat = 2.0e5f; m.specificHeat = 1420; m.conductivity = 0.04f;
        m.thermalExpansion = 2e-6f; m.emissivity = 0.9f;
        m.cohesiveEnergyEV = 4.0f; m.atomicMass = 7.0f; m.crystal = LatticeKind::SC;
        color(m, 0.85f, 0.75f, 0.25f);
        m.notes = "Kevlar laminate treated as isotropic (real laminates are strongly anisotropic).";
        v.push_back(m);
    }
    {
        // NERA / bulging-armour interlayer. Filled natural rubber: rho 1.1-1.3 g/cc, bulk modulus ~2 GPa,
        // shear modulus ~1 MPa, elongation at break 400-600 % (Mark, Physical Properties of Polymers
        // Handbook, 2nd ed., 2007; Gent, Engineering with Rubber, 3rd ed., 2012). Hyperelasticity is
        // approximated by linear elasticity with a very low shear modulus (bulk/shear ~ 1000).
        Material m; m.name = "Rubber (NERA interlayer)"; m.category = "Polymer";
        m.density = 1200; m.bulkModulus = 2.0e9f; m.shearModulus = 1.5e6f; m.eosKPrime = 8.0f;
        m.yieldA = 30e6f; m.rateC = 0.05f;
        m.tensileStrength = 20e6f; m.failureStrain = 5.0f; m.friction = 0.8f;
        m.meltTemp = 470; m.latentHeat = 1.0e5f; m.boilTemp = 650; m.vaporHeat = 1.0e6f; // decomposition
        m.specificHeat = 1900; m.conductivity = 0.15f; m.thermalExpansion = 2.2e-4f; m.emissivity = 0.92f;
        m.cohesiveEnergyEV = 3.5f; m.atomicMass = 5.7f; m.crystal = LatticeKind::SC;
        color(m, 0.12f, 0.12f, 0.12f);
        m.notes = "Filled natural rubber for steel/rubber/steel NERA sandwiches: nearly incompressible, very soft in "
                  "shear, 500 % elongation. Under a jet the pressurised interlayer pushes the plates apart (bulging).";
        v.push_back(m);
    }

    // ---------------- Fluids / energetics ----------------
    {
        Material m; m.name = "Water"; m.category = "Fluid";
        m.density = 1000; m.bulkModulus = 2.2e9f; m.shearModulus = 0.f; m.eosKPrime = 7.0f;
        m.yieldA = 0.f; m.tensileStrength = 0.f; m.failureStrain = 0.f; m.friction = 0.0f;
        m.meltTemp = 273.15f; m.latentHeat = 3.34e5f; m.specificHeat = 4186; m.conductivity = 0.6f;
        m.thermalExpansion = 7e-5f; m.emissivity = 0.95f;
        m.cohesiveEnergyEV = 0.43f; m.atomicMass = 18.0f; m.crystal = LatticeKind::SC;
        color(m, 0.25f, 0.45f, 0.85f);
        m.notes = "Liquid above 273 K: no shear strength, weakly compressible.";
        v.push_back(m);
    }
    {
        Material m = v.back(); m.name = "Gasoline";
        m.density = 740; m.bulkModulus = 1.3e9f; m.meltTemp = 213; m.latentHeat = 1.0e5f;
        m.specificHeat = 2220; m.conductivity = 0.15f; m.thermalExpansion = 3.2e-4f; m.emissivity = 0.9f;
        m.cohesiveEnergyEV = 0.3f; m.atomicMass = 14.0f;
        color(m, 0.90f, 0.78f, 0.35f);
        m.notes = "Fuel (combustion not simulated).";
        v.push_back(m);
    }
    {
        Material m; m.name = "TNT (explosive)"; m.category = "Explosive";
        m.density = 1630; m.bulkModulus = 4.5e9f; m.shearModulus = 2.1e9f; m.eosKPrime = 7.0f;
        m.yieldA = 15e6f; m.tensileStrength = 2e6f; m.failureStrain = 0.01f; m.brittle = true; m.friction = 0.4f;
        m.meltTemp = 354; m.latentHeat = 9.8e4f; m.specificHeat = 1380; m.conductivity = 0.26f;
        m.thermalExpansion = 5e-5f; m.emissivity = 0.9f;
        m.gurneyEnergy = 2.98e6f; // Gurney constant sqrt(2E) = 2.44 km/s
        m.detonationVelocity = 6930.f; // 1.63 g/cc (Dobratz & Crawford, LLNL Explosives Handbook, UCRL-52997)
        m.cohesiveEnergyEV = 1.0f; m.atomicMass = 10.8f; m.crystal = LatticeKind::SC;
        color(m, 0.85f, 0.80f, 0.55f);
        m.notes = "HE filler. On detonation the charge drives its casing outward per the Gurney model.";
        v.push_back(m);
    }
    {
        // Plastic RDX explosive of the kind used in Soviet ERA elements (4S20 / 4S22: PVV-5A-class, ~85 % RDX).
        // Density from the 4S20 element: 260 g in a 252 x 130 x 5.4 mm layer -> 1.47 g/cc.
        // Gurney sqrt(2E) = 2.55 km/s: between TNT (2.37-2.44) and Comp C-3 / Comp B (2.68-2.70) (Kennedy 1970,
        // as tabulated by Cooper, Explosives Engineering, 1996), lowered for the density [estimate].
        // Detonation velocity 7.4 km/s: C-4 is 8.04 km/s at 1.59 g/cc and D falls ~3.5 km/s per g/cc [estimate].
        // Heat of detonation 4.9 MJ/kg: RDX ~5.4 MJ/kg (water as gas) diluted by ~15 % plasticiser [estimate].
        // Unreacted Hugoniot Us = 2.3 km/s + 2.0 up: typical of RDX/HMX plastic-bonded explosives (Marsh, LASL
        // Shock Hugoniot Data, 1980) [estimate].
        // Shock initiation, Walker & Wasley (Explosivstoffe 17, 1969, 9): E = integral p^2 / (rho0 Us) dt >= E_c.
        // Critical energies run from ~0.6 MJ/m^2 (PBX-9404, sensitive) to ~10 MJ/m^2 (TATB, insensitive).
        // E_c = 5 MJ/m^2: an insensitive formulation, as ERA explosives are made to survive small-arms fire.
        // Threshold pressure 3 GPa: below it the run to detonation of RDX-based explosives (Pop plots) is longer
        // than the 5-6 mm layer. Critical diameter 20 mm: the loaded diameter of Held's u^2 d criterion
        // (Propellants Explos. Pyrotech. 12, 1987; 9th Detonation Symp., 1989), between the 10.9 mm core of a
        // 12.7 mm AP bullet and a 25 mm rod or a jet crater. E_c, the threshold and d_c were tuned at 2.1 mm
        // precision so that a jet and a full-calibre APFSDS rod initiate and a 12.7 mm AP bullet does not
        // (README, "Reactive armour").
        Material m = v.back(); m.name = "ERA explosive (plastic RDX, PVV-5A-class)";
        m.density = 1470; m.bulkModulus = 7.8e9f; m.shearModulus = 0.3e9f; m.eosKPrime = 7.0f;
        // Tensile (spall) strength 20 MPa: the dynamic tensile strength of elastomer-bound explosives is tens of MPa
        // [estimate]; the ~2 MPa static value let ordinary elastic waves shatter the whole layer.
        m.yieldA = 5e6f; m.tensileStrength = 20e6f; m.failureStrain = 0.5f; m.brittle = false; m.friction = 0.4f;
        m.meltTemp = 478; m.latentHeat = 1.6e5f; m.boilTemp = 500; m.vaporHeat = 0.5e6f;
        m.specificHeat = 1200; m.conductivity = 0.25f; m.thermalExpansion = 6e-5f; m.emissivity = 0.9f;
        m.gurneyEnergy = 3.25e6f;          // sqrt(2E) = 2.55 km/s
        m.detonationVelocity = 7400.f;
        m.detonationHeat = 4.9e6f;         // RDX 5.4 MJ/kg (H2O gas) diluted by ~15 % plasticiser [estimate]
        m.mgC0 = 2300.f; m.mgS1 = 2.0f; m.mgGamma0 = 0.9f;
        m.shockInitPressure = 3.0e9f;      // tuned, see above
        m.shockInitEnergy = 5.0e6f;        // J/m^2, tuned, see above
        m.shockInitDiameter = 0.020f;      // m, tuned, see above
        m.atomicMass = 10.6f;              // RDX C3H6N6O6: 222 amu / 21 atoms
        color(m, 0.80f, 0.62f, 0.38f);
        m.notes = "Reactive-armour explosive. As a target part it is a reactive charge: shock initiation by the "
                  "Walker-Wasley energy criterion, then a Gurney-sandwich detonation that sweeps through the layer "
                  "at the detonation velocity and drives the confining plates apart.";
        v.push_back(m);
    }

    // ---------------- Homogenised vehicle materials (whole car as an effective solid) ----------------
    {
        Material m; m.name = "Vehicle body (homogenized)"; m.category = "Composite";
        m.density = 160; m.bulkModulus = 1.0e9f; m.shearModulus = 0.5e9f; m.eosKPrime = 4.f;
        m.yieldA = 15e6f; m.hardenB = 20e6f; m.hardenN = 0.3f; m.rateC = 0.02f;
        m.tensileStrength = 60e6f; m.failureStrain = 0.3f; m.friction = 0.5f;
        m.meltTemp = 1700; m.latentHeat = 2.7e5f; m.specificHeat = 500; m.conductivity = 20;
        m.thermalExpansion = 12e-6f; m.emissivity = 0.8f; m.cohesiveEnergyEV = 4.28f; m.atomicMass = 55.85f;
        m.crystal = LatticeKind::SC;
        color(m, 0.75f, 0.12f, 0.10f);
        m.notes = "A car body smeared into a solid of the same mass (~1.2 t over its envelope). Crushes plastically.";
        v.push_back(m);
    }
    {
        Material m; m.name = "Tyre (homogenized)"; m.category = "Composite";
        m.density = 950; m.bulkModulus = 0.6e9f; m.shearModulus = 0.25e9f; m.eosKPrime = 6.f;
        m.yieldA = 10e6f; m.tensileStrength = 20e6f; m.failureStrain = 2.0f; m.friction = 0.9f;
        m.meltTemp = 500; m.latentHeat = 1e5f; m.specificHeat = 1800; m.conductivity = 0.2f;
        m.thermalExpansion = 1e-4f; m.emissivity = 0.95f; m.cohesiveEnergyEV = 3.f; m.atomicMass = 8.f;
        m.crystal = LatticeKind::SC;
        color(m, 0.08f, 0.08f, 0.09f);
        m.notes = "Wheel + tyre as an effective solid. Real rubber (Poisson ~0.5) is far softer in shear.";
        v.push_back(m);
    }

    // Electrical and sub-atomic properties:
    // name, resistivity (ohm m), temp coeff (1/K), dielectric strength (V/m), Z, valence electrons
    struct Elec { const char* name; float rho, tc, diel; int Z, val; };
    static const Elec elec[] = {
        {"RHA Steel", 2.5e-7f, 0.003f, 0, 26, 8},
        {"Cast Armour Steel", 2.7e-7f, 0.003f, 0, 26, 8},
        {"High-Hardness Steel", 2.8e-7f, 0.003f, 0, 26, 8},
        {"Mild Steel", 1.7e-7f, 0.0045f, 0, 26, 8},
        {"Tungsten (pure)", 5.6e-8f, 0.0045f, 0, 74, 6},
        {"Tungsten Heavy Alloy", 1.2e-7f, 0.004f, 0, 74, 6},
        {"Depleted Uranium", 2.8e-7f, 0.002f, 0, 92, 6},
        {"Tungsten Carbide (WC-Co)", 2.0e-7f, 0.002f, 0, 74, 6},
        {"Aluminium 7039", 4.5e-8f, 0.0040f, 0, 13, 3},
        {"Aluminium 6061-T6", 4.0e-8f, 0.0040f, 0, 13, 3},
        {"Titanium Ti-6Al-4V", 1.78e-6f, 0.0010f, 0, 22, 4},
        {"Copper (OFHC)", 1.72e-8f, 0.0039f, 0, 29, 11},
        {"Lead", 2.08e-7f, 0.0039f, 0, 82, 4},
        {"Alumina Ceramic", 1e12f, 0.f, 1.5e7f, 13, 3},
        {"Boron Carbide", 0.1f, -0.002f, 0, 5, 3},
        {"Silicon Carbide", 1e3f, -0.002f, 3e8f, 14, 4},
        {"Diamond", 1e13f, 0.f, 1e8f, 6, 4},
        {"Soda-lime Glass", 1e11f, 0.f, 1e7f, 14, 4},
        {"Concrete (C40)", 1e3f, 0.f, 2e6f, 14, 4},
        {"Granite", 1e6f, 0.f, 1e7f, 14, 4},
        {"Sand (dry)", 1e6f, 0.f, 3e6f, 14, 4},
        {"Aramid Composite", 1e13f, 0.f, 2e7f, 6, 4},
        {"Water", 50.f, -0.02f, 6.5e7f, 8, 6},
        {"Gasoline", 1e11f, 0.f, 1.2e7f, 6, 4},
        {"TNT (explosive)", 1e12f, 0.f, 1e7f, 6, 4},
        {"ERA explosive (plastic RDX, PVV-5A-class)", 1e12f, 0.f, 1e7f, 7, 5},
        {"Rubber (NERA interlayer)", 1e13f, 0.f, 2e7f, 6, 4},
    };
    for (Material& m : v)
        for (const Elec& e : elec)
            if (m.name == e.name) {
                m.resistivity = e.rho; m.resistivityTempCoeff = e.tc; m.dielectricStrength = e.diel;
                m.atomicNumber = e.Z; m.valenceElectrons = e.val;
            }

    // Boiling / decomposition point (K) and latent heat of vaporisation (J/kg).
    struct Vap { const char* name; float Tb, Lv; };
    static const Vap vap[] = {
        {"RHA Steel", 3134, 6.09e6f}, {"Cast Armour Steel", 3134, 6.09e6f}, {"High-Hardness Steel", 3134, 6.09e6f},
        {"Mild Steel", 3134, 6.09e6f}, {"Tungsten (pure)", 5828, 4.48e6f}, {"Tungsten Heavy Alloy", 5600, 4.3e6f},
        {"Depleted Uranium", 4404, 1.75e6f}, {"Tungsten Carbide (WC-Co)", 6000, 4.0e6f},
        {"Aluminium 7039", 2743, 10.9e6f}, {"Aluminium 6061-T6", 2743, 10.9e6f}, {"Titanium Ti-6Al-4V", 3560, 8.9e6f},
        {"Copper (OFHC)", 2835, 4.73e6f}, {"Lead", 2022, 0.86e6f}, {"Alumina Ceramic", 3250, 4.7e6f},
        {"Boron Carbide", 3770, 5.0e6f}, {"Silicon Carbide", 3100, 6.0e6f}, {"Diamond", 4100, 30e6f},
        {"Soda-lime Glass", 2500, 4.0e6f}, {"Concrete (C40)", 2500, 3.0e6f}, {"Granite", 2500, 3.5e6f},
        {"Sand (dry)", 2503, 4.0e6f}, {"Aramid Composite", 800, 1.0e6f}, {"Water", 373.15f, 2.26e6f},
        {"Gasoline", 400, 0.35e6f}, {"TNT (explosive)", 513, 0.5e6f},
    };
    for (Material& m : v)
        for (const Vap& e : vap)
            if (m.name == e.name) { m.boilTemp = e.Tb; m.vaporHeat = e.Lv; }

    // ---- Johnson-Cook fracture constants (D1..D5) ----
    // [JC85] Johnson & Cook, Eng. Fract. Mech. 21 (1985) 31: OFHC Cu, Armco iron, 4340 steel.
    // [L00]  Lesuer, LLNL UCRL-ID-138678 (2000): Ti-6Al-4V, Al 6061-T6.
    // [W]    widely used 90-93W heavy-alloy set (D2 = 0.33, D3 = -1.5) from LS-DYNA penetration studies.
    // [A]    assumption (documented in README): scaled from the nearest characterised alloy.
    struct JcD { const char* name; float d1, d2, d3, d4, d5; };
    static const JcD jc[] = {
        {"RHA Steel", 0.05f, 3.44f, -2.12f, 0.002f, 0.61f},           // [JC85] 4340 (Rc 30)
        {"Cast Armour Steel", 0.05f, 2.40f, -2.12f, 0.002f, 0.61f},   // [A] 4340 with ~70% ductility
        {"High-Hardness Steel", 0.03f, 1.60f, -2.12f, 0.002f, 0.61f}, // [A] 4340 with ~45% ductility
        {"Mild Steel", -2.20f, 5.43f, -0.47f, 0.016f, 0.63f},         // [JC85] Armco iron
        {"Tungsten (pure)", 0.f, 0.06f, -1.5f, 0.f, 0.f},             // [A] brittle W (WHA shape, eps_f ~4%)
        {"Tungsten Heavy Alloy", 0.f, 0.33f, -1.5f, 0.f, 0.f},        // [W]
        {"Depleted Uranium", 0.f, 0.50f, -1.5f, 0.f, 0.f},            // [A] WHA shape, eps_f ~30%
        {"Aluminium 7039", 0.096f, 0.049f, -3.465f, 0.016f, 1.099f},  // [A] Al 7075-T651 (Brar et al. 2009)
        {"Aluminium 6061-T6", -0.77f, 1.45f, -0.47f, 0.f, 1.60f},     // [L00]
        {"Titanium Ti-6Al-4V", -0.09f, 0.25f, -0.5f, 0.014f, 3.87f},  // [L00]
        {"Copper (OFHC)", 0.54f, 4.89f, -3.03f, 0.014f, 1.12f},       // [JC85]
    };
    for (Material& m : v)
        for (const JcD& e : jc)
            if (m.name == e.name) {
                m.damageModel = 1; m.jcD1 = e.d1; m.jcD2 = e.d2; m.jcD3 = e.d3; m.jcD4 = e.d4; m.jcD5 = e.d5;
            }

    // ---- Mie-Grueneisen (Us = C0 + S1 up, Gamma0) ----
    // [S96] Steinberg, "Equation of state and strength properties of selected materials", LLNL UCRL-MA-106439 (1996).
    // [M80] Marsh (ed.), LASL Shock Hugoniot Data (1980).
    struct Mg { const char* name; float c0, s1, g0; };
    static const Mg mg[] = {
        {"RHA Steel", 4578, 1.33f, 1.67f},           // [S96] 4340
        {"Cast Armour Steel", 4578, 1.33f, 1.67f},   // [S96] 4340
        {"High-Hardness Steel", 4578, 1.33f, 1.67f}, // [S96] 4340
        {"Mild Steel", 4578, 1.33f, 1.67f},          // [A] 4340 values (iron's alpha-epsilon transition not modelled)
        {"Tungsten (pure)", 4029, 1.237f, 1.54f},    // [S96]
        {"Tungsten Heavy Alloy", 4029, 1.237f, 1.54f}, // [S96] W (heavy alloy Hugoniots lie within a few %)
        {"Depleted Uranium", 2487, 2.20f, 2.03f},    // [S96] U-0.75Ti
        {"Aluminium 7039", 5328, 1.338f, 2.0f},      // [A] Steinberg 2024-T4 values for 7039
        {"Aluminium 6061-T6", 5350, 1.34f, 1.97f},   // [S96] 6061-T6
        {"Titanium Ti-6Al-4V", 5130, 1.028f, 1.23f}, // [S96]
        {"Copper (OFHC)", 3940, 1.489f, 2.02f},      // [S96]
        {"Lead", 2006, 1.429f, 2.74f},               // [S96]
        {"Water", 1480, 1.92f, 0.28f},               // [M80] low-pressure fit
    };
    for (Material& m : v)
        for (const Mg& e : mg)
            if (m.name == e.name) { m.mgC0 = e.c0; m.mgS1 = e.s1; m.mgGamma0 = e.g0; }

    // ---- Johnson-Holmquist JH-2 (ceramics, glass) ----
    // [HJ05] Holmquist & Johnson, J. Appl. Phys. 97, 093502 (2005): SiC.
    // [HJ99] Holmquist, Templeton & Bishnoi / Johnson & Holmquist, J. Appl. Phys. 85 (1999): B4C.
    // [H95]  Holmquist, Johnson, Lopatin, Grady & Hertel, J. Phys. IV 5 (1995): float glass.
    // [CB03] Cronin, Bui, Kaufmann et al., 4th European LS-DYNA Conf. (2003): constant tables (via JH-2 literature).
    // Alumina: shape constants of the CB03 alumina row; HEL = 6.7 GPa (Grady, AD-995 plate impact) with
    // P_HEL from elastic uniaxial strain, P_HEL = HEL K / (K + 4G/3)  [A].
    struct Jh { const char* name; float A, N, B, M, C, fmax, HEL, PHEL, T, D1, D2, K2, K3; };
    static const Jh jh[] = {
        {"Silicon Carbide", 0.96f, 0.65f, 0.35f, 1.0f, 0.009f, 1.24f, 11.7e9f, 5.13e9f, 0.75e9f, 0.48f, 0.48f, 361e9f, 0.f}, // [HJ05]
        {"Boron Carbide", 0.927f, 0.67f, 0.70f, 0.85f, 0.005f, 0.20f, 19.0e9f, 8.71e9f, 0.26e9f, 0.001f, 0.5f, -593e9f, 2800e9f}, // [HJ99][CB03]
        {"Alumina Ceramic", 0.93f, 0.60f, 0.31f, 0.60f, 0.007f, 1.0f, 6.7e9f, 3.57e9f, 0.26e9f, 0.005f, 1.0f, 0.f, 0.f}, // [CB03][A]
        {"Soda-lime Glass", 0.93f, 0.77f, 0.088f, 0.35f, 0.003f, 0.50f, 5.95e9f, 2.92e9f, 0.15e9f, 0.053f, 0.85f, -138e9f, 290e9f}, // [H95]
    };
    for (Material& m : v)
        for (const Jh& e : jh)
            if (m.name == e.name) {
                m.damageModel = 2; m.ssA = e.A; m.ssN = e.N; m.ssB = e.B; m.ssM = e.M; m.ssC = e.C; m.ssRateRef = 1.f;
                m.ssFracMax = e.fmax; m.ssHEL = e.HEL; m.ssPHEL = e.PHEL; m.ssTensile = e.T;
                m.crushD1 = e.D1; m.crushD2 = e.D2; m.crushEfMin = 0.f; m.eosK2 = e.K2; m.eosK3 = e.K3;
            }

    // ---- RHT concrete (simplified: no cap, no Lode-angle dependence, no P-alpha compaction) ----
    // [R99] Riedel, Thoma, Hiermaier & Schmolinske, 9th ISIEMS (1999); defaults for 35 MPa concrete as
    // listed by Borrvall & Riedel, 8th European LS-DYNA Conf. (2011): A = 1.6, N = 0.61, residual 1.6 / 0.61,
    // D1 = 0.04, D2 = 1.0, EPM = 0.01, ft* = 0.1. Rate: (1 + C ln(rate / 3e-5)), C ~ beta_c = 4 / (20 + 3 fc[MPa]).
    for (Material& m : v)
        if (m.name == "Concrete (C40)") {
            m.damageModel = 3; m.ssA = 1.6f; m.ssN = 0.61f; m.ssB = 1.6f; m.ssM = 0.61f;
            m.ssC = 4.f / (20.f + 3.f * 40.f); m.ssRateRef = 3e-5f; m.ssFracMax = 0.f;
            m.ssHEL = 40e6f; m.ssPHEL = 40e6f; m.ssTensile = 4e6f;
            m.crushD1 = 0.04f; m.crushD2 = 1.0f; m.crushEfMin = 0.01f;
        }
    return v;
}

} // namespace

MaterialDB::MaterialDB() { loadDefaults(); }

void MaterialDB::loadDefaults() {
    std::vector<Material> custom;
    for (const Material& m : mats_)
        if (!m.builtin) custom.push_back(m);
    mats_ = builtinMaterials();
    for (const Material& m : custom) add(m);
}

int MaterialDB::find(const std::string& name) const {
    for (int i = 0; i < (int)mats_.size(); ++i)
        if (mats_[i].name == name) return i;
    return -1;
}

int MaterialDB::add(const Material& m) {
    const int existing = find(m.name);
    if (existing >= 0) { mats_[existing] = m; return existing; }
    mats_.push_back(m);
    return (int)mats_.size() - 1;
}

void MaterialDB::remove(int i) {
    if (i >= 0 && i < (int)mats_.size()) mats_.erase(mats_.begin() + i);
}

Material MaterialDB::defaultFor(const std::string& name) const {
    for (const Material& m : builtinMaterials())
        if (m.name == name) return m;
    const int i = find(name);
    return i >= 0 ? mats_[i] : Material{};
}

// ---------------------------------------------------------------------------
// Morse fit. With lattice shells x_k (NN units), counts n_k and a force-shifted
// potential, the energy per atom at scale s is U(s) = 1/2 sum n_k phi_s(s x_k).
// Conditions at s = 1: U'(1) = 0 (equilibrium), U(1) = -Ecoh, and
// K = U''(1) / (9 Omega) (bulk modulus). D cancels in U''/U, so solve rho0 from
// equilibrium for a given alpha, then alpha from the K/Ecoh ratio.
// ---------------------------------------------------------------------------
namespace {

struct Sums { double U, dU, d2U; };

Sums latticeSums(const std::vector<std::pair<float, float>>& shells, double alpha, double rho, double xc) {
    auto e1f = [&](double x) { return std::exp(-alpha * (x - rho)); };
    const double ec = e1f(xc);
    const double phic = ec * ec - 2.0 * ec;
    const double dphic = 2.0 * alpha * (ec - ec * ec);
    Sums s{0, 0, 0};
    for (const auto& sh : shells) {
        const double x = sh.first, n = sh.second;
        if (x >= xc) break;
        const double e = e1f(x);
        const double phi = e * e - 2.0 * e - phic - (x - xc) * dphic;
        const double dphi = 2.0 * alpha * (e - e * e) - dphic;
        const double d2phi = 2.0 * alpha * alpha * (2.0 * e * e - e);
        s.U += 0.5 * n * phi;
        s.dU += 0.5 * n * x * dphi;
        s.d2U += 0.5 * n * x * x * d2phi;
    }
    return s;
}

bool solveRho(const std::vector<std::pair<float, float>>& shells, double alpha, double xc, double& rho) {
    double lo = 0.5, hi = xc - 1e-3;
    double flo = latticeSums(shells, alpha, lo, xc).dU, fhi = latticeSums(shells, alpha, hi, xc).dU;
    if (flo * fhi > 0) return false;
    for (int it = 0; it < 80; ++it) {
        const double mid = 0.5 * (lo + hi);
        const double fm = latticeSums(shells, alpha, mid, xc).dU;
        if ((fm > 0) == (flo > 0)) { lo = mid; flo = fm; } else { hi = mid; }
    }
    rho = 0.5 * (lo + hi);
    return true;
}

} // namespace

double morseLatticeEnergy(const LatticeDef& lat, double D, double a, double r0, double rnn) {
    const double alpha = a * rnn, rho = r0 / rnn;
    return D * latticeSums(lat.shells, alpha, rho, kMorseCutoffFactor).U;
}

double morseEquilibriumSpacing(const LatticeDef& lat, double D, double a, double r0) {
    double lo = 0.5 * r0, hi = 1.6 * r0;
    const double g = 0.5 * (std::sqrt(5.0) - 1.0);
    double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo);
    double f1 = morseLatticeEnergy(lat, D, a, r0, x1), f2 = morseLatticeEnergy(lat, D, a, r0, x2);
    for (int it = 0; it < 100; ++it) {
        if (f1 < f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); f1 = morseLatticeEnergy(lat, D, a, r0, x1); }
        else { lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); f2 = morseLatticeEnergy(lat, D, a, r0, x2); }
    }
    return 0.5 * (lo + hi);
}

static void finishMorse(MorseParams& p, const LatticeDef& lat, double atomMassKg) {
    const double alpha = p.a * p.rnn, rho = p.r0 / p.rnn;
    double kSum = 0;
    for (const auto& sh : lat.shells) {
        if (sh.first >= kMorseCutoffFactor) break;
        const double e = std::exp(-alpha * (sh.first - rho));
        kSum += sh.second * std::fabs(2.0 * alpha * alpha * (2.0 * e * e - e));
    }
    const double k = std::max(1e-30, kSum * p.D / (p.rnn * p.rnn)); // N/m
    p.atomMass = atomMassKg;
    p.dtStable = 0.2 / std::sqrt(k / atomMassKg);
    p.rc = kMorseCutoffFactor * p.rnn;
    p.ok = true;
}

MorseParams fitMorse(const Material& m, const LatticeDef& lat) {
    MorseParams p;
    if (!lat.valid || lat.shells.empty()) return p;
    if (m.useCustomPotential) {
        p.D = m.morseDepthEV * kElectronVolt;
        p.a = m.morseAlphaPerA * 1e10;
        p.r0 = m.morseR0A * 1e-10;
        p.rnn = morseEquilibriumSpacing(lat, p.D, p.a, p.r0);
        finishMorse(p, lat, m.atomicMass * kAmu);
        return p;
    }
    const double omega = m.atomVolume();
    const double rnn = std::cbrt(omega / lat.volumePerSite);
    const double ecoh = std::max(0.05f, m.cohesiveEnergyEV) * kElectronVolt;
    const double target = 9.0 * omega * std::max(1e6f, m.bulkModulus) / ecoh; // U''/(-U)
    const double xc = kMorseCutoffFactor;

    auto ratioFor = [&](double alpha, double& rhoOut) -> double {
        if (!solveRho(lat.shells, alpha, xc, rhoOut)) return -1;
        const Sums s = latticeSums(lat.shells, alpha, rhoOut, xc);
        if (s.U >= 0) return -1;
        return s.d2U / -s.U;
    };

    // R(alpha) increases with alpha; scan for a bracket, then bisect.
    double aLo = 0, aHi = 0, rLo = 0, rHi = 0, rho = 1;
    double prevA = -1, prevR = -1;
    for (double a = 0.6; a <= 30.0; a *= 1.15) {
        double rr; const double R = ratioFor(a, rr);
        if (R < 0) continue;
        if (prevR >= 0 && (prevR - target) * (R - target) <= 0) { aLo = prevA; rLo = prevR; aHi = a; rHi = R; break; }
        prevA = a; prevR = R;
    }
    double alpha;
    if (aHi > 0) {
        for (int it = 0; it < 60; ++it) {
            const double mid = 0.5 * (aLo + aHi);
            double rr; const double R = ratioFor(mid, rr);
            if (R < 0) break;
            if ((R - target) * (rLo - target) > 0) { aLo = mid; rLo = R; } else { aHi = mid; rHi = R; }
        }
        alpha = 0.5 * (aLo + aHi);
    } else {
        // Out of range: take the closest feasible value (rare: exotic custom materials).
        alpha = prevA > 0 ? prevA : 4.0;
    }
    if (!solveRho(lat.shells, alpha, xc, rho)) return p;
    const Sums s = latticeSums(lat.shells, alpha, rho, xc);
    if (s.U >= 0) return p;

    p.D = ecoh / -s.U;
    p.a = alpha / rnn;
    p.r0 = rho * rnn;
    p.rnn = rnn;
    finishMorse(p, lat, m.atomicMass * kAmu);
    return p;
}

} // namespace ap
