// Technology: metal stack, vias, placement site and the standard-cell library.
// The built-in "edu45" library is a teaching library loosely modelled on the
// open Nangate45 / sky130 kits (similar site, pitches and cell set) with a
// single-transition linear delay model ("NLDM-lite").
//
// Units used throughout circuitcore: distance um, time ps, capacitance fF,
// resistance kOhm (so kOhm * fF = ps), power uW, energy fJ.
#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace circuit {

enum class LayerDir : uint8_t { Horizontal, Vertical };

struct MetalLayer {
    std::string name;     // M1..M6
    LayerDir dir;
    double pitch;         // um
    double width;         // um
    double spacing;       // um (minimum)
    double resPerUm;      // kOhm/um
    double capPerUm;      // fF/um
    double routeFraction; // share of tracks available to signal routing
    int gdsLayer;
    uint32_t color;       // 0xAABBGGRR
};

struct ViaLayer {
    std::string name;     // V12..V56 (connects metal i and i+1)
    double size;          // um (square cut)
    double res;           // kOhm
    int gdsLayer;
};

enum class PinDirection : uint8_t { Input, Output };

struct LibPin {
    std::string name;
    PinDirection dir = PinDirection::Input;
    double cap = 0;       // fF
    double x = 0, y = 0;  // um, pin centre relative to the cell origin (N orientation)
    bool clock = false;
};

enum class CellFunc : uint8_t { Comb, Dff, TieHi, TieLo, Fill };

struct LibCell {
    std::string name;     // NAND2_X1
    std::string family;   // NAND2
    int drive = 1;
    CellFunc func = CellFunc::Comb;
    int widthSites = 1;
    double width = 0, height = 0, area = 0;
    std::vector<LibPin> pins; // inputs first, single output last
    int numInputs = 0;
    uint8_t truth = 0;    // bit k = output for input combination k (input i = bit i of k)
    // delay = d0 + rDrive * Cload + kSlew * slewIn ; slewOut = s0 + 2 * rDrive * Cload
    double d0 = 0, rDrive = 0, kSlew = 0.15, s0 = 6;
    double setup = 0, hold = 0;   // ps (DFF; the clock->Q delay is d0)
    double leakage = 0;           // nW
    double energy = 0;            // fJ internal energy per output transition
    bool isBuffer = false, isInverter = false;

    int outputPin() const { return (int)pins.size() - 1; }
    double delay(double cload, double slewIn) const { return d0 + rDrive * cload + kSlew * slewIn; }
    double slew(double cload) const { return s0 + 2.0 * rDrive * cload; }
    bool eval(unsigned inputs) const { return (truth >> (inputs & 7u)) & 1u; }
    int findPin(const std::string& n) const;
};

struct Technology {
    std::string name;
    double siteWidth = 0.19, rowHeight = 1.4, vdd = 1.1;
    std::vector<MetalLayer> metals;  // index 0 = M1
    std::vector<ViaLayer> vias;      // index i connects metals i and i+1
    std::vector<LibCell> cells;

    int findCell(const std::string& name) const;
    // Cell of a family with the closest drive strength >= drive (or the strongest).
    int cellFor(const std::string& family, int drive = 1) const;
    int findLayer(const std::string& name) const;
};

const Technology& defaultTechnology();

} // namespace circuit
