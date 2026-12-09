#pragma once
#include "Design.h"
#include <string>

namespace circuit {

bool writeDef(const Design& d, const std::string& path, std::string& log);
bool writeVerilog(const Design& d, const std::string& path, std::string& log);
// Binary GDSII stream: one structure per used library cell (outline + M1 pins and
// labels), a top structure with cell references (FS rows mirrored), routed wires as
// PATH elements, vias, power straps and labelled IO pins.
// Layers: M1..M6 = 11,13,..21, vias 12..20, cell/die outline 235.
bool writeGds(const Design& d, const std::string& path, std::string& log);

struct GdsCheck {
    bool ok = false;
    std::string error, libName, topName;
    int structures = 0, boundaries = 0, paths = 0, srefs = 0, texts = 0, records = 0;
    double userUnit = 0, dbUnitMeters = 0;
};
// Parses a GDSII file record by record and validates the stream structure, units
// and that every referenced structure is defined.
GdsCheck checkGds(const std::string& path);

} // namespace circuit
