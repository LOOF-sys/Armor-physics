#pragma once
#include "Design.h"
#include <string>

namespace circuit {

struct FloorplanOptions {
    double utilization = 0.5;   // cell area / core area
    double aspectRatio = 1.0;   // core height / width
    double coreMargin = 6.0;    // um between core and die edge
    bool explicitDie = false;   // use dieW/dieH instead of utilisation
    double dieW = 0, dieH = 0;
};

bool initializeFloorplan(Design& d, const FloorplanOptions& o, std::string& log);
// Places IO pins on the die edges. With placed cells, pins are ordered by the angle of
// their connected logic around the core centre (keeps nets short); otherwise inputs go
// left/top and outputs right/bottom in name order.
void placePins(Design& d, std::string& log);

} // namespace circuit
