#pragma once
#include "Design.h"
#include <string>

namespace circuit {

struct GlobalRouteOptions {
    int maxIterations = 40;     // negotiated-congestion rip-up-and-reroute rounds
    double gcellRows = 3;       // gcell edge = gcellRows * row height
};

struct RouteMetrics {
    double wirelength = 0;      // um
    size_t overflow = 0;        // sum over gcell edges of (usage - capacity)+
    size_t overflowEdges = 0;
    double maxCongestion = 0;   // max usage / capacity
    size_t vias = 0;
    size_t shorts = 0, spacing = 0;
    int iterations = 0;
    size_t routedNets = 0;
};

bool globalRoute(Design& d, const GlobalRouteOptions& o, RouteMetrics& m, std::string& log);
// Track assignment + vias + pin access on top of the global routes, then a DRC pass
// (shorts and spacing between different nets on each layer).
bool detailedRoute(Design& d, RouteMetrics& m, std::string& log);

} // namespace circuit
