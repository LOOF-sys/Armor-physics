#pragma once
#include "Design.h"
#include <string>

namespace circuit {

struct CtsOptions {
    std::string bufferCell = "BUF_X4";
    std::string rootBuffer = "BUF_X8";
    int maxFanout = 16;       // sinks per leaf buffer (sink clustering size)
    int maxFanoutUpper = 4;   // children per buffer above the leaves (H-tree-like branching)
};

// Builds a buffered clock tree by recursive geometric bisection of the sinks
// (method of means and medians): balanced clusters, one buffer per cluster at the
// cluster centroid, levels built bottom-up to a root buffer driven by the clock port.
bool clockTreeSynthesis(Design& d, const CtsOptions& o, std::string& log);

} // namespace circuit
