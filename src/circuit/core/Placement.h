#pragma once
#include "Design.h"
#include <string>

namespace circuit {

struct GlobalPlaceOptions {
    double targetDensity = 0.7;  // bin density the spreading aims for
    int maxIterations = 40;
    double overflowTarget = 0.10; // stop when density overflow falls below this
};

// SimPL-style analytic placement: bound-to-bound quadratic net model solved with
// Jacobi-preconditioned conjugate gradients, alternated with rough legalisation
// (recursive area-proportional bisection) whose result anchors the next solve.
bool globalPlacement(Design& d, const GlobalPlaceOptions& o, std::string& log);

// Abacus row legalisation followed by greedy refinement (adjacent swaps and moves
// into whitespace near each cell's optimal region). Every movable cell ends up on
// a site, inside a row, without overlaps.
bool detailedPlacement(Design& d, std::string& log);

// Places one new cell (e.g. a clock buffer) at the free site closest to (x, y).
bool placeIncremental(Design& d, int inst, double x, double y);

// Fills the remaining row whitespace with FILL cells.
size_t insertFillers(Design& d);
void removeFillers(Design& d);

// Overlap / out-of-row check; returns the number of violations.
size_t checkPlacement(const Design& d, std::string& log);

} // namespace circuit
