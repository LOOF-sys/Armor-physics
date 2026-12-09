#include "Cts.h"
#include "Placement.h"
#include <algorithm>
#include <sstream>

namespace circuit {

namespace {

struct Sink {
    PinRef pin;
    Point pos;
};

void bisect(std::vector<Sink>& s, size_t lo, size_t hi, int maxSize, std::vector<std::pair<size_t, size_t>>& out) {
    if ((int)(hi - lo) <= maxSize) { out.push_back({lo, hi}); return; }
    double x0 = 1e30, x1 = -1e30, y0 = 1e30, y1 = -1e30;
    for (size_t k = lo; k < hi; ++k) {
        x0 = std::min(x0, s[k].pos.x); x1 = std::max(x1, s[k].pos.x);
        y0 = std::min(y0, s[k].pos.y); y1 = std::max(y1, s[k].pos.y);
    }
    const bool byX = (x1 - x0) >= (y1 - y0);
    const size_t mid = lo + (hi - lo) / 2;
    std::nth_element(s.begin() + lo, s.begin() + mid, s.begin() + hi,
                     [&](const Sink& a, const Sink& b) { return byX ? a.pos.x < b.pos.x : a.pos.y < b.pos.y; });
    bisect(s, lo, mid, maxSize, out);
    bisect(s, mid, hi, maxSize, out);
}

void reconnect(Design& d, const PinRef& p, int net) {
    if (p.isPort()) d.ports[p.pin].net = net;
    else d.insts[p.inst].conn[p.pin] = net;
}

} // namespace

bool clockTreeSynthesis(Design& d, const CtsOptions& o, std::string& log) {
    if (!d.detailPlaced && !d.globalPlaced) { log += "error: place the design before clock_tree_synthesis\n"; return false; }
    const int clk = d.clockNet();
    if (clk < 0) { log += "clock_tree_synthesis: no clock net found (create_clock first?)\n"; return false; }
    const Technology& t = *d.tech;
    const int buf = t.findCell(o.bufferCell), root = t.findCell(o.rootBuffer);
    if (buf < 0 || root < 0) { log += "error: unknown CTS buffer cell\n"; return false; }
    removeFillers(d);
    const Net& cn = d.nets[clk];
    std::vector<Sink> sinks;
    for (size_t k = 0; k < cn.pins.size(); ++k)
        if ((int)k != cn.driver) sinks.push_back({cn.pins[k], d.pinPos(cn.pins[k])});
    if (sinks.empty()) { log += "clock_tree_synthesis: clock net has no sinks\n"; return false; }
    Point src{0.5 * (d.die.x0 + d.die.x1), 0.5 * (d.die.y0 + d.die.y1)};
    if (cn.driver >= 0) src = d.pinPos(cn.pins[cn.driver]);

    int level = 0, buffers = 0;
    std::vector<Sink> cur = sinks;
    std::vector<std::pair<int, Point>> toPlace;
    while (true) {
        const int fan = level == 0 ? o.maxFanout : o.maxFanoutUpper;
        if ((int)cur.size() <= 1 && level > 0) break;
        std::vector<std::pair<size_t, size_t>> groups;
        bisect(cur, 0, cur.size(), std::max(2, fan), groups);
        std::vector<Sink> next;
        for (size_t g = 0; g < groups.size(); ++g) {
            Point c{0, 0};
            for (size_t k = groups[g].first; k < groups[g].second; ++k) { c.x += cur[k].pos.x; c.y += cur[k].pos.y; }
            const double n = double(groups[g].second - groups[g].first);
            c.x /= n;
            c.y /= n;
            const std::string name = "clkbuf_" + std::to_string(level) + "_" + std::to_string(g);
            const int inst = d.addInstance("cts/" + name, buf);
            const int net = d.addNet("clknet_" + std::to_string(level) + "_" + std::to_string(g));
            d.nets[net].isClock = true;
            for (size_t k = groups[g].first; k < groups[g].second; ++k) reconnect(d, cur[k].pin, net);
            d.connect(inst, t.cells[buf].outputPin(), net);
            d.insts[inst].clockTree = true;
            toPlace.push_back({inst, c});
            next.push_back({{inst, 0}, c});
            ++buffers;
        }
        cur.swap(next);
        ++level;
        if (cur.size() == 1) break;
    }
    // Root buffer next to the clock source drives the top of the tree.
    Point rootPos{0.5 * (src.x + cur[0].pos.x), 0.5 * (src.y + cur[0].pos.y)};
    rootPos.x = std::clamp(rootPos.x, d.core.x0, d.core.x1);
    rootPos.y = std::clamp(rootPos.y, d.core.y0, d.core.y1);
    const int rinst = d.addInstance("cts/clkbuf_root", root);
    const int rnet = d.addNet("clknet_root");
    d.nets[rnet].isClock = true;
    for (const Sink& s : cur) reconnect(d, s.pin, rnet);
    d.connect(rinst, t.cells[root].outputPin(), rnet);
    d.connect(rinst, 0, clk);
    d.insts[rinst].clockTree = true;
    toPlace.push_back({rinst, rootPos});
    ++buffers;
    d.rebuildConnectivity();

    size_t failed = 0;
    for (auto& tp : toPlace)
        if (!placeIncremental(d, tp.first, tp.second.x, tp.second.y)) ++failed;
    d.ctsDone = true;
    d.clock.propagated = true;
    d.globalRouted = d.detailRouted = false;
    std::ostringstream os;
    os << "clock_tree_synthesis: " << sinks.size() << " sinks, " << buffers << " buffers (" << o.bufferCell << ", root "
       << o.rootBuffer << "), " << level + 1 << " levels";
    if (failed) os << ", " << failed << " buffers could not be legalised";
    os << "\n";
    log += os.str();
    return true;
}

} // namespace circuit
