#include "Routing.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <queue>
#include <tuple>
#include <sstream>
#include <unordered_map>

namespace circuit {

namespace {

constexpr int kH = 0, kV = 1;

struct GNet {
    int net;
    std::vector<int> cells;   // unique pin gcells (Prim order)
    std::vector<int> edges;
    int bbox = 0;             // half-perimeter in gcells
};

class GlobalRouter {
public:
    GlobalRouter(Design& d, const GlobalRouteOptions& o) : d_(d), o_(o) {}

    bool run(RouteMetrics& m, std::string& log);

private:
    Design& d_;
    const GlobalRouteOptions& o_;
    int nx_ = 0, ny_ = 0;
    double size_ = 0, x0_ = 0, y0_ = 0;
    std::vector<float> cap_, use_, hist_;          // per edge id (2*cell + dir)
    std::vector<std::vector<float>> capL_, useL_;  // per metal layer, per edge id
    std::vector<GNet> nets_;
    float pf_ = 1.f;
    // A* scratch
    std::vector<float> dist_;
    std::vector<int> prevEdge_, stamp_, treeStamp_;
    int curStamp_ = 0, curTree_ = 0;

    int cellAt(double x, double y) const {
        const int cx = std::clamp((int)((x - x0_) / size_), 0, nx_ - 1);
        const int cy = std::clamp((int)((y - y0_) / size_), 0, ny_ - 1);
        return cy * nx_ + cx;
    }
    float edgeCost(int e) const {
        const float over = use_[e] + 1.f - cap_[e];
        const float pen = over > 0 ? 1.f + pf_ * over : 1.f;
        return (1.f + hist_[e]) * pen;
    }
    void addUse(const std::vector<int>& edges, float s) { for (int e : edges) use_[e] += s; }
    // edge between neighbouring cells a and b
    int edgeBetween(int a, int b) const {
        if (b == a + 1) return 2 * a + kH;
        if (a == b + 1) return 2 * b + kH;
        if (b == a + nx_) return 2 * a + kV;
        return 2 * b + kV;
    }
    void lPath(int a, int b, bool hFirst, std::vector<int>& out) const {
        int ax = a % nx_, ay = a / nx_;
        const int bx = b % nx_, by = b / nx_;
        auto stepX = [&]() { while (ax != bx) { const int nxp = ax + (bx > ax ? 1 : -1); out.push_back(edgeBetween(ay * nx_ + ax, ay * nx_ + nxp)); ax = nxp; } };
        auto stepY = [&]() { while (ay != by) { const int nyp = ay + (by > ay ? 1 : -1); out.push_back(edgeBetween(ay * nx_ + ax, nyp * nx_ + ax)); ay = nyp; } };
        if (hFirst) { stepX(); stepY(); } else { stepY(); stepX(); }
    }
    void routeNetPattern(GNet& n);
    bool routeNetMaze(GNet& n, int margin);
    void buildGrid();
    void buildNets();
    void layerAssign();
};

void GlobalRouter::buildGrid() {
    const Technology& t = *d_.tech;
    size_ = o_.gcellRows * t.rowHeight;
    x0_ = d_.die.x0;
    y0_ = d_.die.y0;
    nx_ = std::max(2, (int)std::ceil(d_.die.w() / size_));
    ny_ = std::max(2, (int)std::ceil(d_.die.h() / size_));
    const size_t ne = size_t(nx_) * ny_ * 2;
    cap_.assign(ne, 0.f);
    use_.assign(ne, 0.f);
    hist_.assign(ne, 0.f);
    capL_.assign(t.metals.size(), std::vector<float>(ne, 0.f));
    useL_.assign(t.metals.size(), std::vector<float>(ne, 0.f));
    for (int L = 0; L < (int)t.metals.size(); ++L) {
        const MetalLayer& ml = t.metals[L];
        if (ml.routeFraction <= 0) continue;
        const float tracks = float(std::floor(size_ / ml.pitch) * ml.routeFraction);
        const int dir = ml.dir == LayerDir::Horizontal ? kH : kV;
        for (int y = 0; y < ny_; ++y)
            for (int x = 0; x < nx_; ++x) {
                if (dir == kH && x == nx_ - 1) continue;
                if (dir == kV && y == ny_ - 1) continue;
                capL_[L][2 * (size_t(y) * nx_ + x) + dir] = tracks;
            }
    }
    // Power straps block the tracks they cover on their layer.
    for (const PowerStripe& ps : d_.power) {
        const int L = ps.layer;
        if (L <= 0 || L >= (int)t.metals.size()) continue;
        const MetalLayer& ml = t.metals[L];
        if (ml.dir == LayerDir::Horizontal) {
            const int gy = std::clamp((int)((0.5 * (ps.r.y0 + ps.r.y1) - y0_) / size_), 0, ny_ - 1);
            const float blocked = float(std::ceil(ps.r.h() / ml.pitch) + 1);
            for (int x = 0; x < nx_ - 1; ++x) {
                float& c = capL_[L][2 * (size_t(gy) * nx_ + x) + kH];
                c = std::max(0.f, c - blocked);
            }
        } else {
            const int gx = std::clamp((int)((0.5 * (ps.r.x0 + ps.r.x1) - x0_) / size_), 0, nx_ - 1);
            const float blocked = float(std::ceil(ps.r.w() / ml.pitch) + 1);
            for (int y = 0; y < ny_ - 1; ++y) {
                float& c = capL_[L][2 * (size_t(y) * nx_ + gx) + kV];
                c = std::max(0.f, c - blocked);
            }
        }
    }
    for (size_t e = 0; e < ne; ++e)
        for (size_t L = 0; L < capL_.size(); ++L) cap_[e] += capL_[L][e];
    dist_.assign(size_t(nx_) * ny_, 0.f);
    prevEdge_.assign(size_t(nx_) * ny_, -1);
    stamp_.assign(size_t(nx_) * ny_, 0);
    treeStamp_.assign(size_t(nx_) * ny_, 0);
}

void GlobalRouter::buildNets() {
    nets_.clear();
    for (int n = 0; n < (int)d_.nets.size(); ++n) {
        const Net& net = d_.nets[n];
        if (net.pins.size() < 2) continue;
        std::vector<int> cells;
        for (const PinRef& p : net.pins) {
            const Point q = d_.pinPos(p);
            cells.push_back(cellAt(q.x, q.y));
        }
        std::sort(cells.begin(), cells.end());
        cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
        GNet g;
        g.net = n;
        if (cells.size() > 1) {
            // Prim order on Manhattan distance (rectilinear MST)
            std::vector<int> order{cells[0]};
            std::vector<char> in(cells.size(), 0);
            in[0] = 1;
            std::vector<int> best(cells.size(), 1 << 30);
            int last = 0;
            for (size_t k = 1; k < cells.size(); ++k) {
                int pick = -1;
                for (size_t j = 0; j < cells.size(); ++j) {
                    if (in[j]) continue;
                    const int dd = std::abs(cells[j] % nx_ - cells[last] % nx_) + std::abs(cells[j] / nx_ - cells[last] / nx_);
                    best[j] = std::min(best[j], dd);
                    if (pick < 0 || best[j] < best[pick]) pick = (int)j;
                }
                in[pick] = 1;
                last = pick;
                order.push_back(cells[pick]);
            }
            cells.swap(order);
        }
        int xa = 1 << 30, xb = -1, ya = 1 << 30, yb = -1;
        for (int c : cells) { xa = std::min(xa, c % nx_); xb = std::max(xb, c % nx_); ya = std::min(ya, c / nx_); yb = std::max(yb, c / nx_); }
        g.bbox = (xb - xa) + (yb - ya);
        g.cells = cells;
        nets_.push_back(std::move(g));
    }
    // Route clock nets first, then short nets before long ones.
    std::stable_sort(nets_.begin(), nets_.end(), [&](const GNet& a, const GNet& b) {
        const bool ca = d_.nets[a.net].isClock, cb = d_.nets[b.net].isClock;
        if (ca != cb) return ca;
        return a.bbox < b.bbox;
    });
}

void GlobalRouter::routeNetPattern(GNet& n) {
    n.edges.clear();
    if (n.cells.size() < 2) return;
    ++curTree_;
    std::vector<int> treeCells{n.cells[0]};
    treeStamp_[n.cells[0]] = curTree_;
    for (size_t k = 1; k < n.cells.size(); ++k) {
        // connect to the nearest tree cell with the cheaper of the two L shapes
        const int c = n.cells[k];
        int nearest = treeCells[0], bd = 1 << 30;
        for (int tc : treeCells) {
            const int dd = std::abs(tc % nx_ - c % nx_) + std::abs(tc / nx_ - c / nx_);
            if (dd < bd) { bd = dd; nearest = tc; }
        }
        std::vector<int> p1, p2;
        lPath(nearest, c, true, p1);
        lPath(nearest, c, false, p2);
        float c1 = 0, c2 = 0;
        for (int e : p1) c1 += edgeCost(e);
        for (int e : p2) c2 += edgeCost(e);
        const std::vector<int>& p = c1 <= c2 ? p1 : p2;
        // walk the path from the tree; keep only edges that reach new cells
        int cur = nearest;
        for (int e : p) {
            const int a = e / 2, b = (e % 2 == kH) ? a + 1 : a + nx_;
            const int next = (cur == a) ? b : a;
            if (treeStamp_[next] != curTree_) {
                n.edges.push_back(e);
                treeStamp_[next] = curTree_;
                treeCells.push_back(next);
            }
            cur = next;
        }
    }
    std::sort(n.edges.begin(), n.edges.end());
    n.edges.erase(std::unique(n.edges.begin(), n.edges.end()), n.edges.end());
    addUse(n.edges, 1.f);
}

bool GlobalRouter::routeNetMaze(GNet& n, int margin) {
    n.edges.clear();
    if (n.cells.size() < 2) return true;
    int xa = 1 << 30, xb = -1, ya = 1 << 30, yb = -1;
    for (int c : n.cells) { xa = std::min(xa, c % nx_); xb = std::max(xb, c % nx_); ya = std::min(ya, c / nx_); yb = std::max(yb, c / nx_); }
    xa = std::max(0, xa - margin); ya = std::max(0, ya - margin);
    xb = std::min(nx_ - 1, xb + margin); yb = std::min(ny_ - 1, yb + margin);
    ++curTree_;
    treeStamp_[n.cells[0]] = curTree_;
    using QE = std::pair<float, int>;
    for (size_t k = 1; k < n.cells.size(); ++k) {
        const int src = n.cells[k];
        if (treeStamp_[src] == curTree_) continue;
        const int tx = n.cells[k - 1] % nx_, ty = n.cells[k - 1] / nx_; // heuristic target (MST neighbour)
        ++curStamp_;
        std::priority_queue<QE, std::vector<QE>, std::greater<QE>> pq;
        dist_[src] = 0;
        stamp_[src] = curStamp_;
        prevEdge_[src] = -1;
        pq.push({0.f, src});
        int reached = -1;
        while (!pq.empty()) {
            const auto [f, c] = pq.top();
            pq.pop();
            if (treeStamp_[c] == curTree_) { reached = c; break; }
            const int cx = c % nx_, cy = c / nx_;
            const float dc = dist_[c];
            if (f - (std::abs(cx - tx) + std::abs(cy - ty)) * 0.5f > dc + 1e-3f) continue; // stale
            const int nb[4] = {cx + 1 <= xb ? c + 1 : -1, cx - 1 >= xa ? c - 1 : -1, cy + 1 <= yb ? c + nx_ : -1,
                               cy - 1 >= ya ? c - nx_ : -1};
            for (int q : nb) {
                if (q < 0) continue;
                const int e = edgeBetween(c, q);
                if (cap_[e] <= 0) continue;
                const float nd = dc + edgeCost(e);
                if (stamp_[q] != curStamp_ || nd < dist_[q]) {
                    stamp_[q] = curStamp_;
                    dist_[q] = nd;
                    prevEdge_[q] = e;
                    const int qx = q % nx_, qy = q / nx_;
                    pq.push({nd + (std::abs(qx - tx) + std::abs(qy - ty)) * 0.5f, q});
                }
            }
        }
        if (reached < 0) return false;
        // back-trace and add to the tree
        int c = reached;
        while (c != src) {
            const int e = prevEdge_[c];
            n.edges.push_back(e);
            const int a = e / 2, b = (e % 2 == kH) ? a + 1 : a + nx_;
            c = (c == a) ? b : a;
            treeStamp_[c] = curTree_;
        }
        treeStamp_[src] = curTree_;
    }
    std::sort(n.edges.begin(), n.edges.end());
    n.edges.erase(std::unique(n.edges.begin(), n.edges.end()), n.edges.end());
    addUse(n.edges, 1.f);
    return true;
}

void GlobalRouter::layerAssign() {
    const Technology& t = *d_.tech;
    std::vector<int> hLayers, vLayers;
    for (int L = 0; L < (int)t.metals.size(); ++L) {
        if (t.metals[L].routeFraction <= 0) continue;
        (t.metals[L].dir == LayerDir::Horizontal ? hLayers : vLayers).push_back(L);
    }
    d_.groutes.assign(d_.nets.size(), {});
    for (GNet& n : nets_) {
        GRouteNet& gr = d_.groutes[n.net];
        gr.edges = n.edges;
        gr.edgeLayer.assign(n.edges.size(), 0);
        // runs: contiguous edges of one direction in one row/column
        std::vector<int> order(n.edges.size());
        for (size_t k = 0; k < order.size(); ++k) order[k] = (int)k;
        auto keyOf = [&](int k, int& dir, int& line, int& pos) {
            const int e = n.edges[k], c = e / 2;
            dir = e % 2;
            line = dir == kH ? c / nx_ : c % nx_;
            pos = dir == kH ? c % nx_ : c / nx_;
        };
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            int da, la, pa, db, lb, pb;
            keyOf(a, da, la, pa);
            keyOf(b, db, lb, pb);
            return std::tie(da, la, pa) < std::tie(db, lb, pb);
        });
        // longer nets prefer the upper layers
        const int pref = n.bbox > 40 ? 2 : (n.bbox > 10 ? 1 : 0);
        size_t k = 0;
        while (k < order.size()) {
            int dir, line, pos;
            keyOf(order[k], dir, line, pos);
            size_t j = k + 1;
            int lastPos = pos;
            while (j < order.size()) {
                int d2, l2, p2;
                keyOf(order[j], d2, l2, p2);
                if (d2 != dir || l2 != line || p2 != lastPos + 1) break;
                lastPos = p2;
                ++j;
            }
            const std::vector<int>& cands = dir == kH ? hLayers : vLayers;
            int chosen = cands.empty() ? 0 : cands[std::min<int>(pref, (int)cands.size() - 1)];
            float bestRatio = 1e30f;
            for (int ci = 0; ci < (int)cands.size(); ++ci) {
                const int L = cands[(ci + std::min<int>(pref, (int)cands.size() - 1)) % cands.size()];
                float worst = 0;
                for (size_t q = k; q < j; ++q) {
                    const int e = n.edges[order[q]];
                    const float c = capL_[L][e];
                    worst = std::max(worst, c > 0 ? (useL_[L][e] + 1) / c : 1e9f);
                }
                if (worst <= 1.f) { chosen = L; bestRatio = worst; break; }
                if (worst < bestRatio) { bestRatio = worst; chosen = L; }
            }
            for (size_t q = k; q < j; ++q) {
                gr.edgeLayer[order[q]] = chosen;
                useL_[chosen][n.edges[order[q]]] += 1;
            }
            k = j;
        }
    }
}

bool GlobalRouter::run(RouteMetrics& m, std::string& log) {
    buildGrid();
    buildNets();
    for (GNet& n : nets_) routeNetPattern(n);
    auto overflowStats = [&](size_t& total, size_t& edges, double& maxc) {
        total = 0; edges = 0; maxc = 0;
        for (size_t e = 0; e < cap_.size(); ++e) {
            if (cap_[e] > 0) maxc = std::max(maxc, double(use_[e] / cap_[e]));
            const float o = use_[e] - cap_[e];
            if (o > 0 && (cap_[e] > 0 || use_[e] > 0)) { total += (size_t)std::ceil(o); ++edges; }
        }
    };
    size_t total, edges;
    double maxc;
    overflowStats(total, edges, maxc);
    std::ostringstream os;
    os << "  initial (pattern) routing: overflow " << total << " on " << edges << " edges\n";
    int it = 0;
    for (it = 1; it <= o_.maxIterations && total > 0; ++it) {
        pf_ = 1.f + 0.6f * it;
        for (size_t e = 0; e < cap_.size(); ++e) {
            const float o = use_[e] - cap_[e];
            if (o > 0) hist_[e] += 0.4f * o;
        }
        int ripped = 0;
        for (GNet& n : nets_) {
            bool bad = false;
            for (int e : n.edges)
                if (use_[e] > cap_[e]) { bad = true; break; }
            if (!bad) continue;
            addUse(n.edges, -1.f);
            if (!routeNetMaze(n, 3 + it / 3)) routeNetPattern(n);
            ++ripped;
        }
        overflowStats(total, edges, maxc);
        if (it <= 3 || it % 5 == 0) os << "  rrr iter " << it << ": rerouted " << ripped << " nets, overflow " << total << "\n";
    }
    layerAssign();
    // publish grid for heatmaps
    GRGrid& g = d_.grid;
    g.nx = nx_; g.ny = ny_; g.size = size_; g.x0 = x0_; g.y0 = y0_;
    g.capH.assign(size_t(nx_) * ny_, 0.f); g.capV.assign(size_t(nx_) * ny_, 0.f);
    g.useH.assign(size_t(nx_) * ny_, 0.f); g.useV.assign(size_t(nx_) * ny_, 0.f);
    double wl = 0;
    size_t routed = 0;
    for (int c = 0; c < nx_ * ny_; ++c) {
        g.capH[c] = cap_[2 * c + kH]; g.useH[c] = use_[2 * c + kH];
        g.capV[c] = cap_[2 * c + kV]; g.useV[c] = use_[2 * c + kV];
    }
    for (const GNet& n : nets_) { wl += n.edges.size() * size_; routed += n.edges.empty() ? 0 : 1; }
    m.wirelength = wl;
    m.overflow = total;
    m.overflowEdges = edges;
    m.maxCongestion = maxc;
    m.iterations = std::max(0, it - 1);
    m.routedNets = routed;
    d_.globalRouted = true;
    d_.detailRouted = false;
    d_.wires.assign(d_.nets.size(), {});
    d_.vias.assign(d_.nets.size(), {});
    os.setf(std::ios::fixed);
    os.precision(1);
    os << "global_route: grid " << nx_ << " x " << ny_ << " gcells (" << size_ << " um), " << routed << " nets, "
       << m.iterations << " rip-up rounds, overflow " << total << " (" << edges << " edges), max congestion "
       << 100 * maxc << "%, wirelength " << wl << " um\n";
    log += os.str();
    return true;
}

// ---------------------------------------------------------------------------
// Detailed routing
// ---------------------------------------------------------------------------
struct Run {
    int net, layer, dir, line, s, e; // gcells [s, e] along the run direction
    double track = 0;                // y for horizontal runs, x for vertical runs
    double lo = 0, hi = 0;           // extent along the run (um)
};

} // namespace

bool globalRoute(Design& d, const GlobalRouteOptions& o, RouteMetrics& m, std::string& log) {
    if (!d.detailPlaced && !d.globalPlaced) { log += "error: place the design before global_route\n"; return false; }
    for (const Port& p : d.ports)
        if (!p.placed) { log += "warning: unplaced IO pins (run place_pins)\n"; break; }
    GlobalRouter r(d, o);
    return r.run(m, log);
}

bool detailedRoute(Design& d, RouteMetrics& m, std::string& log) {
    if (!d.globalRouted || !d.grid.valid()) { log += "error: run global_route first\n"; return false; }
    const Technology& t = *d.tech;
    const GRGrid& g = d.grid;
    const int nx = g.nx, ny = g.ny;
    d.wires.assign(d.nets.size(), {});
    d.vias.assign(d.nets.size(), {});
    std::vector<Run> runs;
    std::vector<std::vector<int>> netRuns(d.nets.size());
    for (int n = 0; n < (int)d.nets.size(); ++n) {
        if (n >= (int)d.groutes.size()) break;
        const GRouteNet& gr = d.groutes[n];
        std::vector<int> order(gr.edges.size());
        for (size_t k = 0; k < order.size(); ++k) order[k] = (int)k;
        auto key = [&](int k) {
            const int e = gr.edges[k], c = e / 2, dir = e % 2;
            const int line = dir == kH ? c / nx : c % nx, pos = dir == kH ? c % nx : c / nx;
            return std::make_tuple(gr.edgeLayer[k], dir, line, pos);
        };
        std::sort(order.begin(), order.end(), [&](int a, int b) { return key(a) < key(b); });
        size_t k = 0;
        while (k < order.size()) {
            auto [L, dir, line, pos] = key(order[k]);
            size_t j = k + 1;
            int last = pos;
            while (j < order.size()) {
                auto [L2, d2, l2, p2] = key(order[j]);
                if (L2 != L || d2 != dir || l2 != line || p2 != last + 1) break;
                last = p2;
                ++j;
            }
            Run r{n, L, dir, line, pos, last + 1};
            netRuns[n].push_back((int)runs.size());
            runs.push_back(r);
            k = j;
        }
    }
    // ---- track assignment (left-edge algorithm per panel) ----
    // ---- pin access plan (before track assignment, so it can be planned around) ----
    // Every pin drops on M2 to a horizontal track of its net in its gcell: the net's
    // H run if one passes there, otherwise a one-gcell M3 jog to the V run, or an M3
    // strap for nets local to one gcell. Jogs/straps are "mini runs" that take part
    // in track assignment; M2 tracks used by drops are blocked for M2 vertical runs.
    struct Access { int net; Point p; int startLayer; int cx, cy; int target; int vrun; };
    std::vector<Access> access;
    const int numRegular = (int)runs.size();
    const double m2pitch = t.metals[1].pitch;
    auto m2track = [&](double x) { return (int)std::lround((x - 0.5 * m2pitch) / m2pitch); };
    std::unordered_map<int64_t, std::vector<int>> m2Blocked; // (column, m2 track) -> gcell rows
    auto blockKey = [](int col, int track) { return (int64_t(col) << 32) ^ int64_t(uint32_t(track)); };
    for (int n = 0; n < (int)d.nets.size(); ++n) {
        const Net& net = d.nets[n];
        if (net.pins.size() < 2) continue;
        std::vector<int>& ids = netRuns[n];
        int strap = -1;
        for (const PinRef& p : net.pins) {
            Access a;
            a.net = n;
            a.p = d.pinPos(p);
            a.startLayer = p.isPort() ? d.ports[p.pin].layer : 0;
            a.cx = std::clamp((int)((a.p.x - g.x0) / g.size), 0, nx - 1);
            a.cy = std::clamp((int)((a.p.y - g.y0) / g.size), 0, ny - 1);
            a.target = -1;
            a.vrun = -1;
            for (int id : ids) {
                if (id >= numRegular) continue;
                const Run& r = runs[id];
                if (r.dir == kH && r.line == a.cy && a.cx >= r.s && a.cx <= r.e) { a.target = id; break; }
                if (r.dir == kV && r.line == a.cx && a.cy >= r.s && a.cy <= r.e && a.vrun < 0) a.vrun = id;
            }
            if (a.target < 0) {
                if (a.vrun >= 0 || !ids.empty()) { // jog on M3 to the vertical run
                    if (a.vrun < 0) a.vrun = ids[0];
                    Run jog{n, 2, kH, a.cy, a.cx, a.cx};
                    a.target = (int)runs.size();
                    runs.push_back(jog);
                } else { // local net: one M3 strap shared by all pins
                    if (strap < 0) {
                        Run s{n, 2, kH, a.cy, a.cx, a.cx};
                        strap = (int)runs.size();
                        runs.push_back(s);
                    }
                    runs[strap].s = std::min(runs[strap].s, a.cx);
                    runs[strap].e = std::max(runs[strap].e, a.cx);
                    a.target = strap;
                }
            }
            m2Blocked[blockKey(a.cx, m2track(a.p.x))].push_back(a.cy);
            access.push_back(a);
        }
        if (strap >= 0) ids.push_back(strap);
    }
    // Preferred track position of each horizontal run: the mean y of the pins that drop
    // onto it, so M2 drops stay short (mostly inside the pin's own row).
    std::vector<double> prefSum(runs.size(), 0.0);
    std::vector<int> prefCnt(runs.size(), 0);
    for (const Access& a : access) { prefSum[a.target] += a.p.y; ++prefCnt[a.target]; }
    // ---- track assignment (left-edge algorithm per panel; vertical layers first) ----
    std::map<std::pair<int, int>, std::vector<int>> panels;
    for (int i = 0; i < (int)runs.size(); ++i) panels[{runs[i].layer, runs[i].line}].push_back(i);
    size_t trackOverflow = 0;
    for (int pass = 0; pass < 2; ++pass)
        for (auto& [key, ids] : panels) {
            const int L = key.first, line = key.second;
            const MetalLayer& ml = t.metals[L];
            const bool horiz = ml.dir == LayerDir::Horizontal;
            if (horiz != (pass == 1)) continue;
            const double lo = (horiz ? g.y0 : g.x0) + line * g.size, hi = lo + g.size;
            std::vector<double> tracks;
            for (double c = std::ceil((lo - 0.5 * ml.pitch) / ml.pitch) * ml.pitch + 0.5 * ml.pitch; c < hi - 1e-9; c += ml.pitch) {
                bool blocked = false;
                for (const PowerStripe& ps : d.power)
                    if (ps.layer == L && (horiz ? (c > ps.r.y0 - ml.spacing && c < ps.r.y1 + ml.spacing)
                                                : (c > ps.r.x0 - ml.spacing && c < ps.r.x1 + ml.spacing))) { blocked = true; break; }
                if (!blocked && c >= lo) tracks.push_back(c);
            }
            if (tracks.empty()) tracks.push_back(0.5 * (lo + hi));
            std::sort(ids.begin(), ids.end(), [&](int a, int b) { return runs[a].s < runs[b].s; });
            std::vector<int> trackEnd(tracks.size(), -1000000);
            auto pinBlocked = [&](size_t k, const Run& r) {
                if (L != 1) return false;
                auto it = m2Blocked.find(blockKey(line, m2track(tracks[k])));
                if (it == m2Blocked.end()) return false;
                for (int row : it->second)
                    if (row >= r.s && row <= r.e) return true;
                return false;
            };
            for (int id : ids) {
                Run& r = runs[id];
                int pick = -1;
                if (horiz && prefCnt[id] > 0) { // free track nearest to the run's pins
                    const double want = prefSum[id] / prefCnt[id];
                    double best = 1e30;
                    for (size_t k = 0; k < tracks.size(); ++k)
                        if (trackEnd[k] < r.s && std::fabs(tracks[k] - want) < best) { best = std::fabs(tracks[k] - want); pick = (int)k; }
                }
                if (pick < 0)
                    for (size_t k = 0; k < tracks.size(); ++k)
                        if (trackEnd[k] < r.s && !pinBlocked(k, r)) { pick = (int)k; break; }
                if (pick < 0)
                    for (size_t k = 0; k < tracks.size(); ++k)
                        if (trackEnd[k] < r.s) { pick = (int)k; break; }
                if (pick < 0) {
                    ++trackOverflow;
                    pick = (int)(std::min_element(trackEnd.begin(), trackEnd.end()) - trackEnd.begin());
                }
                trackEnd[pick] = r.e;
                r.track = tracks[pick];
            }
        }
    // ---- geometry: extents, junction vias, pin access ----
    auto cellCenter = [&](int idx) { return (idx + 0.5) * g.size; };
    for (int i = 0; i < (int)runs.size(); ++i) {
        Run& r = runs[i];
        const double base = r.dir == kH ? g.x0 : g.y0;
        if (i < numRegular) { r.lo = base + cellCenter(r.s); r.hi = base + cellCenter(r.e); }
        else { r.lo = 1e30; r.hi = -1e30; } // mini runs: extents come from their pins
    }
    auto addVias = [&](int net, int la, int lb, double x, double y) {
        if (la > lb) std::swap(la, lb);
        for (int L = la; L < lb; ++L) d.vias[net].push_back({L, x, y});
    };
    for (int n = 0; n < (int)d.nets.size(); ++n) {
        auto& ids = netRuns[n];
        for (int a : ids)
            for (int b : ids) {
                if (a >= numRegular || b >= numRegular) continue;
                Run& A = runs[a];
                Run& B = runs[b];
                if (A.dir != kH || B.dir != kV) continue;
                if (B.line < A.s || B.line > A.e || A.line < B.s || A.line > B.e) continue;
                A.lo = std::min(A.lo, B.track);
                A.hi = std::max(A.hi, B.track);
                B.lo = std::min(B.lo, A.track);
                B.hi = std::max(B.hi, A.track);
                addVias(n, A.layer, B.layer, B.track, A.track);
            }
    }
    for (const Access& a : access) {
        Run& r = runs[a.target];
        const int n = a.net;
        if (a.startLayer < 1) addVias(n, a.startLayer, 1, a.p.x, a.p.y);
        else if (a.startLayer > 1) addVias(n, 1, a.startLayer, a.p.x, a.p.y);
        d.wires[n].push_back({1, a.p.x, a.p.y, a.p.x, r.track});
        addVias(n, 1, r.layer, a.p.x, r.track);
        r.lo = std::min(r.lo, a.p.x);
        r.hi = std::max(r.hi, a.p.x);
        if (a.target >= numRegular && a.vrun >= 0) { // jog: reach the vertical run's track
            Run& v = runs[a.vrun];
            r.lo = std::min(r.lo, v.track);
            r.hi = std::max(r.hi, v.track);
            v.lo = std::min(v.lo, r.track);
            v.hi = std::max(v.hi, r.track);
            addVias(n, r.layer, v.layer, v.track, r.track);
        }
    }
    size_t viaCount = 0;
    for (int i = 0; i < (int)runs.size(); ++i) {
        const Run& r = runs[i];
        if (r.lo > r.hi) continue;
        if (r.dir == kH) d.wires[r.net].push_back({r.layer, r.lo, r.track, r.hi, r.track});
        else d.wires[r.net].push_back({r.layer, r.track, r.lo, r.track, r.hi});
    }
    for (const auto& v : d.vias) viaCount += v.size();
    // ---- DRC: shorts / spacing between different nets on the same layer ----
    struct Shape { double x0, y0, x1, y1; int net; };
    std::vector<std::vector<Shape>> layerShapes(t.metals.size());
    for (int n = 0; n < (int)d.nets.size(); ++n) {
        for (const WireSeg& w : d.wires[n]) {
            const double hw = 0.5 * t.metals[w.layer].width;
            layerShapes[w.layer].push_back({std::min(w.x0, w.x1) - hw, std::min(w.y0, w.y1) - hw, std::max(w.x0, w.x1) + hw,
                                            std::max(w.y0, w.y1) + hw, n});
        }
    }
    size_t shorts = 0, spacing = 0;
    std::vector<size_t> layerShorts(t.metals.size(), 0);
    const double bin = 2.0;
    for (size_t L = 0; L < layerShapes.size(); ++L) {
        const auto& shp = layerShapes[L];
        if (shp.empty()) continue;
        const double sp = t.metals[L].spacing;
        std::unordered_map<int64_t, std::vector<int>> buckets;
        auto keyOf = [&](int ix, int iy) { return (int64_t(ix) << 32) ^ int64_t(uint32_t(iy)); };
        for (int i = 0; i < (int)shp.size(); ++i) {
            const Shape& s = shp[i];
            for (int ix = (int)std::floor(s.x0 / bin); ix <= (int)std::floor(s.x1 / bin); ++ix)
                for (int iy = (int)std::floor(s.y0 / bin); iy <= (int)std::floor(s.y1 / bin); ++iy) buckets[keyOf(ix, iy)].push_back(i);
        }
        std::vector<std::pair<int, int>> seen;
        for (auto& kv : buckets) {
            const auto& v = kv.second;
            for (size_t a = 0; a < v.size(); ++a)
                for (size_t b = a + 1; b < v.size(); ++b) {
                    const Shape& A = shp[v[a]];
                    const Shape& B = shp[v[b]];
                    if (A.net == B.net) continue;
                    const double gx = std::max(A.x0, B.x0) - std::min(A.x1, B.x1);
                    const double gy = std::max(A.y0, B.y0) - std::min(A.y1, B.y1);
                    if (gx < 0 && gy < 0) seen.push_back({std::min(v[a], v[b]), std::max(v[a], v[b]) * 2});
                    else if (std::max(gx, gy) < sp && std::min(gx, gy) < 0) seen.push_back({std::min(v[a], v[b]), std::max(v[a], v[b]) * 2 + 1});
                }
        }
        std::sort(seen.begin(), seen.end());
        seen.erase(std::unique(seen.begin(), seen.end()), seen.end());
        for (auto& s : seen) {
            if (s.second & 1) ++spacing;
            else { ++shorts; ++layerShorts[L]; }
        }
    }
    double wl = 0;
    for (auto& ws : d.wires)
        for (const WireSeg& w : ws) wl += std::fabs(w.x1 - w.x0) + std::fabs(w.y1 - w.y0);
    m.wirelength = wl;
    m.vias = viaCount;
    m.shorts = shorts;
    m.spacing = spacing;
    d.detailRouted = true;
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(1);
    os << "detailed_route: " << runs.size() << " track segments, " << viaCount << " vias, wirelength " << wl << " um, "
       << trackOverflow << " panel track overflows; DRC: " << shorts << " shorts (";
    for (size_t L = 0; L < layerShorts.size(); ++L)
        if (layerShorts[L]) os << t.metals[L].name << ":" << layerShorts[L] << " ";
    os << "), " << spacing << " spacing violations\n";
    log += os.str();
    return true;
}

} // namespace circuit
