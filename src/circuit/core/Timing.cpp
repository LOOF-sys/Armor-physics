#include "Timing.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <cstdio>
#include <limits>
#include <sstream>
#include <unordered_map>

namespace circuit {

namespace {

constexpr double kNegInf = -1e30, kPosInf = 1e30;

struct NetRC {
    std::vector<double> sinkDelay; // per pin index of the net (0 for the driver)
    double wireCap = 0;            // fF
};

// Elmore delay on the routed gcell tree (per-layer R/C), or a star estimate.
NetRC computeRC(const Design& d, int n) {
    const Technology& t = *d.tech;
    const Net& net = d.nets[n];
    NetRC rc;
    rc.sinkDelay.assign(net.pins.size(), 0.0);
    if (net.driver < 0 || net.pins.size() < 2) return rc;
    const Point drv = d.pinPos(net.pins[net.driver]);
    const double rAvg = 0.5 * (t.metals[1].resPerUm + t.metals[2].resPerUm);
    const double cAvg = 0.5 * (t.metals[1].capPerUm + t.metals[2].capPerUm);
    bool placed = true;
    for (const PinRef& p : net.pins)
        if (p.isPort() ? !d.ports[p.pin].placed : !d.insts[p.inst].placed) { placed = false; break; }
    if (!placed) {
        rc.wireCap = 0.5 * (net.pins.size() - 1); // wire-load model before placement
        return rc;
    }
    const bool routed = d.globalRouted && n < (int)d.groutes.size() && !d.groutes[n].edges.empty();
    if (routed) {
        const GRGrid& g = d.grid;
        const GRouteNet& gr = d.groutes[n];
        std::unordered_map<int, std::vector<std::pair<int, int>>> adj; // cell -> (neighbour, layer)
        for (size_t k = 0; k < gr.edges.size(); ++k) {
            const int e = gr.edges[k], a = e / 2, b = (e % 2 == 0) ? a + 1 : a + g.nx;
            const int L = gr.edgeLayer.empty() ? 2 : gr.edgeLayer[k];
            adj[a].push_back({b, L});
            adj[b].push_back({a, L});
        }
        auto cellOf = [&](const Point& p) {
            const int cx = std::clamp((int)((p.x - g.x0) / g.size), 0, g.nx - 1);
            const int cy = std::clamp((int)((p.y - g.y0) / g.size), 0, g.ny - 1);
            return cy * g.nx + cx;
        };
        const int root = cellOf(drv);
        std::unordered_map<int, double> load;
        for (size_t k = 0; k < net.pins.size(); ++k)
            if ((int)k != net.driver) load[cellOf(d.pinPos(net.pins[k]))] += d.pinCap(net.pins[k]);
        std::unordered_map<int, int> parent, parentLayer;
        std::vector<int> order{root};
        parent[root] = -1;
        for (size_t q = 0; q < order.size(); ++q) {
            const int c = order[q];
            for (auto& nb : adj[c])
                if (!parent.count(nb.first)) { parent[nb.first] = c; parentLayer[nb.first] = nb.second; order.push_back(nb.first); }
        }
        std::unordered_map<int, double> cdown, delay;
        for (int k = (int)order.size() - 1; k >= 0; --k) {
            const int c = order[k];
            cdown[c] += load.count(c) ? load[c] : 0.0;
            const int p = parent[c];
            if (p >= 0) cdown[p] += cdown[c] + g.size * t.metals[parentLayer[c]].capPerUm;
        }
        delay[root] = 0;
        for (size_t k = 1; k < order.size(); ++k) {
            const int c = order[k];
            const MetalLayer& ml = t.metals[parentLayer[c]];
            const double R = g.size * ml.resPerUm, C = g.size * ml.capPerUm;
            delay[c] = delay[parent[c]] + R * (0.5 * C + cdown[c]);
            rc.wireCap += C;
        }
        for (size_t k = 0; k < net.pins.size(); ++k) {
            if ((int)k == net.driver) continue;
            const Point sp = d.pinPos(net.pins[k]);
            const int c = cellOf(sp);
            const double local = (std::fabs(sp.x - drv.x) < g.size && std::fabs(sp.y - drv.y) < g.size)
                                     ? (std::fabs(sp.x - drv.x) + std::fabs(sp.y - drv.y)) : 0.0;
            if (delay.count(c)) rc.sinkDelay[k] = delay[c] + local * rAvg * (0.5 * local * cAvg + d.pinCap(net.pins[k]));
            else {
                const double L = std::fabs(sp.x - drv.x) + std::fabs(sp.y - drv.y);
                rc.sinkDelay[k] = L * rAvg * (0.5 * L * cAvg + d.pinCap(net.pins[k]));
            }
        }
        rc.wireCap += 0.5 * g.size * cAvg; // local wiring inside the driver gcell
        return rc;
    }
    // star estimate from the half-perimeter
    rc.wireCap = d.netHpwl(n) * cAvg;
    for (size_t k = 0; k < net.pins.size(); ++k) {
        if ((int)k == net.driver) continue;
        const Point sp = d.pinPos(net.pins[k]);
        const double L = std::fabs(sp.x - drv.x) + std::fabs(sp.y - drv.y);
        rc.sinkDelay[k] = L * rAvg * (0.5 * L * cAvg + d.pinCap(net.pins[k]));
    }
    return rc;
}

std::string ns(double ps) {
    char b[32];
    std::snprintf(b, sizeof b, "%8.3f", ps * 1e-3);
    return b;
}

} // namespace

PinRef Timer::pinOf(int n) const {
    if (n >= portBase_) return {-1, n - portBase_};
    const auto it = std::upper_bound(pinBase_.begin(), pinBase_.end(), n) - 1;
    const int inst = (int)(it - pinBase_.begin());
    return {inst, n - *it};
}

void Timer::update(const Design& d) {
    d_ = &d;
    valid_ = false;
    sum_ = TimingSummary{};
    const Technology& t = *d.tech;
    const int ni = (int)d.insts.size();
    pinBase_.assign(ni, 0);
    int cnt = 0;
    for (int i = 0; i < ni; ++i) { pinBase_[i] = cnt; cnt += (int)d.insts[i].conn.size(); }
    portBase_ = cnt;
    nodes_ = cnt + (int)d.ports.size();

    // ---- parasitics ----
    std::vector<NetRC> rc(d.nets.size());
    load_.assign(d.nets.size(), 0.0);
    for (int n = 0; n < (int)d.nets.size(); ++n) {
        rc[n] = computeRC(d, n);
        double c = rc[n].wireCap;
        for (size_t k = 0; k < d.nets[n].pins.size(); ++k)
            if ((int)k != d.nets[n].driver) c += d.pinCap(d.nets[n].pins[k]);
        load_[n] = c;
    }
    // ---- graph (CSR) ----
    struct E { int from, to; int kind; double wire; int inst; };
    std::vector<E> edges;
    for (int n = 0; n < (int)d.nets.size(); ++n) {
        const Net& net = d.nets[n];
        if (net.driver < 0) continue;
        const int u = node(net.pins[net.driver]);
        for (size_t k = 0; k < net.pins.size(); ++k)
            if ((int)k != net.driver) edges.push_back({u, node(net.pins[k]), 0, rc[n].sinkDelay[k], -1});
    }
    for (int i = 0; i < ni; ++i) {
        const LibCell& c = t.cells[d.insts[i].cell];
        const int out = c.outputPin();
        if (c.func == CellFunc::Comb) {
            for (int p = 0; p < c.numInputs; ++p) edges.push_back({pinBase_[i] + p, pinBase_[i] + out, 1, 0, i});
        } else if (c.func == CellFunc::Dff) {
            edges.push_back({pinBase_[i] + 1, pinBase_[i] + out, 1, 0, i});
        }
    }
    estart_.assign(nodes_ + 1, 0);
    for (const E& e : edges) ++estart_[e.from + 1];
    for (int k = 0; k < nodes_; ++k) estart_[k + 1] += estart_[k];
    eto_.assign(edges.size(), 0);
    edelay_.assign(edges.size(), 0.0);
    std::vector<int> ekind(edges.size()), einst(edges.size());
    std::vector<double> ewire(edges.size());
    std::vector<int> indeg(nodes_, 0);
    {
        std::vector<int> cur(estart_.begin(), estart_.end() - 1);
        for (const E& e : edges) {
            const int k = cur[e.from]++;
            eto_[k] = e.to; ekind[k] = e.kind; ewire[k] = e.wire; einst[k] = e.inst;
            ++indeg[e.to];
        }
    }
    // ---- forward propagation ----
    arr_.assign(nodes_, kNegInf);
    slew_.assign(nodes_, 0.0);
    pred_.assign(nodes_, -1);
    const bool prop = d.clock.propagated;
    const int clkNet = d.clockNet();
    std::vector<int> topo;
    topo.reserve(nodes_);
    std::vector<int> stack;
    for (int v = 0; v < nodes_; ++v) {
        if (indeg[v]) continue;
        stack.push_back(v);
        if (v >= portBase_) {
            const Port& p = d.ports[v - portBase_];
            if (p.dir == PinDirection::Input) {
                arr_[v] = (p.net == clkNet) ? 0.0 : d.clock.inputDelay;
                slew_[v] = 10.0;
            }
        }
    }
    auto isClockPin = [&](int v) {
        if (v >= portBase_) return false;
        const PinRef p = pinOf(v);
        return t.cells[d.insts[p.inst].cell].pins[p.pin].clock;
    };
    while (!stack.empty()) {
        const int u = stack.back();
        stack.pop_back();
        topo.push_back(u);
        if (!prop && isClockPin(u)) { arr_[u] = 0; slew_[u] = 20; pred_[u] = -1; }
        for (int k = estart_[u]; k < estart_[u + 1]; ++k) {
            const int v = eto_[k];
            double delay, s;
            if (ekind[k] == 0) {
                delay = ewire[k];
                s = std::sqrt(slew_[u] * slew_[u] + (2.2 * delay) * (2.2 * delay));
            } else {
                const LibCell& c = t.cells[d.insts[einst[k]].cell];
                const int outNet = d.insts[einst[k]].conn[c.outputPin()];
                const double cl = outNet >= 0 ? load_[outNet] : 0.0;
                delay = c.delay(cl, slew_[u]);
                s = c.slew(cl);
            }
            edelay_[k] = delay;
            if (arr_[u] > kNegInf && arr_[u] + delay > arr_[v]) {
                arr_[v] = arr_[u] + delay;
                pred_[v] = u;
            }
            slew_[v] = std::max(slew_[v], s);
            if (--indeg[v] == 0) stack.push_back(v);
        }
    }
    sum_.loops = nodes_ - (int)topo.size();

    // ---- endpoints / required ----
    const double period = d.clock.period;
    req_.assign(nodes_, kPosInf);
    endpoints_.clear();
    endReq_.clear();
    std::vector<double> ckLat;
    for (int i = 0; i < ni; ++i) {
        const LibCell& c = t.cells[d.insts[i].cell];
        if (c.func != CellFunc::Dff) continue;
        const int ck = pinBase_[i] + 1, dn = pinBase_[i];
        const double cap = prop ? std::max(0.0, arr_[ck]) : 0.0;
        ckLat.push_back(cap);
        if (arr_[dn] <= kNegInf) continue;
        req_[dn] = std::min(req_[dn], period + cap - c.setup);
        endpoints_.push_back(dn);
    }
    for (int p = 0; p < (int)d.ports.size(); ++p) {
        const Port& pt = d.ports[p];
        if (pt.dir != PinDirection::Output) continue;
        const int v = portBase_ + p;
        if (arr_[v] <= kNegInf) continue;
        req_[v] = std::min(req_[v], period - d.clock.outputDelay);
        endpoints_.push_back(v);
    }
    for (int k = (int)topo.size() - 1; k >= 0; --k) {
        const int u = topo[k];
        for (int e = estart_[u]; e < estart_[u + 1]; ++e) {
            const int v = eto_[e];
            if (req_[v] < kPosInf) req_[u] = std::min(req_[u], req_[v] - edelay_[e]);
        }
    }
    sum_.period = period;
    sum_.propagated = prop;
    sum_.worstSlack = kPosInf;
    for (int v : endpoints_) {
        const double s = req_[v] - arr_[v];
        sum_.worstSlack = std::min(sum_.worstSlack, s);
        if (s < 0) { sum_.tns += s; ++sum_.violations; }
    }
    sum_.endpoints = (int)endpoints_.size();
    if (endpoints_.empty()) sum_.worstSlack = 0;
    sum_.wns = std::min(0.0, sum_.worstSlack);
    const double critical = period - sum_.worstSlack;
    sum_.fmaxMHz = critical > 0 ? 1e6 / critical : 0;
    if (!ckLat.empty()) {
        sum_.maxLatency = *std::max_element(ckLat.begin(), ckLat.end());
        sum_.minLatency = *std::min_element(ckLat.begin(), ckLat.end());
        sum_.skew = sum_.maxLatency - sum_.minLatency;
        sum_.clockSinks = (int)ckLat.size();
    }
    // per-instance delays for simulation
    instDelay_.assign(ni, 10.0);
    for (int i = 0; i < ni; ++i) {
        const LibCell& c = t.cells[d.insts[i].cell];
        const int out = d.insts[i].conn.empty() ? -1 : d.insts[i].conn[c.outputPin()];
        const double cl = out >= 0 ? load_[out] : 0.0;
        if (c.func == CellFunc::Comb || c.func == CellFunc::Dff) instDelay_[i] = std::max(1.0, c.delay(cl, 15.0));
    }
    valid_ = true;
}

double Timer::pinSlack(const PinRef& p) const {
    if (!valid_) return 0;
    if (!p.isPort() && (p.inst < 0 || p.inst >= (int)pinBase_.size())) return kPosInf;
    if (p.isPort() && p.pin >= (int)(nodes_ - portBase_)) return kPosInf;
    const int v = node(p);
    if (v < 0 || v >= nodes_ || arr_[v] <= kNegInf || req_[v] >= kPosInf) return kPosInf;
    return req_[v] - arr_[v];
}

std::vector<TimingPath> Timer::worstPaths(int count) const {
    std::vector<TimingPath> out;
    if (!valid_) return out;
    const Design& d = *d_;
    const Technology& t = *d.tech;
    std::vector<int> ends = endpoints_;
    std::sort(ends.begin(), ends.end(), [&](int a, int b) { return req_[a] - arr_[a] < req_[b] - arr_[b]; });
    for (int k = 0; k < (int)ends.size() && k < count; ++k) {
        const int e = ends[k];
        TimingPath tp;
        tp.endpoint = pinOf(e);
        tp.arrival = arr_[e];
        tp.required = req_[e];
        tp.slack = req_[e] - arr_[e];
        std::vector<int> chain;
        int v = e;
        while (v >= 0) {
            chain.push_back(v);
            if (v < portBase_) {
                const PinRef p = pinOf(v);
                if (t.cells[d.insts[p.inst].cell].pins[p.pin].clock) break; // start at the launching flop
            }
            v = pred_[v];
        }
        std::reverse(chain.begin(), chain.end());
        tp.startpoint = pinOf(chain.front());
        tp.startIsFlop = !tp.startpoint.isPort();
        tp.launchLatency = tp.startIsFlop ? std::max(0.0, arr_[chain.front()]) : 0.0;
        tp.endIsFlop = !tp.endpoint.isPort();
        if (tp.endIsFlop) {
            const LibCell& c = t.cells[d.insts[tp.endpoint.inst].cell];
            tp.setup = c.setup;
            tp.captureLatency = tp.required - d.clock.period + c.setup;
        } else {
            tp.outputDelay = d.clock.outputDelay;
        }
        double prev = chain.empty() ? 0 : arr_[chain.front()];
        for (int n : chain) {
            PathPoint pp;
            pp.pin = pinOf(n);
            pp.time = arr_[n];
            pp.incr = arr_[n] - prev;
            prev = arr_[n];
            pp.slew = slew_[n];
            int net = -1;
            if (pp.pin.isPort()) {
                net = d.ports[pp.pin.pin].net;
                pp.isOutput = d.ports[pp.pin.pin].dir == PinDirection::Input;
            } else {
                net = d.insts[pp.pin.inst].conn[pp.pin.pin];
                pp.isOutput = t.cells[d.insts[pp.pin.inst].cell].pins[pp.pin.pin].dir == PinDirection::Output;
            }
            if (pp.isOutput && net >= 0) { pp.cap = load_[net]; pp.fanout = (int)d.nets[net].pins.size() - 1; }
            tp.points.push_back(pp);
        }
        out.push_back(std::move(tp));
    }
    return out;
}

std::vector<int> Timer::criticalNets() const {
    std::vector<int> nets;
    if (!valid_) return nets;
    const auto paths = worstPaths(1);
    if (paths.empty()) return nets;
    const Design& d = *d_;
    for (const PathPoint& p : paths[0].points) {
        const int n = p.pin.isPort() ? d.ports[p.pin.pin].net : d.insts[p.pin.inst].conn[p.pin.pin];
        if (n >= 0 && (nets.empty() || nets.back() != n)) nets.push_back(n);
    }
    return nets;
}

std::string Timer::reportChecks(int count) const {
    if (!valid_) return "No timing data (run link_design / create_clock first).\n";
    const Design& d = *d_;
    const Technology& t = *d.tech;
    const std::string clk = d.clock.port.empty() ? "clk" : d.clock.port;
    std::ostringstream os;
    const auto paths = worstPaths(count);
    if (paths.empty()) return "No constrained paths.\n";
    for (const TimingPath& p : paths) {
        auto desc = [&](const PinRef& r, bool start) {
            if (r.isPort())
                return d.ports[r.pin].name + (start ? " (input port clocked by " : " (output port clocked by ") + clk + ")";
            return d.insts[r.inst].name + " (rising edge-triggered flip-flop clocked by " + clk + ")";
        };
        os << "Startpoint: " << desc(p.startpoint, true) << "\n";
        os << "Endpoint: " << desc(p.endpoint, false) << "\n";
        os << "Path Group: " << clk << "\nPath Type: max\n\n";
        os << "    Delay      Time   Description\n";
        os << "-----------------------------------------------------------------------\n";
        os << ns(0) << "  " << ns(0) << "   clock " << clk << " (rise edge)\n";
        os << ns(p.launchLatency) << "  " << ns(p.launchLatency) << "   clock network delay ("
           << (d.clock.propagated ? "propagated" : "ideal") << ")\n";
        if (!p.startIsFlop) os << ns(d.clock.inputDelay) << "  " << ns(p.launchLatency + d.clock.inputDelay) << "   input external delay\n";
        for (size_t k = 0; k < p.points.size(); ++k) {
            const PathPoint& q = p.points[k];
            std::string name, cell;
            if (q.pin.isPort()) { name = d.ports[q.pin.pin].name; cell = d.ports[q.pin.pin].dir == PinDirection::Input ? "in" : "out"; }
            else { name = d.pinName(q.pin); cell = t.cells[d.insts[q.pin.inst].cell].name; }
            os << ns(k == 0 ? 0 : q.incr) << "  " << ns(q.time) << " ^ " << name << " (" << cell << ")";
            if (q.isOutput && q.fanout > 0) {
                char b[64];
                std::snprintf(b, sizeof b, "   [fo %d, %.1f fF]", q.fanout, q.cap);
                os << b;
            }
            os << "\n";
        }
        os << "            " << ns(p.arrival) << "   data arrival time\n\n";
        os << ns(d.clock.period) << "  " << ns(d.clock.period) << "   clock " << clk << " (rise edge)\n";
        if (p.endIsFlop) {
            os << ns(p.captureLatency) << "  " << ns(d.clock.period + p.captureLatency) << "   clock network delay ("
               << (d.clock.propagated ? "propagated" : "ideal") << ")\n";
            os << ns(-p.setup) << "  " << ns(p.required) << "   library setup time\n";
        } else {
            os << ns(-p.outputDelay) << "  " << ns(p.required) << "   output external delay\n";
        }
        os << "            " << ns(p.required) << "   data required time\n";
        os << "-----------------------------------------------------------------------\n";
        os << "            " << ns(p.required) << "   data required time\n";
        os << "            " << ns(-p.arrival) << "   data arrival time\n";
        os << "-----------------------------------------------------------------------\n";
        os << "            " << ns(p.slack) << "   slack (" << (p.slack >= 0 ? "MET" : "VIOLATED") << ")\n\n\n";
    }
    return os.str();
}

std::string Timer::reportClockSkew() const {
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(3);
    os << "Clock " << (d_ && !d_->clock.port.empty() ? d_->clock.port : "clk") << " (" << sum_.clockSinks << " sinks, "
       << (sum_.propagated ? "propagated" : "ideal") << ")\n";
    os << "  latency max " << sum_.maxLatency * 1e-3 << " ns, min " << sum_.minLatency * 1e-3 << " ns\n";
    os << "  skew " << sum_.skew * 1e-3 << " ns\n";
    return os.str();
}

PowerReport Timer::power(const Design& d) const {
    PowerReport r;
    const Technology& t = *d.tech;
    const double f = d.clock.period > 0 ? 1e12 / d.clock.period : 1e9;
    r.freqMHz = f * 1e-6;
    const double v2 = t.vdd * t.vdd;
    bool sim = false;
    auto activity = [&](int n) {
        const Net& net = d.nets[n];
        if (net.activity >= 0) { sim = true; return net.activity; }
        return net.isClock ? 2.0 : 0.2;
    };
    for (int n = 0; n < (int)d.nets.size(); ++n) {
        const double c = n < (int)load_.size() ? load_[n] : 0.0;
        const double p = 0.5 * activity(n) * f * c * 1e-15 * v2 * 1e6; // uW
        r.switching += p;
        if (d.nets[n].isClock) r.clock += p;
        else r.combinational += p;
    }
    for (const Instance& inst : d.insts) {
        const LibCell& c = t.cells[inst.cell];
        r.leakage += c.leakage * 1e-3;
        if (c.func == CellFunc::Comb || c.func == CellFunc::Dff) {
            const int out = inst.conn[c.outputPin()];
            const double a = out >= 0 ? activity(out) : 0.0;
            double p = a * f * c.energy * 1e-15 * 1e6;
            if (c.func == CellFunc::Dff) p += 0.5 * 2.0 * f * c.energy * 1e-15 * 1e6; // clock pin toggles
            r.internal += p;
            if (inst.clockTree) r.clock += p;
            else if (c.func == CellFunc::Dff) r.sequential += p;
            else r.combinational += p;
        }
    }
    r.fromSimulation = sim;
    return r;
}

std::string Timer::reportPower(const Design& d) const {
    const PowerReport p = power(d);
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(3);
    os << "Power report @ " << p.freqMHz << " MHz, " << d.tech->vdd << " V ("
       << (p.fromSimulation ? "activity from simulation" : "default activity 0.2, clock 2.0") << ")\n";
    os << "Group                  uW\n";
    os << "------------------------------\n";
    os << "Clock network     " << std::setw(12) << p.clock << "\n";
    os << "Sequential        " << std::setw(12) << p.sequential << "\n";
    os << "Combinational     " << std::setw(12) << p.combinational << "\n";
    os << "------------------------------\n";
    os << "Switching         " << std::setw(12) << p.switching << "\n";
    os << "Internal          " << std::setw(12) << p.internal << "\n";
    os << "Leakage           " << std::setw(12) << p.leakage << "\n";
    os << "Total             " << std::setw(12) << p.total() << " uW\n";
    return os.str();
}

} // namespace circuit
