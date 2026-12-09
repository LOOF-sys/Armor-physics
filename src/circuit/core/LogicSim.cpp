#include "LogicSim.h"
#include "Timing.h"
#include <algorithm>
#include <cmath>
#include <queue>
#include <random>
#include <sstream>
#include <unordered_map>

namespace circuit {

uint8_t waveValueAt(const Waveform& w, int64_t t) {
    uint8_t v = 0;
    for (const auto& c : w.changes) {
        if (c.first > t) break;
        v = c.second;
    }
    return v;
}

namespace {

struct Ev {
    int64_t t;
    uint64_t seq;
    int net;
    uint8_t v;
    bool forced;
    bool operator>(const Ev& o) const { return t != o.t ? t > o.t : seq > o.seq; }
};

std::string baseName(const std::string& s) {
    const size_t b = s.rfind('[');
    return b == std::string::npos ? s : s.substr(0, b);
}
int bitIndex(const std::string& s) {
    const size_t b = s.rfind('[');
    if (b == std::string::npos) return 0;
    return std::atoi(s.c_str() + b + 1);
}

} // namespace

bool simulate(Design& d, const SimOptions& o, SimResult& r, std::string& log, const Timer* timer) {
    const Technology& t = *d.tech;
    r = SimResult{};
    if (d.insts.empty()) { log += "error: no design\n"; return false; }
    const int nn = (int)d.nets.size(), ni = (int)d.insts.size();
    const int64_t T = std::max<int64_t>(100, (int64_t)std::llround(d.clock.period));
    const int clkNet = d.clockNet();
    std::vector<uint8_t> val(nn, 0), pendVal(nn, 0), pendValid(nn, 0);
    std::vector<uint64_t> netSeq(nn, 0);
    std::vector<uint32_t> toggles(nn, 0);
    std::vector<int64_t> delay(ni, 10);
    const bool useTiming = o.timingDelays && timer && timer->valid();
    for (int i = 0; i < ni; ++i)
        if (useTiming) delay[i] = std::max<int64_t>(1, (int64_t)std::llround(timer->instDelay(i)));
    // sinks per net
    std::vector<std::vector<std::pair<int, int>>> sinks(nn);
    for (int n = 0; n < nn; ++n)
        for (size_t k = 0; k < d.nets[n].pins.size(); ++k) {
            const PinRef& p = d.nets[n].pins[k];
            if ((int)k == d.nets[n].driver || p.isPort()) continue;
            sinks[n].push_back({p.inst, p.pin});
        }
    // waveform capture
    std::vector<int> waveOf(nn, -1);
    auto watch = [&](int net, const std::string& name) {
        if (net < 0 || waveOf[net] >= 0 || (int)r.waves.size() >= o.maxWaveSignals) return;
        waveOf[net] = (int)r.waves.size();
        Waveform w;
        w.name = name;
        w.net = net;
        w.changes.push_back({0, 0});
        r.waves.push_back(w);
    };
    for (const Port& p : d.ports) watch(p.net, p.name);
    for (const std::string& s : o.extraSignals) watch(d.findNet(s), s);
    for (int i = 0; i < ni; ++i)
        if (t.cells[d.insts[i].cell].func == CellFunc::Dff) watch(d.insts[i].conn[2], d.nets[d.insts[i].conn[2]].name);

    std::priority_queue<Ev, std::vector<Ev>, std::greater<Ev>> q;
    uint64_t seq = 0, events = 0;
    auto schedule = [&](int net, uint8_t v, int64_t time) {
        if (net < 0) return;
        if (pendValid[net] ? pendVal[net] == v : val[net] == v) return;
        q.push({time, ++seq, net, v, false});
        pendValid[net] = 1;
        pendVal[net] = v;
        netSeq[net] = seq;
    };
    auto evalInst = [&](int i, int64_t time) {
        const Instance& I = d.insts[i];
        const LibCell& c = t.cells[I.cell];
        if (c.func != CellFunc::Comb) return;
        unsigned in = 0;
        for (int p = 0; p < c.numInputs; ++p)
            if (I.conn[p] >= 0 && val[I.conn[p]]) in |= 1u << p;
        schedule(I.conn[c.outputPin()], c.eval(in) ? 1 : 0, time + delay[i]);
    };
    // initial evaluation
    for (int i = 0; i < ni; ++i) {
        const LibCell& c = t.cells[d.insts[i].cell];
        if (c.func == CellFunc::TieHi) schedule(d.insts[i].conn[c.outputPin()], 1, 0);
        else evalInst(i, 0);
    }
    // stimulus setup
    std::vector<int> inputs; // input port indices (excluding the clock)
    int resetPort = -1;
    bool resetActiveLow = false;
    for (int p = 0; p < (int)d.ports.size(); ++p) {
        const Port& pt = d.ports[p];
        if (pt.dir != PinDirection::Input || pt.net == clkNet || pt.net < 0) continue;
        std::string lname = baseName(pt.name);
        for (char& ch : lname) ch = (char)std::tolower((unsigned char)ch);
        if (lname == "rst" || lname == "reset" || lname == "rst_n" || lname == "reset_n" || lname == "rstn") {
            resetPort = p;
            resetActiveLow = lname.back() == 'n';
            continue;
        }
        inputs.push_back(p);
    }
    std::unordered_map<std::string, const std::vector<uint64_t>*> vec;
    for (const auto& v : o.vectors) vec[v.first] = &v.second;
    std::mt19937 rng(o.seed);
    const int64_t maxEvents = 200000000;
    bool aborted = false;
    auto runUntil = [&](int64_t until) {
        while (!q.empty() && q.top().t < until) {
            const Ev e = q.top();
            q.pop();
            if (!e.forced) {
                if (e.seq != netSeq[e.net]) continue;
                pendValid[e.net] = 0;
            }
            if (val[e.net] == e.v) continue;
            const uint8_t old = val[e.net];
            val[e.net] = e.v;
            ++toggles[e.net];
            ++events;
            if (waveOf[e.net] >= 0) r.waves[waveOf[e.net]].changes.push_back({e.t, e.v});
            for (auto& s : sinks[e.net]) {
                const Instance& I = d.insts[s.first];
                const LibCell& c = t.cells[I.cell];
                if (c.func == CellFunc::Dff) {
                    if (c.pins[s.second].clock && old == 0 && e.v == 1) {
                        const int dn = I.conn[0];
                        schedule(I.conn[2], dn >= 0 ? val[dn] : 0, e.t + delay[s.first]);
                    }
                } else {
                    evalInst(s.first, e.t);
                }
            }
            if ((int64_t)events > maxEvents) { aborted = true; return; }
        }
    };
    for (int k = 0; k < o.cycles && !aborted; ++k) {
        const int64_t t0 = k * T;
        // inputs change at the start of the cycle (half a period before the rising edge)
        uint64_t counter = (uint64_t)k;
        int bit = 0;
        for (int p : inputs) {
            const Port& pt = d.ports[p];
            uint8_t v;
            auto it = vec.find(baseName(pt.name));
            if (it == vec.end()) it = vec.find(pt.name);
            if (it != vec.end()) {
                const auto& vals = *it->second;
                const uint64_t word = vals.empty() ? 0 : vals[std::min<size_t>(k, vals.size() - 1)];
                v = (word >> bitIndex(pt.name)) & 1;
            } else if (o.stimulus == SimOptions::Random) v = rng() & 1;
            else if (o.stimulus == SimOptions::Counter) v = bit < 64 ? (counter >> bit) & 1 : 0;
            else v = 0;
            ++bit;
            q.push({t0, ++seq, pt.net, v, true});
        }
        if (resetPort >= 0) {
            const bool active = k < 2;
            q.push({t0, ++seq, d.ports[resetPort].net, uint8_t(active != resetActiveLow ? 1 : 0), true});
        }
        if (clkNet >= 0) {
            q.push({t0 + T / 2, ++seq, clkNet, 1, true});
            q.push({t0 + T, ++seq, clkNet, 0, true});
        }
        runUntil(t0 + T);
    }
    runUntil(o.cycles * T + 1);
    r.valid = true;
    r.cycles = o.cycles;
    r.period = (double)T;
    r.endTime = o.cycles * T;
    r.events = events;
    r.toggles = toggles;
    for (int n = 0; n < nn; ++n) d.nets[n].activity = o.cycles > 0 ? double(toggles[n]) / o.cycles : 0.0;
    std::ostringstream os;
    os << "simulate: " << o.cycles << " cycles @ " << T * 1e-3 << " ns, " << events << " events, " << r.waves.size()
       << " signals captured, delays " << (useTiming ? "from STA" : "unit (10 ps)");
    if (resetPort >= 0) os << ", reset '" << d.ports[resetPort].name << "' held for 2 cycles";
    if (aborted) os << " (aborted: event limit - oscillating loop?)";
    os << "\n";
    log += os.str();
    return !aborted;
}

} // namespace circuit
