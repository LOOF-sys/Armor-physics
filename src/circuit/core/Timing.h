// Static timing analysis (setup, single max corner) and power estimation.
#pragma once
#include "Design.h"
#include <string>
#include <vector>

namespace circuit {

struct PathPoint {
    PinRef pin;
    double incr = 0, time = 0, slew = 0, cap = 0; // ps / fF
    int fanout = 0;
    bool isOutput = false;   // driver pin (point after a cell arc)
};

struct TimingPath {
    std::vector<PathPoint> points;
    PinRef startpoint, endpoint;
    double arrival = 0, required = 0, slack = 0;
    double launchLatency = 0, captureLatency = 0, setup = 0, outputDelay = 0;
    bool startIsFlop = false, endIsFlop = false;
};

struct TimingSummary {
    double period = 0;
    double wns = 0, tns = 0, worstSlack = 0;  // wns/tns <= 0
    int endpoints = 0, violations = 0;
    double maxLatency = 0, minLatency = 0, skew = 0;
    int clockSinks = 0;
    bool propagated = false;
    double fmaxMHz = 0;
    int loops = 0;           // pins left unordered by combinational loops
};

struct PowerReport {
    double switching = 0, internal = 0, leakage = 0; // uW
    double clock = 0, sequential = 0, combinational = 0;
    double freqMHz = 0;
    bool fromSimulation = false;
    double total() const { return switching + internal + leakage; }
};

class Timer {
public:
    void update(const Design& d);
    bool valid() const { return valid_; }
    const TimingSummary& summary() const { return sum_; }
    std::vector<TimingPath> worstPaths(int count) const;
    std::string reportChecks(int count) const;
    std::string reportClockSkew() const;
    PowerReport power(const Design& d) const;
    std::string reportPower(const Design& d) const;
    // nets on the worst path (for highlighting)
    std::vector<int> criticalNets() const;
    double netLoad(int net) const { return net < (int)load_.size() ? load_[net] : 0; }
    double pinSlack(const PinRef& p) const;
    // cell arc delay of an instance (for logic simulation), ps
    double instDelay(int inst) const { return inst < (int)instDelay_.size() ? instDelay_[inst] : 10.0; }

private:
    const Design* d_ = nullptr;
    bool valid_ = false;
    std::vector<int> pinBase_;
    int portBase_ = 0, nodes_ = 0;
    std::vector<double> arr_, req_, slew_;
    std::vector<int> pred_;
    std::vector<int> estart_, eto_;
    std::vector<double> edelay_;
    std::vector<double> load_;          // per net
    std::vector<double> instDelay_;
    std::vector<int> endpoints_;
    std::vector<double> endReq_;
    TimingSummary sum_;
    int node(const PinRef& p) const { return p.isPort() ? portBase_ + p.pin : pinBase_[p.inst] + p.pin; }
    PinRef pinOf(int n) const;
};

} // namespace circuit
