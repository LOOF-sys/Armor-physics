// Flow driver: holds the design state and runs OpenROAD-style Tcl commands
// (read_verilog, link_design, initialize_floorplan, ..., write_gds, run_flow).
#pragma once
#include "Design.h"
#include "LogicSim.h"
#include "Routing.h"
#include "Timing.h"
#include "Verilog.h"
#include <map>
#include <mutex>
#include <string>
#include <vector>

namespace circuit {

struct FlowMetrics {
    bool linked = false;
    std::string top, source;
    size_t cells = 0, flops = 0, nets = 0, ports = 0, fillers = 0, ctsBuffers = 0;
    double cellArea = 0, utilization = 0, dieW = 0, dieH = 0;
    double hpwlGlobal = 0, hpwlDetail = 0;
    RouteMetrics route;
    double wns = 0, tns = 0, worstSlack = 0, fmaxMHz = 0, skew = 0, latency = 0;
    int violations = 0, endpoints = 0;
    PowerReport power;
    std::map<std::string, double> seconds; // per flow step
};

class Flow {
public:
    Flow();
    // Runs a Tcl-style script (one or more commands) and returns its output.
    std::string execute(const std::string& script);

    Design& design() { return design_; }
    const Design& design() const { return design_; }
    VerilogLibrary& library() { return lib_; }
    Timer& timer() { return timer_; }
    const SimResult& simulation() const { return sim_; }
    const FlowMetrics& metrics() const { return metrics_; }
    std::string status() const;                         // command currently running ("" = idle)
    static const std::vector<std::string>& commandNames();
    std::vector<std::string> exampleDesigns() const;    // file names in assets/circuits
    std::string findExample(const std::string& name) const;
    std::string assetDir() const;

private:
    using Args = std::vector<std::string>;
    std::string run(const Args& words, std::string& out);
    std::string evalScript(const std::string& script, std::string& out, int depth);
    std::string substitute(const std::string& word, std::string& out, int depth);
    void refreshTiming();
    void refreshMetrics();
    void setStatus(const std::string& s);

    Design design_;
    VerilogLibrary lib_;
    Timer timer_;
    SimResult sim_;
    FlowMetrics metrics_;
    std::map<std::string, std::string> vars_;
    mutable std::mutex statusMutex_;
    std::string status_;
};

} // namespace circuit
