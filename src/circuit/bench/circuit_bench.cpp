// Headless test for the Circuitry flow:
//   CircuitBench                 run every example through the full flow
//   CircuitBench counter16 alu8  selected examples
//   CircuitBench -v ...          print full command output
#include "Export.h"
#include "Flow.h"
#include "LogicSim.h"
#include <chrono>
#include <cstdio>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

using namespace circuit;

namespace {

int failures = 0;

void check(bool ok, const std::string& what) {
    std::printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what.c_str());
    if (!ok) ++failures;
}

uint64_t busAt(const SimResult& r, const std::string& base, int width, int64_t t) {
    uint64_t v = 0;
    for (const Waveform& w : r.waves)
        for (int b = 0; b < width; ++b)
            if (w.name == base + "[" + std::to_string(b) + "]" || (width == 1 && w.name == base))
                if (waveValueAt(w, t)) v |= 1ull << b;
    return v;
}

// Functional checks of the synthesised logic by simulation.
void functional(const std::string& name, const std::string& path) {
    if (name == "rca8_gates") {
        Flow f;
        f.execute("read_verilog {" + path + "}\nlink_design\ncreate_clock -period 2 clk");
        SimOptions so;
        so.cycles = 40;
        std::vector<uint64_t> av, bv, cv;
        uint32_t s = 7;
        for (int k = 0; k < so.cycles; ++k) {
            s = s * 1103515245u + 12345u; av.push_back((s >> 8) & 0xFF);
            s = s * 1103515245u + 12345u; bv.push_back((s >> 8) & 0xFF);
            cv.push_back(k & 1);
        }
        so.vectors = {{"a", av}, {"b", bv}, {"cin", cv}};
        SimResult r;
        std::string log;
        f.timer().update(f.design());
        simulate(f.design(), so, r, log, &f.timer());
        int bad = 0;
        for (int k = 1; k < so.cycles - 1; ++k) {
            const int64_t t = (int64_t)(k * r.period + 0.9 * r.period); // after the edge at k*T + T/2
            const uint64_t sum = busAt(r, "sum", 8, t) | (busAt(r, "cout", 1, t) << 8);
            if (sum != av[k] + bv[k] + cv[k]) ++bad;
        }
        check(bad == 0, "rca8_gates: registered sum == a + b + cin over " + std::to_string(so.cycles - 2) + " random vectors");
    } else if (name == "counter16") {
        Flow f;
        f.execute("read_verilog {" + path + "}\nlink_design\ncreate_clock -period 2 clk");
        SimOptions so;
        so.cycles = 24;
        so.vectors = {{"en", {1}}, {"up", {1}}, {"load", {0}}, {"din", {0}}};
        SimResult r;
        std::string log;
        f.timer().update(f.design());
        simulate(f.design(), so, r, log, &f.timer());
        // reset is held for cycles 0-1, so after the edge of cycle k the count is k - 1
        bool ok = true;
        for (int k = 3; k < so.cycles; ++k) {
            const int64_t t = (int64_t)(k * r.period + 0.9 * r.period);
            if (busAt(r, "count", 16, t) != uint64_t(k - 1)) ok = false;
        }
        check(ok, "counter16: counts up by one per clock after reset");
    } else if (name == "alu8") {
        Flow f;
        f.execute("read_verilog {" + path + "}\nlink_design\ncreate_clock -period 3 clk");
        SimOptions so;
        so.cycles = 34;
        std::vector<uint64_t> av, bv, ov;
        uint32_t s = 3;
        for (int k = 0; k < so.cycles; ++k) {
            s = s * 1103515245u + 12345u; av.push_back((s >> 9) & 0xFF);
            s = s * 1103515245u + 12345u; bv.push_back((s >> 9) & 0xFF);
            ov.push_back(k % 8);
        }
        so.vectors = {{"a", av}, {"b", bv}, {"op", ov}};
        SimResult r;
        std::string log;
        f.timer().update(f.design());
        simulate(f.design(), so, r, log, &f.timer());
        int bad = 0;
        for (int k = 0; k + 2 < so.cycles; ++k) {
            const uint64_t a = av[k], b = bv[k];
            uint64_t ex;
            switch (ov[k]) {
            case 0: ex = a + b; break;
            case 1: ex = (a - b) & 0x1FF; break;
            case 2: ex = a & b; break;
            case 3: ex = a | b; break;
            case 4: ex = a ^ b; break;
            case 5: ex = ((a << 1) << (b & 7)) & 0x1FF; break;
            case 6: ex = a >> (b & 7); break;
            default: ex = a < b; break;
            }
            // operands register at edge k, result at edge k+1
            const int64_t t = (int64_t)((k + 1) * r.period + 0.9 * r.period);
            const uint64_t got = busAt(r, "y", 8, t) | (busAt(r, "carry", 1, t) << 8);
            if (got != (ex & 0x1FF)) ++bad;
        }
        check(bad == 0, "alu8: all 8 operations match a reference model (" + std::to_string(bad) + " mismatches)");
    }
}

} // namespace

int main(int argc, char** argv) {
    bool verbose = false;
    std::vector<std::string> names;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "-v")) verbose = true;
        else names.push_back(argv[i]);
    }
    Flow probe;
    if (names.empty())
        for (const std::string& e : probe.exampleDesigns()) names.push_back(e.substr(0, e.size() - 2));
    if (names.empty()) { std::printf("no examples found in %s\n", probe.assetDir().c_str()); return 1; }
    const std::map<std::string, double> period = {{"rca8_gates", 1.0}, {"counter16", 1.0}, {"lfsr32", 0.8},
                                                  {"alu8", 1.2}, {"mac16", 2.5}, {"mac_array8", 3.0}};
    namespace fs = std::filesystem;
    fs::create_directories("circuit_out");
    std::printf("%-12s %7s %6s %9s %10s %10s %8s %6s %6s %8s %8s %9s %7s\n", "design", "cells", "flops", "area", "HPWL_gp",
                "HPWL_dp", "GR_ovfl", "short", "space", "WNS(ns)", "TNS(ns)", "power_uW", "time_s");
    struct Row { std::string text; };
    std::vector<std::string> rows;
    for (const std::string& n : names) {
        const std::string path = probe.findExample(n);
        if (path.empty()) { std::printf("missing example %s\n", n.c_str()); ++failures; continue; }
        Flow f;
        const double p = period.count(n) ? period.at(n) : 2.0;
        const auto t0 = std::chrono::steady_clock::now();
        std::string out = f.execute("read_verilog {" + path + "}\nlink_design\ncreate_clock -period " + std::to_string(p) +
                                    " clk\nrun_flow -utilization 0.5 -density 0.7\nsimulate -cycles 64\nreport_power\n"
                                    "write_def circuit_out/" + n + ".def\nwrite_gds circuit_out/" + n + ".gds\n"
                                    "check_gds circuit_out/" + n + ".gds\nwrite_verilog circuit_out/" + n + "_netlist.v\n"
                                    "check_placement\nreport_checks -group_count 1\n");
        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (verbose) std::printf("%s\n", out.c_str());
        const FlowMetrics& m = f.metrics();
        char line[512];
        std::snprintf(line, sizeof line, "%-12s %7zu %6zu %9.0f %10.0f %10.0f %8zu %6zu %6zu %8.3f %8.3f %9.1f %7.2f", n.c_str(),
                      m.cells, m.flops, m.cellArea, m.hpwlGlobal, m.hpwlDetail, m.route.overflow, m.route.shorts,
                      m.route.spacing, m.wns * 1e-3, m.tns * 1e-3, m.power.total(), secs);
        std::printf("%s\n", line);
        std::fflush(stdout);
        rows.push_back(line);
        check(out.find("error") == std::string::npos, n + ": flow ran without errors");
        check(out.find("check_gds: OK") != std::string::npos, n + ": GDS self-check");
        check(out.find("check_placement: 0 violations, 0 unplaced") != std::string::npos, n + ": legal placement");
        if (out.find("error") != std::string::npos || out.find("check_gds: FAILED") != std::string::npos) {
            size_t pos = out.find("error");
            if (pos == std::string::npos) pos = out.find("check_gds");
            std::printf("    ... %s\n", out.substr(pos, 200).c_str());
        }
        functional(n, path);
    }
    // GDS self-check on a hand-made minimal stream
    {
        Design d;
        d.name = "selftest";
        d.die = {0, 0, 10, 10};
        std::string log;
        writeGds(d, "circuit_out/selftest.gds", log);
        const GdsCheck c = checkGds("circuit_out/selftest.gds");
        check(c.ok && c.structures == 1 && c.boundaries == 1 && std::fabs(c.userUnit - 0.001) < 1e-12,
              "GDS writer/reader round trip (units " + std::to_string(c.userUnit) + " / " + std::to_string(c.dbUnitMeters) + ")");
    }
    std::printf("\n%d failure(s)\n", failures);
    return failures ? 1 : 0;
}
