#include "Flow.h"
#include "Cts.h"
#include "Export.h"
#include "Floorplan.h"
#include "Placement.h"
#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace circuit {

namespace fs = std::filesystem;

namespace {

struct Opts {
    std::map<std::string, std::string> flags;
    std::vector<std::string> pos;
    bool has(const std::string& f) const { return flags.count(f) > 0; }
    double num(const std::string& f, double def) const {
        auto it = flags.find(f);
        return it == flags.end() || it->second.empty() ? def : std::atof(it->second.c_str());
    }
    std::string str(const std::string& f, const std::string& def = std::string()) const {
        auto it = flags.find(f);
        return it == flags.end() ? def : it->second;
    }
};

// Flags listed here take no value.
Opts parseOpts(const std::vector<std::string>& a, std::initializer_list<const char*> booleans = {}) {
    Opts o;
    for (size_t i = 1; i < a.size(); ++i) {
        const std::string& w = a[i];
        if (w.size() > 1 && w[0] == '-' && !std::isdigit((unsigned char)w[1]) && w[1] != '.') {
            bool isBool = false;
            for (const char* b : booleans) isBool = isBool || w == b;
            if (isBool || i + 1 >= a.size()) o.flags[w] = "";
            else o.flags[w] = a[++i];
        } else {
            o.pos.push_back(w);
        }
    }
    return o;
}

std::vector<std::string> splitCommands(const std::string& s) {
    std::vector<std::string> cmds;
    std::string cur;
    int brace = 0, bracket = 0;
    bool quote = false;
    for (size_t i = 0; i < s.size(); ++i) {
        const char c = s[i];
        if (c == '\\' && i + 1 < s.size() && s[i + 1] == '\n') { cur += ' '; ++i; continue; }
        if (c == '"' && brace == 0) quote = !quote;
        else if (!quote && c == '{') ++brace;
        else if (!quote && c == '}') --brace;
        else if (!quote && brace == 0 && c == '[') ++bracket;
        else if (!quote && brace == 0 && c == ']') --bracket;
        if ((c == '\n' || c == ';') && brace <= 0 && bracket <= 0 && !quote) {
            cmds.push_back(cur);
            cur.clear();
            continue;
        }
        cur += c;
    }
    cmds.push_back(cur);
    return cmds;
}

// Splits a command into words; returns (text, substitute?) pairs.
std::vector<std::pair<std::string, bool>> splitWords(const std::string& s) {
    std::vector<std::pair<std::string, bool>> w;
    size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && std::isspace((unsigned char)s[i])) ++i;
        if (i >= s.size()) break;
        if (s[i] == '{') {
            int depth = 0;
            size_t j = i;
            for (; j < s.size(); ++j) {
                if (s[j] == '{') ++depth;
                else if (s[j] == '}' && --depth == 0) break;
            }
            w.push_back({s.substr(i + 1, j - i - 1), false});
            i = j + 1;
        } else if (s[i] == '"') {
            size_t j = i + 1;
            while (j < s.size() && s[j] != '"') ++j;
            w.push_back({s.substr(i + 1, j - i - 1), true});
            i = j + 1;
        } else {
            size_t j = i;
            int bracket = 0;
            while (j < s.size() && (bracket > 0 || !std::isspace((unsigned char)s[j]))) {
                if (s[j] == '[') ++bracket;
                else if (s[j] == ']') --bracket;
                ++j;
            }
            w.push_back({s.substr(i, j - i), true});
            i = j;
        }
    }
    return w;
}

std::string fmt(double v, int prec = 2) {
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(prec);
    os << v;
    return os.str();
}

const char* kHelp =
    "Circuitry commands (OpenROAD-style):\n"
    "  read_verilog <file>              read structural or RTL Verilog\n"
    "  read_example <name>              read a bundled example from assets/circuits\n"
    "  link_design [top]                elaborate + synthesise + map to the edu45 library\n"
    "  create_clock -period <ns> [-name n] <port>\n"
    "  set_input_delay / set_output_delay <ns>\n"
    "  initialize_floorplan [-utilization 0.5] [-aspect_ratio 1] [-core_space 6] [-die_area {x0 y0 x1 y1}]\n"
    "  place_pins [-random]\n"
    "  global_placement [-density 0.7] [-max_iterations 40]\n"
    "  detailed_placement | filler_placement | check_placement\n"
    "  clock_tree_synthesis [-buf_list BUF_X4] [-root_buf BUF_X8] [-sink_clustering_size 16]\n"
    "  global_route [-max_iterations 40] [-gcell_rows 3] | detailed_route\n"
    "  report_checks [-group_count N] | report_wns | report_tns | report_worst_slack\n"
    "  report_power | report_clock_skew | report_design_area | report_hpwl | report_cell_usage\n"
    "  write_def <f> | write_gds <f> | write_verilog <f> | check_gds <f>\n"
    "  simulate [-cycles 32] [-random|-counter|-zero] [-seed n] [-unit_delay]\n"
    "  run_flow [-utilization U] [-density D] [-period ns]   full RTL-to-GDS flow\n"
    "  set <var> <value> | puts <text> | source <file> | help\n";

} // namespace

Flow::Flow() {}

const std::vector<std::string>& Flow::commandNames() {
    static const std::vector<std::string> names = {
        "read_verilog", "read_example", "link_design", "create_clock", "set_input_delay", "set_output_delay",
        "initialize_floorplan", "place_pins", "global_placement", "detailed_placement", "filler_placement",
        "check_placement", "clock_tree_synthesis", "global_route", "detailed_route", "estimate_parasitics",
        "report_checks", "report_wns", "report_tns", "report_worst_slack", "report_power", "report_clock_skew",
        "report_design_area", "report_hpwl", "report_cell_usage", "write_def", "write_gds", "write_verilog",
        "check_gds", "simulate", "run_flow", "get_ports", "get_nets", "get_pins", "set", "puts", "source", "help"};
    return names;
}

std::string Flow::status() const {
    std::lock_guard<std::mutex> lk(statusMutex_);
    return status_;
}

void Flow::setStatus(const std::string& s) {
    std::lock_guard<std::mutex> lk(statusMutex_);
    status_ = s;
}

std::string Flow::assetDir() const {
    if (const char* env = std::getenv("CIRCUIT_ASSETS")) if (fs::exists(env)) return env;
    for (const char* p : {"assets/circuits", "../assets/circuits", "../../assets/circuits", "../../../assets/circuits",
                          "../../../../assets/circuits"})
        if (fs::exists(p)) return fs::absolute(p).string();
    return "assets/circuits";
}

std::vector<std::string> Flow::exampleDesigns() const {
    std::vector<std::string> v;
    std::error_code ec;
    for (const auto& e : fs::directory_iterator(assetDir(), ec))
        if (e.path().extension() == ".v") v.push_back(e.path().filename().string());
    std::sort(v.begin(), v.end());
    return v;
}

std::string Flow::findExample(const std::string& name) const {
    fs::path p = fs::path(assetDir()) / name;
    if (fs::exists(p)) return p.string();
    p += ".v";
    if (fs::exists(p)) return p.string();
    return {};
}

void Flow::refreshTiming() {
    if (!design_.insts.empty()) timer_.update(design_);
}

void Flow::refreshMetrics() {
    FlowMetrics& m = metrics_;
    const Design& d = design_;
    m.cells = d.numCells();
    m.fillers = d.insts.size() - m.cells;
    m.flops = 0;
    m.ctsBuffers = 0;
    for (const Instance& i : d.insts) {
        if (d.tech->cells[i.cell].func == CellFunc::Dff) ++m.flops;
        if (i.clockTree) ++m.ctsBuffers;
    }
    m.nets = d.nets.size();
    m.ports = d.ports.size();
    m.cellArea = d.cellArea();
    m.utilization = d.utilization();
    m.dieW = d.die.w();
    m.dieH = d.die.h();
    if (timer_.valid()) {
        const TimingSummary& s = timer_.summary();
        m.wns = s.wns; m.tns = s.tns; m.worstSlack = s.worstSlack; m.fmaxMHz = s.fmaxMHz;
        m.skew = s.skew; m.latency = s.maxLatency; m.violations = s.violations; m.endpoints = s.endpoints;
        m.power = timer_.power(d);
    }
}

std::string Flow::execute(const std::string& script) {
    std::string out;
    evalScript(script, out, 0);
    setStatus("");
    return out;
}

std::string Flow::evalScript(const std::string& script, std::string& out, int depth) {
    std::string result;
    if (depth > 32) { out += "error: script nesting too deep\n"; return result; }
    for (const std::string& raw : splitCommands(script)) {
        size_t a = raw.find_first_not_of(" \t\r");
        if (a == std::string::npos || raw[a] == '#') continue;
        Args words;
        for (auto& w : splitWords(raw)) words.push_back(w.second ? substitute(w.first, out, depth) : w.first);
        if (words.empty()) continue;
        result = run(words, out);
    }
    return result;
}

std::string Flow::substitute(const std::string& w, std::string& out, int depth) {
    std::string r;
    for (size_t i = 0; i < w.size(); ++i) {
        const char c = w[i];
        if (c == '$') {
            size_t j = i + 1;
            std::string name;
            if (j < w.size() && w[j] == '{') {
                const size_t e = w.find('}', j);
                name = w.substr(j + 1, e - j - 1);
                i = e;
            } else {
                while (j < w.size() && (std::isalnum((unsigned char)w[j]) || w[j] == '_')) name += w[j++];
                i = j - 1;
            }
            auto it = vars_.find(name);
            if (it != vars_.end()) r += it->second;
            else out += "error: can't read \"" + name + "\": no such variable\n";
        } else if (c == '[') {
            int depthB = 0;
            size_t j = i;
            for (; j < w.size(); ++j) {
                if (w[j] == '[') ++depthB;
                else if (w[j] == ']' && --depthB == 0) break;
            }
            r += evalScript(w.substr(i + 1, j - i - 1), out, depth + 1);
            i = j;
        } else {
            r += c;
        }
    }
    return r;
}

std::string Flow::run(const Args& a, std::string& out) {
    const std::string& cmd = a[0];
    setStatus(cmd);
    const auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    auto need = [&](bool cond, const char* what) {
        if (!cond) out += std::string("error: ") + what + "\n";
        return cond;
    };
    Design& d = design_;
    const bool linked = metrics_.linked && !d.insts.empty();

    if (cmd == "help") { out += kHelp; return {}; }
    if (cmd == "set") {
        if (a.size() >= 3) vars_[a[1]] = a[2];
        return a.size() >= 2 && vars_.count(a[1]) ? vars_[a[1]] : std::string();
    }
    if (cmd == "puts") {
        for (size_t i = 1; i < a.size(); ++i) out += (i > 1 ? " " : "") + a[i];
        out += "\n";
        return {};
    }
    if (cmd == "get_ports" || cmd == "get_nets" || cmd == "get_pins") return a.size() > 1 ? a.back() : std::string();
    if (cmd == "source") {
        if (!need(a.size() > 1, "usage: source <file>")) return {};
        std::ifstream f(a[1]);
        if (!need((bool)f, "cannot open script")) return {};
        std::stringstream ss;
        ss << f.rdbuf();
        return evalScript(ss.str(), out, 1);
    }
    if (cmd == "read_verilog" || cmd == "read_example") {
        if (!need(a.size() > 1, "usage: read_verilog <file>")) return {};
        std::string path = a[1];
        if (cmd == "read_example") {
            path = findExample(a[1]);
            if (!need(!path.empty(), ("example not found in " + assetDir()).c_str())) return {};
        }
        lib_.readFile(path, out);
        metrics_.source = path;
        return {};
    }
    if (cmd == "link_design") {
        if (!need(!lib_.empty(), "no Verilog read")) return {};
        const std::string top = a.size() > 1 ? a[1] : lib_.guessTop();
        SynthStats st;
        const double period = d.clock.period;
        if (!lib_.link(top, d, out, {}, &st)) return {};
        metrics_ = FlowMetrics{};
        metrics_.linked = true;
        metrics_.top = top;
        if (d.clock.port.empty())
            for (const Port& p : d.ports)
                if (p.name == "clk" || p.name == "clock" || p.name == "CLK") d.clock.port = p.name;
        d.clock.period = period > 0 ? period : 2000;
        if (int cn = d.clockNet(); cn >= 0) d.nets[cn].isClock = true;
        sim_ = SimResult{};
        refreshTiming();
        refreshMetrics();
        metrics_.seconds["synthesis"] = elapsed();
        return {};
    }
    if (cmd == "create_clock") {
        const Opts o = parseOpts(a);
        d.clock.period = o.num("-period", 2.0) * 1000.0;
        if (!o.pos.empty()) d.clock.port = o.pos.back();
        if (int cn = d.clockNet(); cn >= 0) d.nets[cn].isClock = true;
        out += "create_clock: " + (d.clock.port.empty() ? std::string("(virtual)") : d.clock.port) + " period " +
               fmt(d.clock.period * 1e-3, 3) + " ns\n";
        if (linked) { refreshTiming(); refreshMetrics(); }
        return {};
    }
    if (cmd == "set_input_delay" || cmd == "set_output_delay") {
        const Opts o = parseOpts(a);
        const double v = o.pos.empty() ? 0.0 : std::atof(o.pos[0].c_str()) * 1000.0;
        (cmd == "set_input_delay" ? d.clock.inputDelay : d.clock.outputDelay) = v;
        if (linked) { refreshTiming(); refreshMetrics(); }
        return {};
    }
    if (!linked && cmd != "check_gds") { out += "error: no linked design (read_verilog + link_design)\n"; return {}; }

    if (cmd == "initialize_floorplan") {
        const Opts o = parseOpts(a);
        FloorplanOptions fo;
        fo.utilization = o.num("-utilization", 0.5);
        if (fo.utilization > 1.0) fo.utilization *= 0.01; // accept percent
        fo.aspectRatio = o.num("-aspect_ratio", 1.0);
        fo.coreMargin = o.num("-core_space", 6.0);
        if (o.has("-die_area")) {
            std::istringstream ss(o.str("-die_area"));
            double x0, y0, x1, y1;
            if (ss >> x0 >> y0 >> x1 >> y1) { fo.explicitDie = true; fo.dieW = x1 - x0; fo.dieH = y1 - y0; }
        }
        removeFillers(d);
        initializeFloorplan(d, fo, out);
        refreshTiming();
        refreshMetrics();
        metrics_.seconds["floorplan"] = elapsed();
        return {};
    }
    if (cmd == "place_pins") {
        if (!need(d.floorplanned, "initialize_floorplan first")) return {};
        if (parseOpts(a, {"-random"}).has("-random")) { const bool gp = d.globalPlaced; d.globalPlaced = false; placePins(d, out); d.globalPlaced = gp; }
        else placePins(d, out);
        return {};
    }
    if (cmd == "global_placement") {
        const Opts o = parseOpts(a, {"-skip_initial_place", "-timing_driven", "-routability_driven"});
        GlobalPlaceOptions go;
        go.targetDensity = o.num("-density", 0.7);
        go.maxIterations = (int)o.num("-max_iterations", 40);
        if (!globalPlacement(d, go, out)) return {};
        metrics_.hpwlGlobal = d.hpwl();
        refreshTiming();
        refreshMetrics();
        metrics_.seconds["global_placement"] = elapsed();
        return {};
    }
    if (cmd == "detailed_placement") {
        if (!detailedPlacement(d, out)) out += "warning: detailed placement incomplete\n";
        metrics_.hpwlDetail = d.hpwl();
        refreshTiming();
        refreshMetrics();
        metrics_.seconds["detailed_placement"] = elapsed();
        return {};
    }
    if (cmd == "filler_placement") {
        if (!need(d.detailPlaced, "detailed_placement first")) return {};
        out += "filler_placement: " + std::to_string(insertFillers(d)) + " filler cells\n";
        refreshTiming();
        refreshMetrics();
        return {};
    }
    if (cmd == "check_placement") { checkPlacement(d, out); return {}; }
    if (cmd == "clock_tree_synthesis") {
        const Opts o = parseOpts(a);
        CtsOptions co;
        co.bufferCell = o.str("-buf_list", co.bufferCell);
        co.rootBuffer = o.str("-root_buf", co.rootBuffer);
        co.maxFanout = (int)o.num("-sink_clustering_size", co.maxFanout);
        if (!clockTreeSynthesis(d, co, out)) return {};
        refreshTiming();
        refreshMetrics();
        out += timer_.reportClockSkew();
        metrics_.seconds["cts"] = elapsed();
        return {};
    }
    if (cmd == "global_route") {
        const Opts o = parseOpts(a, {"-verbose", "-allow_congestion"});
        GlobalRouteOptions go;
        go.maxIterations = (int)o.num("-max_iterations", go.maxIterations);
        go.gcellRows = o.num("-gcell_rows", go.gcellRows);
        if (!globalRoute(d, go, metrics_.route, out)) return {};
        refreshTiming();
        refreshMetrics();
        metrics_.seconds["global_route"] = elapsed();
        return {};
    }
    if (cmd == "detailed_route") {
        if (!detailedRoute(d, metrics_.route, out)) return {};
        refreshTiming();
        refreshMetrics();
        metrics_.seconds["detailed_route"] = elapsed();
        return {};
    }
    if (cmd == "estimate_parasitics") { refreshTiming(); out += "estimate_parasitics: done\n"; return {}; }
    if (cmd == "report_checks") {
        const Opts o = parseOpts(a, {"-unique"});
        refreshTiming();
        out += timer_.reportChecks((int)o.num("-group_count", o.num("-group_path_count", 1)));
        return {};
    }
    if (cmd == "report_wns") { refreshTiming(); out += "wns " + fmt(timer_.summary().wns * 1e-3, 3) + "\n"; return fmt(timer_.summary().wns * 1e-3, 3); }
    if (cmd == "report_tns") { refreshTiming(); out += "tns " + fmt(timer_.summary().tns * 1e-3, 3) + "\n"; return fmt(timer_.summary().tns * 1e-3, 3); }
    if (cmd == "report_worst_slack") {
        refreshTiming();
        out += "worst slack " + fmt(timer_.summary().worstSlack * 1e-3, 3) + "\n";
        return fmt(timer_.summary().worstSlack * 1e-3, 3);
    }
    if (cmd == "report_power") { refreshTiming(); out += timer_.reportPower(d); refreshMetrics(); return {}; }
    if (cmd == "report_clock_skew") { refreshTiming(); out += timer_.reportClockSkew(); return {}; }
    if (cmd == "report_design_area") {
        out += "Design area " + fmt(d.cellArea(), 1) + " u^2 " + fmt(100 * d.utilization(), 1) + "% utilization.\n";
        return {};
    }
    if (cmd == "report_hpwl") { out += "HPWL " + fmt(d.hpwl(), 1) + " um\n"; return fmt(d.hpwl(), 1); }
    if (cmd == "report_cell_usage") {
        std::map<std::string, int> h;
        for (const Instance& i : d.insts) h[d.tech->cells[i.cell].name]++;
        for (auto& kv : h) out += "  " + kv.first + std::string(std::max<size_t>(1, 12 - kv.first.size()), ' ') + std::to_string(kv.second) + "\n";
        return {};
    }
    if (cmd == "write_def" || cmd == "write_gds" || cmd == "write_verilog") {
        if (!need(a.size() > 1, "usage: write_* <file>")) return {};
        if (cmd == "write_def") writeDef(d, a[1], out);
        else if (cmd == "write_gds") writeGds(d, a[1], out);
        else writeVerilog(d, a[1], out);
        return {};
    }
    if (cmd == "check_gds") {
        if (!need(a.size() > 1, "usage: check_gds <file>")) return {};
        const GdsCheck c = checkGds(a[1]);
        if (c.ok)
            out += "check_gds: OK - library '" + c.libName + "', top '" + c.topName + "', " + std::to_string(c.structures) +
                   " structures, " + std::to_string(c.srefs) + " refs, " + std::to_string(c.boundaries) + " boundaries, " +
                   std::to_string(c.paths) + " paths, " + std::to_string(c.texts) + " texts\n";
        else out += "check_gds: FAILED - " + c.error + "\n";
        return c.ok ? "1" : "0";
    }
    if (cmd == "simulate") {
        const Opts o = parseOpts(a, {"-random", "-counter", "-zero", "-unit_delay"});
        SimOptions so;
        so.cycles = (int)o.num("-cycles", 32);
        so.seed = (uint32_t)o.num("-seed", 1);
        if (o.has("-counter")) so.stimulus = SimOptions::Counter;
        if (o.has("-zero")) so.stimulus = SimOptions::Zero;
        so.timingDelays = !o.has("-unit_delay");
        refreshTiming();
        simulate(d, so, sim_, out, &timer_);
        refreshMetrics();
        metrics_.seconds["simulation"] = elapsed();
        return {};
    }
    if (cmd == "run_flow") {
        const Opts o = parseOpts(a);
        if (o.has("-period")) d.clock.period = o.num("-period", 2.0) * 1000.0;
        const std::string util = fmt(o.num("-utilization", 0.5), 3), dens = fmt(o.num("-density", 0.7), 3);
        const std::string script = "initialize_floorplan -utilization " + util +
                                   "\nplace_pins\nglobal_placement -density " + dens +
                                   "\nplace_pins\nglobal_placement -density " + dens +
                                   "\ndetailed_placement\nclock_tree_synthesis\nfiller_placement\nglobal_route\n"
                                   "detailed_route\nreport_worst_slack\nreport_tns\nreport_power\n";
        evalScript(script, out, 1);
        std::ostringstream os;
        const FlowMetrics& m = metrics_;
        os.setf(std::ios::fixed);
        os.precision(2);
        os << "\n=== run_flow summary: " << m.top << " ===\n";
        os << "  cells " << m.cells << " (" << m.flops << " flops, " << m.ctsBuffers << " clock buffers), area " << m.cellArea
           << " um^2, die " << m.dieW << " x " << m.dieH << " um, util " << 100 * m.utilization << "%\n";
        os << "  HPWL global " << m.hpwlGlobal << " um, detailed " << m.hpwlDetail << " um\n";
        os << "  route: wirelength " << m.route.wirelength << " um, overflow " << m.route.overflow << ", vias " << m.route.vias
           << ", shorts " << m.route.shorts << ", spacing " << m.route.spacing << "\n";
        os << "  timing @ " << d.clock.period * 1e-3 << " ns: WNS " << m.wns * 1e-3 << " ns, TNS " << m.tns * 1e-3
           << " ns, worst slack " << m.worstSlack * 1e-3 << " ns, fmax " << m.fmaxMHz << " MHz, skew " << m.skew * 1e-3 << " ns\n";
        os << "  power " << m.power.total() << " uW\n";
        double total = 0;
        for (auto& s : m.seconds) total += s.second;
        os << "  runtime:";
        for (auto& s : m.seconds) os << " " << s.first << " " << s.second << "s";
        os << " (total " << total << " s)\n";
        out += os.str();
        return {};
    }
    out += "error: invalid command name \"" + cmd + "\" (type help)\n";
    return {};
}

} // namespace circuit
