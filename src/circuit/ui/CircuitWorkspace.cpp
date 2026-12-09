// Circuitry mode: an OpenROAD-GUI-like front end for the circuitcore flow.
#include "CircuitWorkspace.h"
#include "CircuitUi.h"
#include <algorithm>
#include <cstdio>
#include <cstring>
#include <sstream>

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <commdlg.h>

namespace circuit {

// ---------------------------------------------------------------------------
// Background command execution
// ---------------------------------------------------------------------------
void WorkspaceState::run(const std::string& script, bool toReport) {
    if (busy.load()) return;
    if (worker.joinable()) worker.join();
    const size_t nl = script.find('\n');
    job = nl == std::string::npos ? script : script.substr(0, nl) + " ...";
    append("% " + job + "\n");
    pendingToReport = toReport;
    lastJobWasSim = script.rfind("simulate", 0) == 0;
    busy = true;
    worker = std::thread([this, script] {
        std::string out = flow.execute(script);
        {
            std::lock_guard<std::mutex> lk(outMutex);
            pendingOut += out;
            if (pendingToReport) pendingReport = out;
        }
        ++generation;
        busy = false;
    });
}

void WorkspaceState::poll() {
    std::string out, rep;
    {
        std::lock_guard<std::mutex> lk(outMutex);
        out.swap(pendingOut);
        rep.swap(pendingReport);
    }
    if (!out.empty()) append(out);
    if (!rep.empty()) { reportText = rep; selectTab = 1; }
    if (!out.empty() && lastJobWasSim && !busy.load()) { selectTab = 3; lastJobWasSim = false; wave.t0 = wave.t1 = 0; }
}

void WorkspaceState::append(const std::string& text) {
    std::istringstream ss(text);
    std::string line;
    while (std::getline(ss, line)) log.push_back(line);
    if (log.size() > 20000) log.erase(log.begin(), log.begin() + (log.size() - 20000));
    scrollLog = true;
}

WorkspaceState::~WorkspaceState() {
    if (worker.joinable()) worker.join();
}

void WorkspaceState::refreshCaches() {
    if (cacheGen == generation.load() || busy.load()) return;
    cacheGen = generation.load();
    const Design& d = flow.design();
    // hierarchy tree from instance names
    hier.clear();
    hier.push_back(HierNode{d.name.empty() ? std::string("(top)") : d.name});
    for (int i = 0; i < (int)d.insts.size(); ++i) {
        if (d.insts[i].filler) continue;
        const std::string& n = d.insts[i].name;
        int node = 0;
        size_t start = 0;
        hier[0].total++;
        while (true) {
            const size_t slash = n.find('/', start);
            if (slash == std::string::npos) break;
            const std::string part = n.substr(start, slash - start);
            auto it = hier[node].children.find(part);
            int child;
            if (it == hier[node].children.end()) {
                child = (int)hier.size();
                hier[node].children[part] = child;
                hier.push_back(HierNode{part});
            } else {
                child = it->second;
            }
            node = child;
            hier[node].total++;
            start = slash + 1;
        }
        hier[node].insts.push_back(i);
    }
    // timing caches
    paths.clear();
    criticalNets.clear();
    criticalInst.assign(d.insts.size(), 0);
    if (flow.timer().valid() && !d.insts.empty()) {
        paths = flow.timer().worstPaths(50);
        selectedPath = std::clamp(selectedPath, 0, std::max(0, (int)paths.size() - 1));
        if (!paths.empty()) {
            for (const PathPoint& p : paths[selectedPath].points) {
                if (!p.pin.isPort()) criticalInst[p.pin.inst] = 1;
                const int n = p.pin.isPort() ? d.ports[p.pin.pin].net : d.insts[p.pin.inst].conn[p.pin.pin];
                if (n >= 0 && (criticalNets.empty() || criticalNets.back() != n)) criticalNets.push_back(n);
            }
        }
    }
    if (view.selectedInst >= (int)d.insts.size()) view.selectedInst = -1;
    if (view.highlightNet >= (int)d.nets.size()) view.highlightNet = -1;
}

namespace {

std::string openFileDialog(bool save, const char* filter, const char* defExt) {
    char file[MAX_PATH] = {};
    OPENFILENAMEA ofn{};
    ofn.lStructSize = sizeof(ofn);
    ofn.hwndOwner = GetActiveWindow();
    ofn.lpstrFilter = filter;
    ofn.lpstrFile = file;
    ofn.nMaxFile = MAX_PATH;
    ofn.lpstrDefExt = defExt;
    ofn.Flags = OFN_NOCHANGEDIR | (save ? OFN_OVERWRITEPROMPT : (OFN_FILEMUSTEXIST | OFN_PATHMUSTEXIST));
    const BOOL ok = save ? GetSaveFileNameA(&ofn) : GetOpenFileNameA(&ofn);
    return ok ? std::string(file) : std::string();
}

std::string quoteTcl(const std::string& s) { return "{" + s + "}"; }

std::string fmt(const char* f, double v) {
    char b[64];
    std::snprintf(b, sizeof b, f, v);
    return b;
}

void metricRow(const char* name, const std::string& value) {
    ImGui::TableNextRow();
    ImGui::TableSetColumnIndex(0);
    ImGui::TextUnformatted(name);
    ImGui::TableSetColumnIndex(1);
    ImGui::TextUnformatted(value.c_str());
}

bool stepButton(const char* label, bool done, bool enabled, float width) {
    ImGui::BeginDisabled(!enabled);
    const bool pressed = ImGui::Button(label, ImVec2(width, 0));
    ImGui::EndDisabled();
    ImGui::SameLine();
    if (done) ImGui::TextColored(ImVec4(0.4f, 0.9f, 0.4f, 1), "done");
    else ImGui::TextDisabled("-");
    return pressed;
}

void drawFlowPanel(WorkspaceState& ws) {
    Flow& f = ws.flow;
    const bool idle = !ws.busy.load();
    const Design& d = f.design();
    const FlowMetrics& m = f.metrics();
    const bool linked = idle && m.linked && !d.insts.empty();
    const float bw = ImGui::GetContentRegionAvail().x - 50;

    ImGui::SeparatorText("Design");
    if (ws.examples.empty()) ws.examples = f.exampleDesigns();
    const char* cur = ws.examples.empty() ? "(no examples found)" : ws.examples[std::clamp(ws.example, 0, (int)ws.examples.size() - 1)].c_str();
    ImGui::SetNextItemWidth(bw - 60);
    if (ImGui::BeginCombo("##example", cur)) {
        for (int i = 0; i < (int)ws.examples.size(); ++i)
            if (ImGui::Selectable(ws.examples[i].c_str(), i == ws.example)) ws.example = i;
        ImGui::EndCombo();
    }
    ImGui::SameLine();
    ImGui::BeginDisabled(!idle || ws.examples.empty());
    if (ImGui::Button("Load")) {
        ws.view.zoom = 0;
        ws.run("read_example " + ws.examples[ws.example] + "\nlink_design\ncreate_clock -period " + fmt("%.3f", ws.period) + " clk");
    }
    ImGui::EndDisabled();
    ImGui::BeginDisabled(!idle);
    if (ImGui::Button("Open Verilog...", ImVec2(bw * 0.5f, 0))) {
        const std::string p = openFileDialog(false, "Verilog (*.v)\0*.v;*.sv\0All files\0*.*\0", "v");
        if (!p.empty()) {
            ws.view.zoom = 0;
            ws.run("read_verilog " + quoteTcl(p) + "\nlink_design\ncreate_clock -period " + fmt("%.3f", ws.period) + " clk");
        }
    }
    ImGui::SameLine();
    if (ImGui::Button("Run script...", ImVec2(bw * 0.5f, 0))) {
        const std::string p = openFileDialog(false, "Tcl script (*.tcl)\0*.tcl\0All files\0*.*\0", "tcl");
        if (!p.empty()) ws.run("source " + quoteTcl(p));
    }
    ImGui::EndDisabled();
    if (m.linked) ImGui::Text("%s: %zu cells, %zu nets, %zu ports", m.top.c_str(), m.cells, m.nets, m.ports);
    else ImGui::TextDisabled("No design loaded");

    ImGui::SeparatorText("Constraints");
    ImGui::SetNextItemWidth(bw * 0.5f);
    ImGui::DragFloat("##period", &ws.period, 0.01f, 0.05f, 100.0f, "clock %.3f ns");
    ImGui::SameLine();
    ImGui::BeginDisabled(!linked);
    if (ImGui::Button("create_clock")) ws.run("create_clock -period " + fmt("%.4f", ws.period) + " " + (d.clock.port.empty() ? "clk" : d.clock.port));
    ImGui::EndDisabled();

    ImGui::SeparatorText("Flow");
    ImGui::SetNextItemWidth(bw * 0.5f);
    ImGui::SliderFloat("##util", &ws.utilization, 0.1f, 0.9f, "utilization %.2f");
    ImGui::SameLine();
    ImGui::SetNextItemWidth(bw * 0.5f - 8);
    ImGui::SliderFloat("##dens", &ws.density, 0.3f, 1.0f, "density %.2f");
    const float sw = bw - 6;
    if (stepButton("Floorplan + pins", d.floorplanned, linked, sw))
        ws.run("initialize_floorplan -utilization " + fmt("%.3f", ws.utilization) + "\nplace_pins");
    if (stepButton("Global placement", d.globalPlaced, linked && d.floorplanned, sw))
        ws.run("global_placement -density " + fmt("%.3f", ws.density) + "\nplace_pins");
    if (stepButton("Detailed placement", d.detailPlaced, linked && d.globalPlaced, sw)) ws.run("detailed_placement");
    if (stepButton("Clock tree synthesis", d.ctsDone, linked && d.detailPlaced, sw)) ws.run("clock_tree_synthesis\nfiller_placement");
    if (stepButton("Global route", d.globalRouted, linked && d.detailPlaced, sw)) ws.run("global_route");
    if (stepButton("Detailed route", d.detailRouted, linked && d.globalRouted, sw)) ws.run("detailed_route");
    if (stepButton("Simulate", ws.flow.simulation().valid, linked, sw))
        ws.run("simulate -cycles " + std::to_string(ws.wave.cycles) + (ws.wave.stimulus == 1 ? " -counter" : ws.wave.stimulus == 2 ? " -zero" : " -random"));
    ImGui::BeginDisabled(!linked);
    if (ImGui::Button("Run full flow (RTL -> GDS)", ImVec2(bw + 44, 0))) {
        ws.view.zoom = 0;
        ws.run("run_flow -utilization " + fmt("%.3f", ws.utilization) + " -density " + fmt("%.3f", ws.density) + " -period " + fmt("%.4f", ws.period));
    }
    ImGui::EndDisabled();

    ImGui::SeparatorText("Export");
    ImGui::BeginDisabled(!linked);
    const float ew = (bw + 44) / 3 - 6;
    if (ImGui::Button("DEF...", ImVec2(ew, 0))) {
        const std::string p = openFileDialog(true, "DEF (*.def)\0*.def\0", "def");
        if (!p.empty()) ws.run("write_def " + quoteTcl(p));
    }
    ImGui::SameLine();
    if (ImGui::Button("GDSII...", ImVec2(ew, 0))) {
        const std::string p = openFileDialog(true, "GDSII (*.gds)\0*.gds\0", "gds");
        if (!p.empty()) ws.run("write_gds " + quoteTcl(p) + "\ncheck_gds " + quoteTcl(p));
    }
    ImGui::SameLine();
    if (ImGui::Button("Netlist...", ImVec2(ew, 0))) {
        const std::string p = openFileDialog(true, "Verilog (*.v)\0*.v\0", "v");
        if (!p.empty()) ws.run("write_verilog " + quoteTcl(p));
    }
    ImGui::EndDisabled();

    ImGui::SeparatorText("Metrics");
    if (ImGui::BeginTable("metrics", 2, ImGuiTableFlags_RowBg | ImGuiTableFlags_SizingStretchProp)) {
        metricRow("Cells / flops", std::to_string(m.cells) + " / " + std::to_string(m.flops));
        metricRow("Cell area", fmt("%.1f um^2", m.cellArea));
        if (d.floorplanned) {
            metricRow("Die", fmt("%.1f", m.dieW) + " x " + fmt("%.1f um", m.dieH));
            metricRow("Utilization", fmt("%.1f %%", 100 * m.utilization));
        }
        if (d.globalPlaced) metricRow("HPWL (global)", fmt("%.0f um", m.hpwlGlobal));
        if (d.detailPlaced) metricRow("HPWL (detailed)", fmt("%.0f um", m.hpwlDetail));
        if (d.ctsDone) {
            metricRow("Clock buffers", std::to_string(m.ctsBuffers));
            metricRow("Clock skew / latency", fmt("%.3f", m.skew * 1e-3) + " / " + fmt("%.3f ns", m.latency * 1e-3));
        }
        if (d.globalRouted) {
            metricRow("GR overflow", std::to_string(m.route.overflow) + " (" + std::to_string(m.route.overflowEdges) + " edges)");
            metricRow("Max congestion", fmt("%.0f %%", 100 * m.route.maxCongestion));
        }
        if (d.detailRouted) {
            metricRow("Wirelength", fmt("%.0f um", m.route.wirelength));
            metricRow("Vias", std::to_string(m.route.vias));
            metricRow("DRC shorts / spacing", std::to_string(m.route.shorts) + " / " + std::to_string(m.route.spacing));
        }
        if (m.linked) {
            metricRow("Clock period", fmt("%.3f ns", d.clock.period * 1e-3));
            metricRow("WNS / TNS", fmt("%.3f", m.wns * 1e-3) + " / " + fmt("%.3f ns", m.tns * 1e-3));
            metricRow("Worst slack", fmt("%.3f ns", m.worstSlack * 1e-3));
            metricRow("Fmax", fmt("%.1f MHz", m.fmaxMHz));
            metricRow("Power", fmt("%.1f uW", m.power.total()) + (m.power.fromSimulation ? " (sim)" : ""));
        }
        for (const auto& s : m.seconds) metricRow((s.first + " time").c_str(), fmt("%.3f s", s.second));
        ImGui::EndTable();
    }
}

void drawHierarchy(WorkspaceState& ws, int node, int depth) {
    const HierNode& h = ws.hier[node];
    const Design& d = ws.flow.design();
    char label[256];
    std::snprintf(label, sizeof label, "%s (%d)##h%d", h.name.c_str(), h.total, node);
    if (ImGui::TreeNodeEx(label, depth == 0 ? ImGuiTreeNodeFlags_DefaultOpen : 0)) {
        for (const auto& c : h.children) drawHierarchy(ws, c.second, depth + 1);
        ImGuiListClipper clip;
        clip.Begin((int)h.insts.size());
        while (clip.Step())
            for (int k = clip.DisplayStart; k < clip.DisplayEnd; ++k) {
                const int i = h.insts[k];
                const Instance& I = d.insts[i];
                const std::string& n = I.name;
                const size_t slash = n.rfind('/');
                char item[256];
                std::snprintf(item, sizeof item, "%s  [%s]##i%d", (slash == std::string::npos ? n : n.substr(slash + 1)).c_str(),
                              d.tech->cells[I.cell].name.c_str(), i);
                if (ImGui::Selectable(item, ws.view.selectedInst == i)) ws.view.selectedInst = i;
            }
        ImGui::TreePop();
    }
}

void drawSidePanel(WorkspaceState& ws) {
    const Design& d = ws.flow.design();
    const Technology& t = *d.tech;
    LayoutView& v = ws.view;
    ImGui::SeparatorText("View");
    if (ImGui::Button("Fit")) v.zoom = 0;
    ImGui::SameLine();
    ImGui::Checkbox("Cells", &v.cells);
    ImGui::SameLine();
    ImGui::Checkbox("Routes", &v.routes);
    ImGui::Checkbox("Power", &v.power);
    ImGui::SameLine();
    ImGui::Checkbox("Pins", &v.pins);
    ImGui::SameLine();
    ImGui::Checkbox("Rows", &v.rows);
    ImGui::Checkbox("Vias", &v.viaMarks);
    ImGui::SameLine();
    ImGui::Checkbox("Flight lines", &v.flightLines);
    for (int L = 0; L < (int)t.metals.size() && L < 6; ++L) {
        const ImVec4 col = ImGui::ColorConvertU32ToFloat4(t.metals[L].color | 0xFF000000u);
        ImGui::PushStyleColor(ImGuiCol_CheckMark, col);
        ImGui::PushStyleColor(ImGuiCol_Text, col);
        ImGui::Checkbox(t.metals[L].name.c_str(), &v.layer[L]);
        ImGui::PopStyleColor(2);
        if (L % 3 != 2) ImGui::SameLine();
    }
    ImGui::TextUnformatted("Heatmap:");
    ImGui::SameLine();
    ImGui::RadioButton("none", &v.heatmap, 0);
    ImGui::SameLine();
    ImGui::RadioButton("density", &v.heatmap, 1);
    ImGui::SameLine();
    ImGui::RadioButton("congestion", &v.heatmap, 2);
    ImGui::Checkbox("Highlight critical path", &v.showCritical);

    ImGui::SeparatorText("Selection");
    if (v.selectedInst >= 0 && v.selectedInst < (int)d.insts.size()) {
        const Instance& I = d.insts[v.selectedInst];
        const LibCell& c = t.cells[I.cell];
        ImGui::TextWrapped("%s", I.name.c_str());
        ImGui::Text("%s  %.2f x %.2f um", c.name.c_str(), c.width, c.height);
        if (I.placed) ImGui::Text("at (%.2f, %.2f) %s", I.x, I.y, I.flip ? "FS" : "N");
        for (size_t p = 0; p < I.conn.size(); ++p) {
            const int n = I.conn[p];
            if (n < 0) continue;
            char b[256];
            const double slack = ws.flow.timer().valid() ? ws.flow.timer().pinSlack({v.selectedInst, (int)p}) : 1e30;
            if (slack < 1e29) std::snprintf(b, sizeof b, "%s -> %s  (slack %.3f)##p%zu", c.pins[p].name.c_str(), d.nets[n].name.c_str(), slack * 1e-3, p);
            else std::snprintf(b, sizeof b, "%s -> %s##p%zu", c.pins[p].name.c_str(), d.nets[n].name.c_str(), p);
            if (ImGui::Selectable(b, v.highlightNet == n)) v.highlightNet = n;
        }
    } else {
        ImGui::TextDisabled("Click a cell in the layout");
    }
    if (v.highlightNet >= 0 && v.highlightNet < (int)d.nets.size()) {
        const Net& n = d.nets[v.highlightNet];
        ImGui::Text("Net %s: %zu pins, HPWL %.1f um", n.name.c_str(), n.pins.size(), d.netHpwl(v.highlightNet));
        if (ImGui::SmallButton("Clear net highlight")) v.highlightNet = -1;
    }

    ImGui::SeparatorText("Netlist");
    ImGui::SetNextItemWidth(-1);
    ImGui::InputTextWithHint("##netf", "find net...", ws.netFilter, sizeof ws.netFilter);
    if (ws.netFilter[0]) {
        int shown = 0;
        for (int n = 0; n < (int)d.nets.size() && shown < 200; ++n) {
            if (d.nets[n].name.find(ws.netFilter) == std::string::npos) continue;
            ++shown;
            char b[256];
            std::snprintf(b, sizeof b, "%s (%zu)##n%d", d.nets[n].name.c_str(), d.nets[n].pins.size(), n);
            if (ImGui::Selectable(b, v.highlightNet == n)) v.highlightNet = n;
        }
        if (shown == 200) ImGui::TextDisabled("(first 200 matches)");
    }
    if (!ws.hier.empty() && ws.hier[0].total > 0) drawHierarchy(ws, 0, 0);
}

int consoleCallback(ImGuiInputTextCallbackData* data) {
    WorkspaceState& ws = *(WorkspaceState*)data->UserData;
    if (data->EventFlag == ImGuiInputTextFlags_CallbackHistory && !ws.history.empty()) {
        if (data->EventKey == ImGuiKey_UpArrow) ws.historyPos = ws.historyPos < 0 ? (int)ws.history.size() - 1 : std::max(0, ws.historyPos - 1);
        else if (data->EventKey == ImGuiKey_DownArrow && ws.historyPos >= 0) {
            if (++ws.historyPos >= (int)ws.history.size()) ws.historyPos = -1;
        }
        data->DeleteChars(0, data->BufTextLen);
        if (ws.historyPos >= 0) data->InsertChars(0, ws.history[ws.historyPos].c_str());
    } else if (data->EventFlag == ImGuiInputTextFlags_CallbackCompletion) {
        std::string word(data->Buf, data->CursorPos);
        const size_t sp = word.find_last_of(' ');
        if (sp == std::string::npos) {
            std::vector<std::string> m;
            for (const std::string& c : Flow::commandNames())
                if (c.rfind(word, 0) == 0) m.push_back(c);
            if (m.size() == 1) {
                data->DeleteChars(0, data->CursorPos);
                data->InsertChars(0, (m[0] + " ").c_str());
            } else if (m.size() > 1) {
                std::string all;
                for (const std::string& c : m) all += c + "  ";
                ws.append(all + "\n");
            }
        }
    }
    return 0;
}

void drawConsole(WorkspaceState& ws, float height) {
    const float inputH = ImGui::GetFrameHeightWithSpacing();
    ImGui::BeginChild("##log", ImVec2(0, height - inputH), ImGuiChildFlags_None, ImGuiWindowFlags_HorizontalScrollbar);
    ImGuiListClipper clip;
    clip.Begin((int)ws.log.size());
    while (clip.Step())
        for (int i = clip.DisplayStart; i < clip.DisplayEnd; ++i) {
            const std::string& l = ws.log[i];
            ImVec4 col(0, 0, 0, 0);
            if (l.find("error") != std::string::npos) col = ImVec4(1.0f, 0.45f, 0.4f, 1);
            else if (l.find("warning") != std::string::npos) col = ImVec4(1.0f, 0.85f, 0.4f, 1);
            else if (!l.empty() && l[0] == '%') col = ImVec4(0.55f, 0.75f, 1.0f, 1);
            else if (l.find("VIOLATED") != std::string::npos) col = ImVec4(1.0f, 0.45f, 0.4f, 1);
            else if (l.find("(MET)") != std::string::npos) col = ImVec4(0.4f, 0.9f, 0.4f, 1);
            if (col.w > 0) ImGui::TextColored(col, "%s", l.c_str());
            else ImGui::TextUnformatted(l.c_str());
        }
    if (ws.scrollLog) { ImGui::SetScrollHereY(1.0f); ws.scrollLog = false; }
    ImGui::EndChild();
    ImGui::SetNextItemWidth(-1);
    const ImGuiInputTextFlags flags = ImGuiInputTextFlags_EnterReturnsTrue | ImGuiInputTextFlags_CallbackHistory |
                                      ImGuiInputTextFlags_CallbackCompletion;
    if (ImGui::InputTextWithHint("##cmd", ws.busy.load() ? "running..." : "Tcl command (help, run_flow, report_checks, ...) - Tab completes",
                                 ws.cmd, sizeof ws.cmd, flags, consoleCallback, &ws)) {
        const std::string c = ws.cmd;
        if (!c.empty() && !ws.busy.load()) {
            ws.history.push_back(c);
            ws.historyPos = -1;
            ws.run(c);
            ws.cmd[0] = 0;
        }
        ImGui::SetKeyboardFocusHere(-1);
    }
}

void drawReports(WorkspaceState& ws, float height) {
    const bool linked = !ws.busy.load() && ws.flow.metrics().linked;
    ImGui::BeginDisabled(!linked);
    struct Rep { const char* label; const char* cmd; };
    static const Rep reps[] = {{"report_checks", "report_checks -group_count 5"}, {"report_power", "report_power"},
                               {"clock skew", "report_clock_skew"}, {"cell usage", "report_cell_usage"},
                               {"design area", "report_design_area"}, {"check_placement", "check_placement"}};
    for (const Rep& r : reps) {
        if (ImGui::Button(r.label)) { ws.reportTitle = r.cmd; ws.run(r.cmd, true); }
        ImGui::SameLine();
    }
    ImGui::NewLine();
    ImGui::EndDisabled();
    ImGui::BeginChild("##report", ImVec2(0, height - ImGui::GetFrameHeightWithSpacing() - 4), ImGuiChildFlags_Borders,
                      ImGuiWindowFlags_HorizontalScrollbar);
    if (ws.reportText.empty()) ImGui::TextDisabled("Pick a report above.");
    else ImGui::TextUnformatted(ws.reportText.c_str());
    ImGui::EndChild();
}

void drawTiming(WorkspaceState& ws, float height) {
    const TimingSummary& s = ws.flow.timer().summary();
    if (!ws.flow.timer().valid()) { ImGui::TextDisabled("No timing data yet."); return; }
    ImGui::Text("Clock %.3f ns (%s): WNS %.3f ns, TNS %.3f ns, %d of %d endpoints violating, fmax %.1f MHz, skew %.3f ns",
                s.period * 1e-3, s.propagated ? "propagated" : "ideal", s.wns * 1e-3, s.tns * 1e-3, s.violations,
                s.endpoints, s.fmaxMHz, s.skew * 1e-3);
    const Design& d = ws.flow.design();
    const float w = ImGui::GetContentRegionAvail().x;
    ImGui::BeginChild("##paths", ImVec2(w * 0.42f, height - ImGui::GetTextLineHeightWithSpacing() - 6), ImGuiChildFlags_Borders);
    if (ImGui::BeginTable("paths", 3, ImGuiTableFlags_RowBg | ImGuiTableFlags_ScrollY | ImGuiTableFlags_SizingStretchProp)) {
        ImGui::TableSetupColumn("Endpoint");
        ImGui::TableSetupColumn("Slack (ns)");
        ImGui::TableSetupColumn("Arrival");
        ImGui::TableHeadersRow();
        for (int k = 0; k < (int)ws.paths.size(); ++k) {
            const TimingPath& p = ws.paths[k];
            ImGui::TableNextRow();
            ImGui::TableSetColumnIndex(0);
            const std::string name = d.pinName(p.endpoint) + "##path" + std::to_string(k);
            if (ImGui::Selectable(name.c_str(), ws.selectedPath == k, ImGuiSelectableFlags_SpanAllColumns)) {
                ws.selectedPath = k;
                ws.cacheGen = -1; // recompute highlighted path
            }
            ImGui::TableSetColumnIndex(1);
            ImGui::TextColored(p.slack < 0 ? ImVec4(1, 0.45f, 0.4f, 1) : ImVec4(0.4f, 0.9f, 0.4f, 1), "%.3f", p.slack * 1e-3);
            ImGui::TableSetColumnIndex(2);
            ImGui::Text("%.3f", p.arrival * 1e-3);
        }
        ImGui::EndTable();
    }
    ImGui::EndChild();
    ImGui::SameLine();
    ImGui::BeginChild("##points", ImVec2(0, height - ImGui::GetTextLineHeightWithSpacing() - 6), ImGuiChildFlags_Borders);
    if (!ws.paths.empty() && ImGui::BeginTable("points", 5, ImGuiTableFlags_RowBg | ImGuiTableFlags_ScrollY | ImGuiTableFlags_SizingStretchProp)) {
        const TimingPath& p = ws.paths[std::clamp(ws.selectedPath, 0, (int)ws.paths.size() - 1)];
        ImGui::TableSetupColumn("Pin");
        ImGui::TableSetupColumn("Cell");
        ImGui::TableSetupColumn("Incr");
        ImGui::TableSetupColumn("Time");
        ImGui::TableSetupColumn("Load fF");
        ImGui::TableHeadersRow();
        for (const PathPoint& q : p.points) {
            ImGui::TableNextRow();
            ImGui::TableSetColumnIndex(0);
            ImGui::TextUnformatted(d.pinName(q.pin).c_str());
            ImGui::TableSetColumnIndex(1);
            ImGui::TextUnformatted(q.pin.isPort() ? "port" : d.tech->cells[d.insts[q.pin.inst].cell].name.c_str());
            ImGui::TableSetColumnIndex(2);
            ImGui::Text("%.3f", q.incr * 1e-3);
            ImGui::TableSetColumnIndex(3);
            ImGui::Text("%.3f", q.time * 1e-3);
            ImGui::TableSetColumnIndex(4);
            if (q.isOutput) ImGui::Text("%.1f", q.cap);
        }
        ImGui::EndTable();
    }
    ImGui::EndChild();
}

} // namespace

// ---------------------------------------------------------------------------
struct Workspace::Impl : WorkspaceState {};

Workspace::Workspace() : impl_(new Impl) {
    impl_->append("Circuitry: OpenROAD-style RTL-to-GDSII flow on the built-in edu45 library. Type 'help'.\n");
    impl_->append("Bundled examples: " + impl_->flow.assetDir() + "\n");
}

Workspace::~Workspace() { delete impl_; }

void Workspace::draw(float x, float y, float width, float height) {
    WorkspaceState& ws = *impl_;
    ws.poll();
    ws.refreshCaches();
    ImGui::SetNextWindowPos(ImVec2(x, y));
    ImGui::SetNextWindowSize(ImVec2(width, height));
    const ImGuiWindowFlags wf = ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
                                ImGuiWindowFlags_NoCollapse | ImGuiWindowFlags_NoSavedSettings |
                                ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoScrollbar;
    ImGui::Begin("Circuitry##workspace", nullptr, wf);
    // header line
    const Design& d = ws.flow.design();
    ImGui::Text("Circuitry  |  %s", d.name.empty() ? "no design" : d.name.c_str());
    ImGui::SameLine();
    if (ws.busy.load()) {
        static const char spin[] = "|/-\\";
        const std::string st = ws.flow.status();
        ImGui::TextColored(ImVec4(1, 0.8f, 0.3f, 1), "  %c running %s", spin[(int)(ImGui::GetTime() * 8) & 3], st.empty() ? ws.job.c_str() : st.c_str());
    } else {
        ImGui::TextDisabled("  idle");
    }
    const float avail = ImGui::GetContentRegionAvail().y;
    const float bottomH = std::clamp(avail * 0.32f, 160.0f, 420.0f);
    const float topH = avail - bottomH - ImGui::GetStyle().ItemSpacing.y;
    const float leftW = std::clamp(width * 0.2f, 250.0f, 340.0f), rightW = std::clamp(width * 0.2f, 240.0f, 330.0f);
    ImGui::BeginChild("##flow", ImVec2(leftW, topH), ImGuiChildFlags_Borders);
    drawFlowPanel(ws);
    ImGui::EndChild();
    ImGui::SameLine();
    const float centerW = ImGui::GetContentRegionAvail().x - rightW - ImGui::GetStyle().ItemSpacing.x;
    ImGui::BeginChild("##layout", ImVec2(centerW, topH), ImGuiChildFlags_Borders, ImGuiWindowFlags_NoScrollbar | ImGuiWindowFlags_NoScrollWithMouse);
    drawLayoutCanvas(ws, ImGui::GetContentRegionAvail());
    ImGui::EndChild();
    ImGui::SameLine();
    ImGui::BeginChild("##side", ImVec2(rightW, topH), ImGuiChildFlags_Borders);
    if (!ws.busy.load()) drawSidePanel(ws);
    else ImGui::TextDisabled("(busy)");
    ImGui::EndChild();
    ImGui::BeginChild("##bottom", ImVec2(0, bottomH), ImGuiChildFlags_Borders);
    if (ImGui::BeginTabBar("##tabs")) {
        const float h = ImGui::GetContentRegionAvail().y - ImGui::GetFrameHeightWithSpacing();
        const int sel = ws.selectTab;
        ws.selectTab = -1;
        auto flagsFor = [&](int k) { return sel == k ? ImGuiTabItemFlags_SetSelected : ImGuiTabItemFlags_None; };
        if (ImGui::BeginTabItem("Console", nullptr, flagsFor(0))) { drawConsole(ws, h); ImGui::EndTabItem(); }
        if (ImGui::BeginTabItem("Reports", nullptr, flagsFor(1))) { drawReports(ws, h); ImGui::EndTabItem(); }
        if (ImGui::BeginTabItem("Timing", nullptr, flagsFor(2))) {
            if (!ws.busy.load()) drawTiming(ws, h);
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("Waveforms", nullptr, flagsFor(3))) {
            if (!ws.busy.load()) drawWaveforms(ws, ImVec2(ImGui::GetContentRegionAvail().x, h));
            ImGui::EndTabItem();
        }
        ImGui::EndTabBar();
    }
    ImGui::EndChild();
    ImGui::End();
}

} // namespace circuit
