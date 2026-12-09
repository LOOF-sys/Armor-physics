// Layout canvas (ImDrawList) and waveform viewer for the Circuitry workspace.
#include "CircuitUi.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace circuit {

namespace {

ImU32 heat(float v) { // 0..1 -> blue..green..yellow..red
    v = std::clamp(v, 0.f, 1.f);
    const float r = std::clamp(2.f * v, 0.f, 1.f), g = std::clamp(2.f - 2.f * v, 0.f, 1.f) * std::clamp(3.f * v, 0.f, 1.f);
    const float b = std::clamp(1.f - 3.f * v, 0.f, 1.f);
    return ImGui::ColorConvertFloat4ToU32(ImVec4(r, g, b, 0.6f));
}

ImU32 withAlpha(uint32_t c, int a) { return (c & 0x00FFFFFFu) | (uint32_t(a) << 24); }

} // namespace

void drawLayoutCanvas(WorkspaceState& ws, const ImVec2& size) {
    ImGui::InvisibleButton("##canvas", ImVec2(std::max(size.x, 10.f), std::max(size.y, 10.f)),
                           ImGuiButtonFlags_MouseButtonLeft | ImGuiButtonFlags_MouseButtonRight | ImGuiButtonFlags_MouseButtonMiddle);
    const ImVec2 p0 = ImGui::GetItemRectMin(), p1 = ImGui::GetItemRectMax();
    const bool hovered = ImGui::IsItemHovered();
    ImDrawList* dl = ImGui::GetWindowDrawList();
    dl->PushClipRect(p0, p1, true);
    dl->AddRectFilled(p0, p1, IM_COL32(18, 20, 26, 255));
    auto finish = [&]() { dl->PopClipRect(); };
    if (ws.busy.load()) {
        const std::string st = ws.flow.status();
        const std::string msg = "running " + (st.empty() ? ws.job : st) + " ...";
        dl->AddText(ImVec2(p0.x + 12, p0.y + 12), IM_COL32(255, 200, 80, 255), msg.c_str());
        finish();
        return;
    }
    const Design& d = ws.flow.design();
    const Technology& t = *d.tech;
    LayoutView& v = ws.view;
    if (d.insts.empty()) {
        dl->AddText(ImVec2(p0.x + 12, p0.y + 12), IM_COL32(160, 170, 190, 255),
                    "Load an example or open a Verilog file, then run the flow steps on the left.");
        finish();
        return;
    }
    Rect world = d.floorplanned ? d.die : Rect{0, 0, 100, 100};
    const float W = p1.x - p0.x, H = p1.y - p0.y;
    if (std::fabs(world.w() - v.fitW) > 1e-6 || std::fabs(world.h() - v.fitH) > 1e-6) { // new die: re-fit
        v.fitW = world.w();
        v.fitH = world.h();
        v.zoom = 0;
    }
    if (v.zoom <= 0) {
        v.zoom = 0.92 * std::min(W / std::max(1e-6, world.w()), H / std::max(1e-6, world.h()));
        v.cx = 0.5 * (world.x0 + world.x1);
        v.cy = 0.5 * (world.y0 + world.y1);
    }
    const ImVec2 mid(0.5f * (p0.x + p1.x), 0.5f * (p0.y + p1.y));
    auto S = [&](double x, double y) { return ImVec2(float(mid.x + (x - v.cx) * v.zoom), float(mid.y - (y - v.cy) * v.zoom)); };
    auto Wx = [&](float sx) { return v.cx + (sx - mid.x) / v.zoom; };
    auto Wy = [&](float sy) { return v.cy - (sy - mid.y) / v.zoom; };
    // interaction
    ImGuiIO& io = ImGui::GetIO();
    if (hovered && io.MouseWheel != 0) {
        const double mx = Wx(io.MousePos.x), my = Wy(io.MousePos.y);
        v.zoom *= std::pow(1.2, io.MouseWheel);
        v.zoom = std::clamp(v.zoom, 1e-3, 5e4);
        v.cx = mx - (io.MousePos.x - mid.x) / v.zoom;
        v.cy = my + (io.MousePos.y - mid.y) / v.zoom;
    }
    if (ImGui::IsItemActive() && (ImGui::IsMouseDragging(ImGuiMouseButton_Right) || ImGui::IsMouseDragging(ImGuiMouseButton_Middle))) {
        v.cx -= io.MouseDelta.x / v.zoom;
        v.cy += io.MouseDelta.y / v.zoom;
    }
    const double vx0 = Wx(p0.x), vx1 = Wx(p1.x), vy0 = Wy(p1.y), vy1 = Wy(p0.y);
    auto visible = [&](double x0, double y0, double x1, double y1) { return x1 >= vx0 && x0 <= vx1 && y1 >= vy0 && y0 <= vy1; };
    // hit test
    v.hoverInst = -1;
    if (hovered) {
        const double mx = Wx(io.MousePos.x), my = Wy(io.MousePos.y);
        for (int i = 0; i < (int)d.insts.size(); ++i) {
            const Instance& I = d.insts[i];
            if (!I.placed || I.filler) continue;
            const LibCell& c = t.cells[I.cell];
            if (mx >= I.x && mx <= I.x + c.width && my >= I.y && my <= I.y + c.height) { v.hoverInst = i; break; }
        }
        if (ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
            v.selectedInst = v.hoverInst;
            if (v.hoverInst < 0) v.highlightNet = -1;
        }
    }

    // die / core / rows
    if (d.floorplanned) {
        dl->AddRect(S(d.die.x0, d.die.y1), S(d.die.x1, d.die.y0), IM_COL32(200, 200, 210, 255));
        dl->AddRect(S(d.core.x0, d.core.y1), S(d.core.x1, d.core.y0), IM_COL32(110, 110, 130, 255));
        if (v.rows && t.rowHeight * v.zoom > 3)
            for (const Row& r : d.rows) {
                if (!visible(r.x, r.y, r.x + r.sites * t.siteWidth, r.y + t.rowHeight)) continue;
                dl->AddRectFilled(S(r.x, r.y + t.rowHeight), S(r.x + r.sites * t.siteWidth, r.y),
                                  r.flip ? IM_COL32(40, 44, 54, 255) : IM_COL32(32, 36, 46, 255));
            }
    }
    // heatmaps
    auto drawHeatmap = [&]() {
    if (v.heatmap == 2 && d.grid.valid()) {
        const GRGrid& g = d.grid;
        for (int y = 0; y < g.ny; ++y)
            for (int x = 0; x < g.nx; ++x) {
                const int c = y * g.nx + x;
                const float h = g.capH[c] > 0 ? g.useH[c] / g.capH[c] : 0.f;
                const float vv = g.capV[c] > 0 ? g.useV[c] / g.capV[c] : 0.f;
                const float u = std::max(h, vv);
                if (u <= 0.02f) continue;
                const double x0 = g.x0 + x * g.size, y0 = g.y0 + y * g.size;
                dl->AddRectFilled(S(x0, y0 + g.size), S(x0 + g.size, y0), heat(u));
            }
    } else if (v.heatmap == 1 && d.floorplanned) {
        const double bin = std::max(4 * t.rowHeight, std::min(d.core.w(), d.core.h()) / 48.0);
        const int nx = std::max(1, (int)std::ceil(d.core.w() / bin)), ny = std::max(1, (int)std::ceil(d.core.h() / bin));
        std::vector<float> a(size_t(nx) * ny, 0.f);
        for (const Instance& I : d.insts) {
            if (!I.placed || I.filler) continue;
            const LibCell& c = t.cells[I.cell];
            const int bx = std::clamp((int)((I.x + 0.5 * c.width - d.core.x0) / bin), 0, nx - 1);
            const int by = std::clamp((int)((I.y + 0.5 * c.height - d.core.y0) / bin), 0, ny - 1);
            a[size_t(by) * nx + bx] += (float)c.area;
        }
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; ++x) {
                const float u = a[size_t(y) * nx + x] / float(bin * bin);
                const double x0 = d.core.x0 + x * bin, y0 = d.core.y0 + y * bin;
                dl->AddRectFilled(S(x0, y0 + bin), S(x0 + bin, y0), heat(u));
            }
    }
    };
    // power grid
    if (v.power)
        for (const PowerStripe& ps : d.power) {
            if (ps.layer < 6 && !v.layer[ps.layer]) continue;
            if (ps.layer == 0 && t.rowHeight * v.zoom < 4) continue;
            if (!visible(ps.r.x0, ps.r.y0, ps.r.x1, ps.r.y1)) continue;
            dl->AddRectFilled(S(ps.r.x0, ps.r.y1), S(ps.r.x1, ps.r.y0), withAlpha(t.metals[ps.layer].color, ps.vdd ? 70 : 45));
        }
    // cells
    const bool critical = v.showCritical && !ws.criticalNets.empty();
    if (v.cells) {
        const bool outlines = t.rowHeight * v.zoom > 10;
        for (int i = 0; i < (int)d.insts.size(); ++i) {
            const Instance& I = d.insts[i];
            if (!I.placed) continue;
            const LibCell& c = t.cells[I.cell];
            if (!visible(I.x, I.y, I.x + c.width, I.y + c.height)) continue;
            ImU32 col;
            if (I.filler) { if (!outlines) continue; col = IM_COL32(45, 48, 56, 255); }
            else if (I.clockTree) col = IM_COL32(220, 90, 220, 255);
            else if (c.func == CellFunc::Dff) col = IM_COL32(230, 150, 60, 255);
            else if (c.func == CellFunc::TieHi || c.func == CellFunc::TieLo) col = IM_COL32(90, 200, 90, 255);
            else if (c.isBuffer || c.isInverter) col = IM_COL32(110, 170, 210, 255);
            else col = IM_COL32(80, 120, 190, 255);
            if (critical && i < (int)ws.criticalInst.size() && ws.criticalInst[i]) col = IM_COL32(255, 70, 70, 255);
            ImVec2 a = S(I.x, I.y + c.height), b = S(I.x + c.width, I.y);
            if (b.x - a.x < 1) b.x = a.x + 1;
            if (b.y - a.y < 1) b.y = a.y + 1;
            dl->AddRectFilled(a, b, outlines ? withAlpha(col, 150) : col);
            if (outlines) dl->AddRect(a, b, withAlpha(col, 255));
        }
    }
    // routes
    const double minLen = 0.6 / v.zoom;
    if (v.routes && !d.wires.empty()) {
        for (int L = 0; L < (int)t.metals.size(); ++L) {
            if (L < 6 && !v.layer[L]) continue;
            const ImU32 col = withAlpha(t.metals[L].color, 200);
            const float th = std::max(1.0f, float(t.metals[L].width * v.zoom));
            for (size_t n = 0; n < d.wires.size(); ++n)
                for (const WireSeg& w : d.wires[n]) {
                    if (w.layer != L) continue;
                    if (!visible(std::min(w.x0, w.x1), std::min(w.y0, w.y1), std::max(w.x0, w.x1), std::max(w.y0, w.y1))) continue;
                    if (std::fabs(w.x1 - w.x0) + std::fabs(w.y1 - w.y0) < minLen) continue;
                    dl->AddLine(S(w.x0, w.y0), S(w.x1, w.y1), col, th);
                }
        }
        if (v.viaMarks && v.zoom > 15)
            for (size_t n = 0; n < d.vias.size(); ++n)
                for (const ViaInst& via : d.vias[n]) {
                    if (!visible(via.x, via.y, via.x, via.y)) continue;
                    const ImVec2 c = S(via.x, via.y);
                    const float r = std::max(1.5f, float(0.5 * t.vias[via.lower].size * v.zoom));
                    dl->AddRect(ImVec2(c.x - r, c.y - r), ImVec2(c.x + r, c.y + r), IM_COL32(230, 230, 230, 180));
                }
    } else if (v.routes && d.globalRouted && d.grid.valid()) { // global routes only: draw gcell edges
        const GRGrid& g = d.grid;
        for (size_t n = 0; n < d.groutes.size(); ++n)
            for (size_t k = 0; k < d.groutes[n].edges.size(); ++k) {
                const int e = d.groutes[n].edges[k], c = e / 2;
                const int L = d.groutes[n].edgeLayer.empty() ? 2 : d.groutes[n].edgeLayer[k];
                if (L < 6 && !v.layer[L]) continue;
                const double x = g.x0 + (c % g.nx + 0.5) * g.size, y = g.y0 + (c / g.nx + 0.5) * g.size;
                const double x2 = (e % 2 == 0) ? x + g.size : x, y2 = (e % 2 == 0) ? y : y + g.size;
                dl->AddLine(S(x, y), S(x2, y2), withAlpha(t.metals[L].color, 120), 1.f);
            }
    }
    drawHeatmap(); // on top of cells and wires so it stays readable
    // highlighted nets (selection and critical path)
    auto drawNet = [&](int n, ImU32 col) {
        if (n < 0 || n >= (int)d.nets.size()) return;
        const Net& net = d.nets[n];
        bool drewWires = false;
        if (n < (int)d.wires.size())
            for (const WireSeg& w : d.wires[n]) { dl->AddLine(S(w.x0, w.y0), S(w.x1, w.y1), col, 2.f); drewWires = true; }
        if (!drewWires && v.flightLines && net.driver >= 0) {
            const Point a = d.pinPos(net.pins[net.driver]);
            for (size_t k = 0; k < net.pins.size(); ++k)
                if ((int)k != net.driver) { const Point b = d.pinPos(net.pins[k]); dl->AddLine(S(a.x, a.y), S(b.x, b.y), col, 1.5f); }
        }
        for (const PinRef& p : net.pins) {
            const Point q = d.pinPos(p);
            const ImVec2 s = S(q.x, q.y);
            dl->AddCircleFilled(s, 3.f, col);
        }
    };
    if (critical)
        for (int n : ws.criticalNets) drawNet(n, IM_COL32(255, 80, 80, 170));
    drawNet(v.highlightNet, IM_COL32(255, 230, 60, 255));
    // IO pins
    if (v.pins)
        for (const Port& p : d.ports) {
            if (!p.placed) continue;
            const ImVec2 s = S(p.x, p.y);
            const ImU32 col = p.dir == PinDirection::Input ? IM_COL32(120, 230, 120, 255) : IM_COL32(240, 120, 120, 255);
            dl->AddTriangleFilled(ImVec2(s.x, s.y - 4), ImVec2(s.x + 4, s.y + 3), ImVec2(s.x - 4, s.y + 3), col);
            if (v.zoom > 18 && visible(p.x, p.y, p.x, p.y)) dl->AddText(ImVec2(s.x + 5, s.y - 6), IM_COL32(220, 220, 220, 255), p.name.c_str());
        }
    // selection
    auto outline = [&](int i, ImU32 col, float th) {
        if (i < 0 || i >= (int)d.insts.size() || !d.insts[i].placed) return;
        const Instance& I = d.insts[i];
        const LibCell& c = t.cells[I.cell];
        dl->AddRect(S(I.x, I.y + c.height), S(I.x + c.width, I.y), col, 0, 0, th);
    };
    outline(v.hoverInst, IM_COL32(255, 255, 255, 160), 1.f);
    outline(v.selectedInst, IM_COL32(255, 230, 60, 255), 2.f);
    if (v.selectedInst >= 0 && v.selectedInst < (int)d.insts.size()) {
        const Instance& I = d.insts[v.selectedInst];
        const ImVec2 s = S(I.x, I.y + t.cells[I.cell].height);
        const std::string label = I.name + " (" + t.cells[I.cell].name + ")";
        dl->AddText(ImVec2(s.x, s.y - 16), IM_COL32(255, 230, 60, 255), label.c_str());
    }
    // scale bar + legend
    {
        double len = 1;
        while (len * v.zoom < 60) len *= 10;
        while (len * v.zoom > 300) len /= 10;
        const ImVec2 a(p0.x + 14, p1.y - 18);
        dl->AddLine(a, ImVec2(a.x + float(len * v.zoom), a.y), IM_COL32(230, 230, 230, 255), 2.f);
        char b[64];
        std::snprintf(b, sizeof b, "%g um", len);
        dl->AddText(ImVec2(a.x, a.y - 16), IM_COL32(230, 230, 230, 255), b);
        const char* legend = "comb  buf/inv  flop  clock-buf  tie   (wheel: zoom, right-drag: pan, click: select)";
        dl->AddText(ImVec2(p0.x + 120, p1.y - 22), IM_COL32(150, 155, 170, 255), legend);
    }
    if (v.hoverInst >= 0 && hovered) {
        const Instance& I = d.insts[v.hoverInst];
        ImGui::SetTooltip("%s\n%s", I.name.c_str(), t.cells[I.cell].name.c_str());
    }
    finish();
}

// ---------------------------------------------------------------------------
// Waveforms
// ---------------------------------------------------------------------------
void drawWaveforms(WorkspaceState& ws, const ImVec2& size) {
    WaveView& wv = ws.wave;
    const bool linked = ws.flow.metrics().linked;
    ImGui::SetNextItemWidth(120);
    ImGui::InputInt("cycles", &wv.cycles);
    wv.cycles = std::clamp(wv.cycles, 1, 100000);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(110);
    const char* stim[] = {"random", "counter", "zero"};
    ImGui::Combo("stimulus", &wv.stimulus, stim, 3);
    ImGui::SameLine();
    ImGui::BeginDisabled(!linked || ws.busy.load());
    if (ImGui::Button("Run simulation"))
        ws.run("simulate -cycles " + std::to_string(wv.cycles) + (wv.stimulus == 1 ? " -counter" : wv.stimulus == 2 ? " -zero" : " -random"));
    ImGui::EndDisabled();
    const SimResult& r = ws.flow.simulation();
    ImGui::SameLine();
    if (ImGui::Button("Zoom fit")) { wv.t0 = 0; wv.t1 = (double)r.endTime; }
    if (!r.valid) { ImGui::TextDisabled("No simulation yet."); return; }
    if (wv.t1 <= wv.t0) { wv.t0 = 0; wv.t1 = (double)std::max<int64_t>(1, r.endTime); }
    ImGui::SameLine();
    ImGui::Text("%d cycles, %llu events, %zu signals", r.cycles, (unsigned long long)r.events, r.waves.size());

    // group bits into buses
    struct Row { std::string name; std::vector<int> bits; };
    std::vector<Row> rows;
    {
        std::map<std::string, std::vector<std::pair<int, int>>> buses;
        std::vector<std::string> order;
        for (int k = 0; k < (int)r.waves.size(); ++k) {
            const std::string& n = r.waves[k].name;
            const size_t b = n.rfind('[');
            const std::string base = (b != std::string::npos && n.back() == ']') ? n.substr(0, b) : n;
            const int idx = (b != std::string::npos && n.back() == ']') ? std::atoi(n.c_str() + b + 1) : 0;
            if (!buses.count(base)) order.push_back(base);
            buses[base].push_back({idx, k});
        }
        for (const std::string& base : order) {
            auto& v = buses[base];
            std::sort(v.begin(), v.end());
            Row row{base, {}};
            for (auto& p : v) row.bits.push_back(p.second);
            rows.push_back(row);
        }
    }
    const float nameW = 220, rowH = 18;
    const ImVec2 origin = ImGui::GetCursorScreenPos();
    const float plotW = std::max(50.f, size.x - nameW - 10);
    ImGui::BeginChild("##waves", ImVec2(0, std::max(40.f, size.y - ImGui::GetFrameHeightWithSpacing() - 4)), ImGuiChildFlags_Borders);
    ImDrawList* dl = ImGui::GetWindowDrawList();
    const double span = std::max(1.0, wv.t1 - wv.t0);
    auto X = [&](double t, float x0) { return float(x0 + nameW + (t - wv.t0) / span * plotW); };
    ImGuiIO& io = ImGui::GetIO();
    const ImVec2 wpos = ImGui::GetCursorScreenPos();
    if (ImGui::IsWindowHovered() && io.MousePos.x > wpos.x + nameW) {
        const double tm = wv.t0 + (io.MousePos.x - wpos.x - nameW) / plotW * span;
        wv.cursor = tm;
        if (io.MouseWheel != 0 && io.KeyCtrl) {
            const double f = std::pow(0.8, io.MouseWheel);
            wv.t0 = tm - (tm - wv.t0) * f;
            wv.t1 = tm + (wv.t1 - tm) * f;
        }
        if (ImGui::IsMouseDragging(ImGuiMouseButton_Right)) {
            const double dt = -io.MouseDelta.x / plotW * span;
            wv.t0 += dt;
            wv.t1 += dt;
        }
    }
    // time axis
    {
        const float y = wpos.y;
        dl->AddText(ImVec2(wpos.x + 4, y), IM_COL32(170, 175, 190, 255), "Ctrl+wheel zoom, right-drag pan");
        const double step = std::pow(10.0, std::floor(std::log10(span / 6)));
        for (double tt = std::ceil(wv.t0 / step) * step; tt <= wv.t1; tt += step) {
            const float x = X(tt, wpos.x);
            dl->AddLine(ImVec2(x, y + 14), ImVec2(x, y + 18), IM_COL32(150, 150, 160, 255));
            char b[32];
            std::snprintf(b, sizeof b, "%.3g ns", tt * 1e-3);
            dl->AddText(ImVec2(x + 2, y), IM_COL32(150, 150, 160, 255), b);
        }
        ImGui::Dummy(ImVec2(nameW + plotW, 20));
    }
    ImGuiListClipper clip;
    clip.Begin((int)rows.size(), rowH);
    while (clip.Step())
        for (int ri = clip.DisplayStart; ri < clip.DisplayEnd; ++ri) {
            const Row& row = rows[ri];
            const ImVec2 rp = ImGui::GetCursorScreenPos();
            const float y0 = rp.y + 2, y1 = rp.y + rowH - 3;
            ImGui::Dummy(ImVec2(nameW + plotW, rowH));
            // value at the cursor
            uint64_t cv = 0;
            for (size_t b = 0; b < row.bits.size() && b < 64; ++b)
                if (waveValueAt(r.waves[row.bits[b]], (int64_t)wv.cursor)) cv |= 1ull << b;
            char label[160];
            if (row.bits.size() == 1) std::snprintf(label, sizeof label, "%s = %llu", row.name.c_str(), (unsigned long long)cv);
            else std::snprintf(label, sizeof label, "%s[%zu] = 0x%llX", row.name.c_str(), row.bits.size(), (unsigned long long)cv);
            dl->AddText(ImVec2(rp.x + 4, rp.y + 1), IM_COL32(210, 215, 225, 255), label);
            const float px0 = rp.x + nameW;
            dl->PushClipRect(ImVec2(px0, rp.y), ImVec2(px0 + plotW, rp.y + rowH), true);
            if (row.bits.size() == 1) {
                const Waveform& w = r.waves[row.bits[0]];
                uint8_t val = 0;
                double tPrev = wv.t0;
                for (const auto& c : w.changes) {
                    if (c.first <= wv.t0) { val = c.second; continue; }
                    if (c.first > wv.t1) break;
                    const float xa = X(tPrev, rp.x), xb = X((double)c.first, rp.x);
                    dl->AddLine(ImVec2(xa, val ? y0 : y1), ImVec2(xb, val ? y0 : y1), IM_COL32(90, 230, 120, 255));
                    dl->AddLine(ImVec2(xb, y0), ImVec2(xb, y1), IM_COL32(90, 230, 120, 255));
                    val = c.second;
                    tPrev = (double)c.first;
                }
                dl->AddLine(ImVec2(X(tPrev, rp.x), val ? y0 : y1), ImVec2(X(wv.t1, rp.x), val ? y0 : y1), IM_COL32(90, 230, 120, 255));
            } else {
                // bus: boxes between value changes
                std::vector<int64_t> times{(int64_t)wv.t0};
                for (int k : row.bits)
                    for (const auto& c : r.waves[k].changes)
                        if (c.first > wv.t0 && c.first < wv.t1) times.push_back(c.first);
                std::sort(times.begin(), times.end());
                times.erase(std::unique(times.begin(), times.end()), times.end());
                times.push_back((int64_t)wv.t1);
                for (size_t k = 0; k + 1 < times.size(); ++k) {
                    const float xa = X((double)times[k], rp.x), xb = X((double)times[k + 1], rp.x);
                    if (xb - xa < 0.5f) continue;
                    dl->AddRect(ImVec2(xa, y0), ImVec2(xb, y1), IM_COL32(110, 180, 255, 220));
                    if (xb - xa > 28) {
                        uint64_t bv = 0;
                        for (size_t b = 0; b < row.bits.size() && b < 64; ++b)
                            if (waveValueAt(r.waves[row.bits[b]], times[k])) bv |= 1ull << b;
                        char vb[32];
                        std::snprintf(vb, sizeof vb, "%llX", (unsigned long long)bv);
                        dl->AddText(ImVec2(xa + 3, y0 - 1), IM_COL32(200, 220, 255, 255), vb);
                    }
                }
            }
            dl->PopClipRect();
        }
    if (wv.cursor >= wv.t0 && wv.cursor <= wv.t1) {
        const float x = X(wv.cursor, wpos.x);
        dl->AddLine(ImVec2(x, wpos.y), ImVec2(x, wpos.y + 20 + rows.size() * rowH), IM_COL32(255, 230, 60, 160));
    }
    ImGui::EndChild();
    (void)origin;
}

} // namespace circuit
