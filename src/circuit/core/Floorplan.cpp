#include "Floorplan.h"
#include <algorithm>
#include <cmath>
#include <sstream>

namespace circuit {

bool initializeFloorplan(Design& d, const FloorplanOptions& o, std::string& log) {
    const Technology& t = *d.tech;
    if (d.insts.empty()) { log += "error: no design loaded (read_verilog + link_design first)\n"; return false; }
    // Remove fillers from a previous run.
    double area = d.cellArea();
    double coreW, coreH;
    if (o.explicitDie) {
        coreW = o.dieW - 2 * o.coreMargin;
        coreH = o.dieH - 2 * o.coreMargin;
    } else {
        const double util = std::clamp(o.utilization, 0.05, 0.95);
        const double coreArea = area / util;
        const double ar = std::clamp(o.aspectRatio, 0.1, 10.0);
        coreW = std::sqrt(coreArea / ar);
        coreH = coreArea / coreW;
    }
    coreW = std::max(coreW, 20 * t.siteWidth);
    coreH = std::max(coreH, 4 * t.rowHeight);
    const int sites = (int)std::floor(coreW / t.siteWidth);
    const int nRows = (int)std::floor(coreH / t.rowHeight);
    coreW = sites * t.siteWidth;
    coreH = nRows * t.rowHeight;
    // Align the core origin to the M2/M3 track grid.
    const double m = std::ceil(o.coreMargin / t.siteWidth) * t.siteWidth;
    d.core = {m, m, m + coreW, m + coreH};
    d.die = {0, 0, coreW + 2 * m, coreH + 2 * m};
    d.rows.clear();
    for (int r = 0; r < nRows; ++r) d.rows.push_back({d.core.x0, d.core.y0 + r * t.rowHeight, sites, (r % 2) == 1});

    // Power grid: M1 rails on row boundaries, M4 vertical and M5 horizontal straps.
    d.power.clear();
    for (int r = 0; r <= nRows; ++r) {
        const double y = d.core.y0 + r * t.rowHeight;
        d.power.push_back({0, {d.core.x0, y - 0.085, d.core.x1, y + 0.085}, (r % 2) == 0});
    }
    const double strap = 1.0, pitch = std::max(10.0, std::min(coreW, coreH) / 6.0);
    int k = 0;
    for (double x = d.core.x0 + pitch * 0.5; x < d.core.x1 - 1.0; x += pitch, ++k)
        d.power.push_back({3, {x - strap * 0.5, d.core.y0, x + strap * 0.5, d.core.y1}, (k % 2) == 0});
    k = 0;
    for (double y = d.core.y0 + pitch * 0.5; y < d.core.y1 - 1.0; y += pitch, ++k)
        d.power.push_back({4, {d.core.x0, y - strap * 0.5, d.core.x1, y + strap * 0.5}, (k % 2) == 0});

    for (Instance& i : d.insts) { i.placed = false; }
    d.floorplanned = true;
    d.globalPlaced = d.detailPlaced = d.ctsDone = d.globalRouted = d.detailRouted = false;
    d.groutes.clear();
    d.wires.clear();
    d.vias.clear();
    d.grid = GRGrid{};
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(2);
    os << "floorplan: die " << d.die.w() << " x " << d.die.h() << " um, core " << coreW << " x " << coreH << " um, "
       << nRows << " rows x " << sites << " sites, utilisation " << 100.0 * area / (coreW * coreH) << "%\n";
    log += os.str();
    placePins(d, log);
    return true;
}

void placePins(Design& d, std::string& log) {
    if (!d.floorplanned || d.ports.empty()) return;
    const Technology& t = *d.tech;
    const Rect& die = d.die;
    const double cx = 0.5 * (die.x0 + die.x1), cy = 0.5 * (die.y0 + die.y1);
    const int n = (int)d.ports.size();
    // Perimeter slots, counter-clockwise from the bottom-left corner.
    const double perim = 2 * (die.w() + die.h());
    const double margin = 2.0;
    const double usable = perim - 8 * margin;
    const double step = usable / n;
    auto slotPos = [&](double s, double& x, double& y, int& layer) {
        const double bw = die.w() - 2 * margin, bh = die.h() - 2 * margin;
        if (s < bw) { x = die.x0 + margin + s; y = die.y0; layer = 1; return; }
        s -= bw;
        if (s < bh) { x = die.x1; y = die.y0 + margin + s; layer = 2; return; }
        s -= bh;
        if (s < bw) { x = die.x1 - margin - s; y = die.y1; layer = 1; return; }
        s -= bw;
        x = die.x0; y = die.y1 - margin - std::min(s, bh); layer = 2;
    };
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    bool byAngle = false;
    std::vector<double> angle(n, 0);
    if (d.globalPlaced) {
        for (int p = 0; p < n; ++p) {
            const int net = d.ports[p].net;
            double sx = 0, sy = 0;
            int cnt = 0;
            if (net >= 0)
                for (const PinRef& pr : d.nets[net].pins)
                    if (!pr.isPort()) { const Point q = d.instCenter(pr.inst); sx += q.x; sy += q.y; ++cnt; }
            if (cnt) { angle[p] = std::atan2(sy / cnt - cy, sx / cnt - cx); byAngle = true; }
            else angle[p] = 0;
        }
    }
    if (byAngle) {
        // Slot parameter s grows counter-clockwise starting at the bottom-left corner,
        // which corresponds to an angle of about -3pi/4.
        auto key = [&](int p) { double a = angle[p] + 0.75 * 3.14159265358979; if (a < 0) a += 2 * 3.14159265358979; return a; };
        std::sort(order.begin(), order.end(), [&](int a, int b) { return key(a) < key(b); });
    } else {
        // inputs: left edge (top to bottom) and top; outputs: right edge and bottom
        std::stable_sort(order.begin(), order.end(), [&](int a, int b) {
            const bool ia = d.ports[a].dir == PinDirection::Input, ib = d.ports[b].dir == PinDirection::Input;
            if (ia != ib) return !ia; // outputs first -> bottom/right
            return d.ports[a].name < d.ports[b].name;
        });
    }
    for (int k = 0; k < n; ++k) {
        Port& p = d.ports[order[k]];
        double x, y;
        int layer;
        slotPos(margin + (k + 0.5) * step, x, y, layer);
        // snap to the routing track grid of the pin layer
        const double pitch = t.metals[layer].pitch;
        if (layer == 1) x = std::round(x / pitch) * pitch;
        else y = std::round(y / pitch) * pitch;
        p.x = x;
        p.y = y;
        p.layer = layer;
        p.placed = true;
    }
    log += "place_pins: " + std::to_string(n) + " pins placed" + (byAngle ? " (ordered by connected logic)\n" : "\n");
}

} // namespace circuit
