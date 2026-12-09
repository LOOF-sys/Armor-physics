#include "Design.h"
#include <algorithm>
#include <cmath>

namespace circuit {

Design::Design(const Technology* t) : tech(t) {}

void Design::clear() {
    const Technology* t = tech;
    *this = Design(t);
}

int Design::addNet(const std::string& n) {
    auto it = netIndex.find(n);
    if (it != netIndex.end()) return it->second;
    Net net;
    net.name = n;
    nets.push_back(net);
    const int id = (int)nets.size() - 1;
    netIndex[n] = id;
    return id;
}

int Design::findNet(const std::string& n) const {
    auto it = netIndex.find(n);
    return it == netIndex.end() ? -1 : it->second;
}

int Design::addInstance(const std::string& n, int cell) {
    Instance inst;
    inst.name = n;
    if (instIndex.count(n)) inst.name = n + "_" + std::to_string(insts.size());
    inst.cell = cell;
    inst.conn.assign(tech->cells[cell].pins.size(), -1);
    insts.push_back(inst);
    const int id = (int)insts.size() - 1;
    instIndex[insts.back().name] = id;
    return id;
}

int Design::addPort(const std::string& n, PinDirection d) {
    auto it = portIndex.find(n);
    if (it != portIndex.end()) return it->second;
    Port p;
    p.name = n;
    p.dir = d;
    p.layer = 2;
    ports.push_back(p);
    const int id = (int)ports.size() - 1;
    portIndex[n] = id;
    return id;
}

void Design::connect(int inst, int pin, int net) { insts[inst].conn[pin] = net; }

void Design::rebuildConnectivity() {
    for (Net& n : nets) { n.pins.clear(); n.driver = -1; }
    for (int p = 0; p < (int)ports.size(); ++p) {
        const int n = ports[p].net;
        if (n < 0) continue;
        nets[n].pins.push_back({-1, p});
        if (ports[p].dir == PinDirection::Input) nets[n].driver = (int)nets[n].pins.size() - 1;
    }
    for (int i = 0; i < (int)insts.size(); ++i) {
        const LibCell& c = tech->cells[insts[i].cell];
        for (int p = 0; p < (int)insts[i].conn.size(); ++p) {
            const int n = insts[i].conn[p];
            if (n < 0) continue;
            nets[n].pins.push_back({i, p});
            if (c.pins[p].dir == PinDirection::Output) nets[n].driver = (int)nets[n].pins.size() - 1;
        }
    }
}

Point Design::pinPos(const PinRef& p) const {
    if (p.isPort()) return {ports[p.pin].x, ports[p.pin].y};
    const Instance& inst = insts[p.inst];
    const LibCell& c = tech->cells[inst.cell];
    const LibPin& lp = c.pins[p.pin];
    return {inst.x + lp.x, inst.y + (inst.flip ? c.height - lp.y : lp.y)};
}

Point Design::instCenter(int i) const {
    const LibCell& c = tech->cells[insts[i].cell];
    return {insts[i].x + 0.5 * c.width, insts[i].y + 0.5 * c.height};
}

double Design::netHpwl(int n) const {
    const Net& net = nets[n];
    if (net.pins.size() < 2) return 0;
    double x0 = 1e30, y0 = 1e30, x1 = -1e30, y1 = -1e30;
    for (const PinRef& p : net.pins) {
        const Point q = pinPos(p);
        x0 = std::min(x0, q.x); x1 = std::max(x1, q.x);
        y0 = std::min(y0, q.y); y1 = std::max(y1, q.y);
    }
    return (x1 - x0) + (y1 - y0);
}

double Design::hpwl() const {
    double s = 0;
    for (int n = 0; n < (int)nets.size(); ++n) s += netHpwl(n);
    return s;
}

double Design::cellArea(bool fill) const {
    double a = 0;
    for (const Instance& i : insts)
        if (fill || !i.filler) a += tech->cells[i.cell].area;
    return a;
}

size_t Design::numCells(bool fill) const {
    size_t n = 0;
    for (const Instance& i : insts)
        if (fill || !i.filler) ++n;
    return n;
}

double Design::utilization() const { return core.area() > 0 ? cellArea() / core.area() : 0; }

std::string Design::pinName(const PinRef& p) const {
    if (p.isPort()) return ports[p.pin].name;
    return insts[p.inst].name + "/" + tech->cells[insts[p.inst].cell].pins[p.pin].name;
}

double Design::pinCap(const PinRef& p) const {
    if (p.isPort()) return ports[p.pin].dir == PinDirection::Output ? 2.0 : 0.0; // nominal output load
    const LibPin& lp = tech->cells[insts[p.inst].cell].pins[p.pin];
    return lp.dir == PinDirection::Input ? lp.cap : 0.0;
}

int Design::clockNet() const {
    if (!clock.port.empty()) {
        auto it = portIndex.find(clock.port);
        if (it != portIndex.end()) return ports[it->second].net;
    }
    for (int n = 0; n < (int)nets.size(); ++n)
        if (nets[n].isClock) return n;
    return -1;
}

} // namespace circuit
