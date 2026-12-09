// Flat design database: netlist (instances, nets, ports), floorplan, placement
// and routing state. Hierarchy is kept in the instance names ("u_alu/u3/n12").
#pragma once
#include "Tech.h"
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace circuit {

struct Point { double x = 0, y = 0; };

struct Rect {
    double x0 = 0, y0 = 0, x1 = 0, y1 = 0;
    double w() const { return x1 - x0; }
    double h() const { return y1 - y0; }
    double area() const { return w() * h(); }
    bool contains(double x, double y) const { return x >= x0 && x <= x1 && y >= y0 && y <= y1; }
};

struct PinRef {
    int inst = -1;  // -1: top-level port
    int pin = -1;   // lib pin index, or port index when inst < 0
    bool isPort() const { return inst < 0; }
    bool operator==(const PinRef& o) const { return inst == o.inst && pin == o.pin; }
};

struct Net {
    std::string name;
    std::vector<PinRef> pins;
    int driver = -1;        // index into pins, -1 = undriven
    bool isClock = false;
    double activity = -1;   // toggles per clock cycle from simulation (-1 = unknown)
};

struct Instance {
    std::string name;
    int cell = -1;
    std::vector<int> conn;  // net per lib pin (-1 = open)
    double x = 0, y = 0;    // um, lower-left corner
    bool flip = false;      // FS orientation (mirrored about X)
    bool placed = false;
    bool fixed = false;
    bool clockTree = false; // inserted by CTS
    bool filler = false;
};

struct Port {
    std::string name;
    PinDirection dir = PinDirection::Input;
    int net = -1;
    double x = 0, y = 0;    // um
    int layer = 2;          // metal index (0 = M1)
    bool placed = false;
};

struct Row {
    double x = 0, y = 0;
    int sites = 0;
    bool flip = false;
};

struct PowerStripe {
    int layer = 0;
    Rect r;
    bool vdd = true;
};

// Routed geometry (detailed routing), stored per net.
struct WireSeg {
    int layer = 0;          // metal index
    double x0 = 0, y0 = 0, x1 = 0, y1 = 0;
};
struct ViaInst {
    int lower = 0;          // via between metal lower and lower+1
    double x = 0, y = 0;
};

// Global routing grid and per-net routing trees.
struct GRouteNet {
    std::vector<int> edges;   // gcell edge ids (see GRGrid)
    std::vector<int> edgeLayer; // metal layer chosen per edge (layer assignment)
};

struct GRGrid {
    int nx = 0, ny = 0;
    double size = 0;          // gcell edge length (um)
    double x0 = 0, y0 = 0;
    std::vector<float> capH, capV;     // per gcell: capacity of the edge to the right / above
    std::vector<float> useH, useV;
    int cell(int x, int y) const { return y * nx + x; }
    // edge id: 2*cell + 0 (to the right) / 2*cell + 1 (upward)
    bool valid() const { return nx > 0 && ny > 0; }
};

struct ClockInfo {
    std::string port;          // clock port name
    double period = 1000;      // ps
    double inputDelay = 0, outputDelay = 0;
    bool propagated = false;   // true after CTS
};

class Design {
public:
    explicit Design(const Technology* tech = &defaultTechnology());

    const Technology* tech;
    std::string name;
    std::vector<Instance> insts;
    std::vector<Net> nets;
    std::vector<Port> ports;
    std::unordered_map<std::string, int> netIndex, instIndex, portIndex;

    // floorplan
    bool floorplanned = false;
    Rect die, core;
    std::vector<Row> rows;
    std::vector<PowerStripe> power;

    // flow state
    bool globalPlaced = false, detailPlaced = false, ctsDone = false, globalRouted = false, detailRouted = false;
    ClockInfo clock;

    // routing
    GRGrid grid;
    std::vector<GRouteNet> groutes;              // per net
    std::vector<std::vector<WireSeg>> wires;     // per net
    std::vector<std::vector<ViaInst>> vias;      // per net

    // ---- construction ----
    int addNet(const std::string& n);
    int findNet(const std::string& n) const;
    int addInstance(const std::string& n, int cell);
    int addPort(const std::string& n, PinDirection d);
    void connect(int inst, int pin, int net);
    void rebuildConnectivity();   // recompute Net::pins / driver from instances and ports
    void clear();

    // ---- geometry ----
    const LibCell& cellOf(int inst) const { return tech->cells[insts[inst].cell]; }
    Point pinPos(const PinRef& p) const;
    Point instCenter(int inst) const;
    double netHpwl(int net) const;
    double hpwl() const;
    double cellArea(bool includeFillers = false) const;
    size_t numCells(bool includeFillers = false) const;
    double utilization() const;

    // ---- queries ----
    std::string pinName(const PinRef& p) const;   // "u1/A" or port name
    double pinCap(const PinRef& p) const;
    int clockNet() const;
};

} // namespace circuit
