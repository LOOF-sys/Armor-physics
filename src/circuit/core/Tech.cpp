#include "Tech.h"
#include <functional>

namespace circuit {

int LibCell::findPin(const std::string& n) const {
    for (int i = 0; i < (int)pins.size(); ++i)
        if (pins[i].name == n) return i;
    return -1;
}

int Technology::findCell(const std::string& n) const {
    for (int i = 0; i < (int)cells.size(); ++i)
        if (cells[i].name == n) return i;
    return -1;
}

int Technology::cellFor(const std::string& family, int drive) const {
    int best = -1;
    for (int i = 0; i < (int)cells.size(); ++i) {
        if (cells[i].family != family) continue;
        if (best < 0) { best = i; continue; }
        const int d = cells[i].drive, bd = cells[best].drive;
        const bool okD = d >= drive, okB = bd >= drive;
        if (okD && (!okB || d < bd)) best = i;
        else if (!okD && !okB && d > bd) best = i;
    }
    return best;
}

int Technology::findLayer(const std::string& n) const {
    for (int i = 0; i < (int)metals.size(); ++i)
        if (metals[i].name == n) return i;
    return -1;
}

namespace {

using Fn = std::function<bool(bool, bool, bool)>;

uint8_t truthOf(int n, const Fn& f) {
    uint8_t t = 0;
    for (int k = 0; k < (1 << n); ++k)
        if (f(k & 1, (k >> 1) & 1, (k >> 2) & 1)) t |= uint8_t(1u << k);
    return t;
}

Technology buildEdu45() {
    Technology t;
    t.name = "edu45";
    t.siteWidth = 0.19;
    t.rowHeight = 1.4;
    t.vdd = 1.1;
    // name, dir, pitch, width, spacing, R kOhm/um, C fF/um, route fraction, gds, colour
    t.metals = {
        {"M1", LayerDir::Horizontal, 0.19, 0.07, 0.065, 0.0054, 0.16, 0.0, 11, 0xC0D08040},
        {"M2", LayerDir::Vertical, 0.19, 0.07, 0.07, 0.0036, 0.14, 0.65, 13, 0xC040A0F0},
        {"M3", LayerDir::Horizontal, 0.19, 0.07, 0.07, 0.0036, 0.14, 0.9, 15, 0xC040D040},
        {"M4", LayerDir::Vertical, 0.28, 0.14, 0.14, 0.0015, 0.13, 0.8, 17, 0xC0E060E0},
        {"M5", LayerDir::Horizontal, 0.28, 0.14, 0.14, 0.0015, 0.13, 0.8, 19, 0xC040E0E0},
        {"M6", LayerDir::Vertical, 0.8, 0.4, 0.4, 0.0004, 0.11, 0.9, 21, 0xC08080FF},
    };
    t.vias = {
        {"V12", 0.07, 0.005, 12}, {"V23", 0.07, 0.005, 14}, {"V34", 0.14, 0.003, 16},
        {"V45", 0.14, 0.003, 18}, {"V56", 0.4, 0.001, 20},
    };

    auto add = [&](const std::string& family, int drive, int sites, int nIn, const std::vector<std::string>& inNames,
                   const std::string& outName, const Fn& f, double d0, double r, double cin, double energy) {
        LibCell c;
        c.family = family;
        c.drive = drive;
        c.name = family + "_X" + std::to_string(drive);
        c.widthSites = sites;
        c.width = sites * t.siteWidth;
        c.height = t.rowHeight;
        c.area = c.width * c.height;
        c.numInputs = nIn;
        c.truth = f ? truthOf(nIn, f) : 0;
        c.d0 = d0;
        c.rDrive = r;
        c.leakage = 4.0 * sites * (1.0 + 0.3 * (drive - 1));
        c.energy = energy;
        for (int i = 0; i < nIn; ++i) {
            LibPin p;
            p.name = inNames[i];
            p.dir = PinDirection::Input;
            p.cap = cin;
            const int site = std::max(0, (sites * (i + 1)) / (nIn + 2));
            p.x = (site + 0.5) * t.siteWidth;
            p.y = t.rowHeight * (i % 2 == 0 ? 0.62 : 0.38);
            c.pins.push_back(p);
        }
        LibPin o;
        o.name = outName;
        o.dir = PinDirection::Output;
        o.x = (sites - 1 + 0.5) * t.siteWidth;
        o.y = t.rowHeight * 0.5;
        c.pins.push_back(o);
        t.cells.push_back(c);
        return (int)t.cells.size() - 1;
    };

    const std::vector<std::string> A = {"A"}, AB = {"A", "B"}, ABC = {"A", "B", "C"}, ABS = {"A", "B", "S"};
    // Inverters / buffers
    const int invSites[] = {2, 3, 5, 9};
    const int invDrive[] = {1, 2, 4, 8};
    for (int k = 0; k < 4; ++k) {
        const int d = invDrive[k];
        const int i = add("INV", d, invSites[k], 1, A, "Y", [](bool a, bool, bool) { return !a; }, 6.0, 4.0 / d, 1.7 * d,
                          0.3 * d);
        t.cells[i].isInverter = true;
    }
    const int bufSites[] = {3, 4, 7, 12, 23};
    const int bufDrive[] = {1, 2, 4, 8, 16};
    for (int k = 0; k < 5; ++k) {
        const int d = bufDrive[k];
        const int i = add("BUF", d, bufSites[k], 1, A, "Y", [](bool a, bool, bool) { return a; }, 18.0, 4.0 / d,
                          d == 1 ? 1.0 : 0.75 * d, 0.6 * d);
        t.cells[i].isBuffer = true;
    }
    auto nand2 = [](bool a, bool b, bool) { return !(a && b); };
    auto nor2 = [](bool a, bool b, bool) { return !(a || b); };
    add("NAND2", 1, 3, 2, AB, "Y", nand2, 9.0, 5.0, 1.6, 0.5);
    add("NAND2", 2, 5, 2, AB, "Y", nand2, 9.0, 2.5, 3.0, 0.9);
    add("NAND3", 1, 4, 3, ABC, "Y", [](bool a, bool b, bool c) { return !(a && b && c); }, 12.0, 6.5, 1.6, 0.6);
    add("NOR2", 1, 3, 2, AB, "Y", nor2, 11.0, 7.0, 1.7, 0.5);
    add("NOR2", 2, 5, 2, AB, "Y", nor2, 11.0, 3.5, 3.3, 0.9);
    add("NOR3", 1, 4, 3, ABC, "Y", [](bool a, bool b, bool c) { return !(a || b || c); }, 15.0, 9.0, 1.7, 0.6);
    add("AND2", 1, 4, 2, AB, "Y", [](bool a, bool b, bool) { return a && b; }, 22.0, 4.5, 0.9, 0.8);
    add("AND3", 1, 5, 3, ABC, "Y", [](bool a, bool b, bool c) { return a && b && c; }, 26.0, 4.6, 0.9, 0.9);
    add("OR2", 1, 4, 2, AB, "Y", [](bool a, bool b, bool) { return a || b; }, 25.0, 4.6, 0.9, 0.8);
    add("OR3", 1, 5, 3, ABC, "Y", [](bool a, bool b, bool c) { return a || b || c; }, 30.0, 4.7, 0.9, 0.9);
    add("XOR2", 1, 6, 2, AB, "Y", [](bool a, bool b, bool) { return a != b; }, 28.0, 5.5, 2.2, 1.4);
    add("XNOR2", 1, 6, 2, AB, "Y", [](bool a, bool b, bool) { return a == b; }, 28.0, 5.5, 2.2, 1.4);
    add("AOI21", 1, 4, 3, ABC, "Y", [](bool a, bool b, bool c) { return !((a && b) || c); }, 13.0, 7.5, 1.6, 0.6);
    add("OAI21", 1, 4, 3, ABC, "Y", [](bool a, bool b, bool c) { return !((a || b) && c); }, 13.0, 7.0, 1.6, 0.6);
    {
        const int m = add("MUX2", 1, 7, 3, ABS, "Y", [](bool a, bool b, bool s) { return s ? b : a; }, 30.0, 4.5, 0.95, 1.2);
        t.cells[m].pins[2].cap = 1.9;
    }
    {
        const int d = add("DFF", 1, 17, 2, {"D", "CK"}, "Q", nullptr, 60.0, 4.5, 1.1, 2.5);
        LibCell& c = t.cells[d];
        c.func = CellFunc::Dff;
        c.pins[1].cap = 0.9;
        c.pins[1].clock = true;
        c.pins[0].x = 1.5 * t.siteWidth;
        c.pins[1].x = 5.5 * t.siteWidth;
        c.setup = 30.0;
        c.hold = 5.0;
        c.leakage = 60.0;
    }
    {
        const int hi = add("TIEHI", 1, 2, 0, {}, "Y", nullptr, 0, 1.0, 0, 0);
        t.cells[hi].func = CellFunc::TieHi;
        t.cells[hi].truth = 1;
        t.cells[hi].name = "TIEHI";
        const int lo = add("TIELO", 1, 2, 0, {}, "Y", nullptr, 0, 1.0, 0, 0);
        t.cells[lo].func = CellFunc::TieLo;
        t.cells[lo].name = "TIELO";
    }
    for (int w : {1, 2, 4, 8, 16}) {
        LibCell c;
        c.family = "FILL";
        c.drive = w;
        c.name = "FILL_X" + std::to_string(w);
        c.func = CellFunc::Fill;
        c.widthSites = w;
        c.width = w * t.siteWidth;
        c.height = t.rowHeight;
        c.area = c.width * c.height;
        c.leakage = 0.2 * w;
        t.cells.push_back(c);
    }
    return t;
}

} // namespace

const Technology& defaultTechnology() {
    static const Technology t = buildEdu45();
    return t;
}

} // namespace circuit
