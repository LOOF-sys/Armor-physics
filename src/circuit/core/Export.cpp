#include "Export.h"
#include <cctype>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

namespace circuit {

namespace {

long dbu(double um) { return std::lround(um * 1000.0); }

std::string defName(const std::string& s) {
    std::string r;
    for (char c : s) {
        if (c == '[' || c == ']') r += '\\';
        r += c;
    }
    return r;
}

std::string vlogName(const std::string& s) {
    bool simple = !s.empty() && (std::isalpha((unsigned char)s[0]) || s[0] == '_');
    for (char c : s) simple = simple && (std::isalnum((unsigned char)c) || c == '_');
    return simple ? s : "\\" + s + " ";
}

// ---------------------------------------------------------------------------
// GDSII stream writer
// ---------------------------------------------------------------------------
enum : uint8_t {
    HEADER = 0x00, BGNLIB = 0x01, LIBNAME = 0x02, UNITS = 0x03, ENDLIB = 0x04, BGNSTR = 0x05, STRNAME = 0x06,
    ENDSTR = 0x07, BOUNDARY = 0x08, PATH = 0x09, SREF = 0x0A, TEXT = 0x0C, LAYER = 0x0D, DATATYPE = 0x0E,
    WIDTH = 0x0F, XY = 0x10, ENDEL = 0x11, SNAME = 0x12, TEXTTYPE = 0x16, STRING = 0x19, STRANS = 0x1A,
    PATHTYPE = 0x21
};

uint64_t toReal8(double v) {
    if (v == 0) return 0;
    uint64_t sign = v < 0 ? 1 : 0;
    v = std::fabs(v);
    int e = 64;
    while (v >= 1.0) { v /= 16.0; ++e; }
    while (v < 1.0 / 16.0) { v *= 16.0; --e; }
    uint64_t mant = (uint64_t)std::llround(v * 72057594037927936.0); // 2^56
    if (mant >= (1ull << 56)) mant = (1ull << 56) - 1;
    return (sign << 63) | (uint64_t(e & 0x7F) << 56) | mant;
}

double fromReal8(uint64_t b) {
    const bool neg = (b >> 63) & 1;
    const int e = int((b >> 56) & 0x7F) - 64;
    const double m = double(b & ((1ull << 56) - 1)) / 72057594037927936.0;
    const double v = m * std::pow(16.0, e);
    return neg ? -v : v;
}

class Gds {
public:
    std::vector<uint8_t> buf;
    void none(uint8_t type) { head(type, 0, 0); }
    void i16(uint8_t type, std::initializer_list<int> v) {
        head(type, 2, v.size() * 2);
        for (int x : v) { buf.push_back(uint8_t((x >> 8) & 0xFF)); buf.push_back(uint8_t(x & 0xFF)); }
    }
    void bits(uint8_t type, uint16_t v) {
        head(type, 1, 2);
        buf.push_back(uint8_t(v >> 8));
        buf.push_back(uint8_t(v & 0xFF));
    }
    void i32(uint8_t type, const std::vector<long>& v) {
        head(type, 3, v.size() * 4);
        for (long x : v) {
            const uint32_t u = (uint32_t)(int32_t)x;
            for (int s = 24; s >= 0; s -= 8) buf.push_back(uint8_t((u >> s) & 0xFF));
        }
    }
    void r8(uint8_t type, std::initializer_list<double> v) {
        head(type, 5, v.size() * 8);
        for (double x : v) {
            const uint64_t u = toReal8(x);
            for (int s = 56; s >= 0; s -= 8) buf.push_back(uint8_t((u >> s) & 0xFF));
        }
    }
    void str(uint8_t type, std::string s) {
        if (s.size() % 2) s += '\0';
        head(type, 6, s.size());
        buf.insert(buf.end(), s.begin(), s.end());
    }
    void rect(int layer, int dt, double x0, double y0, double x1, double y1) {
        none(BOUNDARY);
        i16(LAYER, {layer});
        i16(DATATYPE, {dt});
        i32(XY, {dbu(x0), dbu(y0), dbu(x1), dbu(y0), dbu(x1), dbu(y1), dbu(x0), dbu(y1), dbu(x0), dbu(y0)});
        none(ENDEL);
    }
    void path(int layer, double w, double x0, double y0, double x1, double y1) {
        none(PATH);
        i16(LAYER, {layer});
        i16(DATATYPE, {0});
        i16(PATHTYPE, {2});
        i32(WIDTH, {dbu(w)});
        i32(XY, {dbu(x0), dbu(y0), dbu(x1), dbu(y1)});
        none(ENDEL);
    }
    void text(int layer, const std::string& s, double x, double y) {
        none(TEXT);
        i16(LAYER, {layer});
        i16(TEXTTYPE, {0});
        i32(XY, {dbu(x), dbu(y)});
        str(STRING, s);
        none(ENDEL);
    }
    void beginStruct(const std::string& name, const std::tm& tm) {
        const int y = tm.tm_year + 1900;
        i16(BGNSTR, {y, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec,
                     y, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec});
        str(STRNAME, name);
    }

private:
    void head(uint8_t type, uint8_t dt, size_t len) {
        const size_t total = len + 4;
        buf.push_back(uint8_t((total >> 8) & 0xFF));
        buf.push_back(uint8_t(total & 0xFF));
        buf.push_back(type);
        buf.push_back(dt);
    }
};

std::string gdsName(const std::string& s) {
    std::string r;
    for (char c : s) r += (std::isalnum((unsigned char)c) || c == '_' || c == '$' || c == '?') ? c : '_';
    return r.substr(0, 120);
}

} // namespace

bool writeDef(const Design& d, const std::string& path, std::string& log) {
    std::ofstream f(path);
    if (!f) { log += "error: cannot write " + path + "\n"; return false; }
    const Technology& t = *d.tech;
    f << "VERSION 5.8 ;\nDIVIDERCHAR \"/\" ;\nBUSBITCHARS \"[]\" ;\nDESIGN " << d.name << " ;\n";
    f << "UNITS DISTANCE MICRONS 1000 ;\n";
    f << "DIEAREA ( " << dbu(d.die.x0) << " " << dbu(d.die.y0) << " ) ( " << dbu(d.die.x1) << " " << dbu(d.die.y1) << " ) ;\n\n";
    for (size_t r = 0; r < d.rows.size(); ++r)
        f << "ROW ROW_" << r << " core " << dbu(d.rows[r].x) << " " << dbu(d.rows[r].y) << " " << (d.rows[r].flip ? "FS" : "N")
          << " DO " << d.rows[r].sites << " BY 1 STEP " << dbu(t.siteWidth) << " 0 ;\n";
    f << "\n";
    for (const MetalLayer& m : t.metals) {
        const bool h = m.dir == LayerDir::Horizontal;
        const double extent = h ? d.die.h() : d.die.w();
        f << "TRACKS " << (h ? "Y " : "X ") << dbu(0.5 * m.pitch) << " DO " << (int)(extent / m.pitch) << " STEP " << dbu(m.pitch)
          << " LAYER " << m.name << " ;\n";
    }
    f << "\nCOMPONENTS " << d.insts.size() << " ;\n";
    for (const Instance& i : d.insts) {
        f << "- " << defName(i.name) << " " << t.cells[i.cell].name;
        if (i.placed) f << " + " << (i.fixed ? "FIXED" : "PLACED") << " ( " << dbu(i.x) << " " << dbu(i.y) << " ) " << (i.flip ? "FS" : "N");
        else f << " + UNPLACED";
        f << " ;\n";
    }
    f << "END COMPONENTS\n\nPINS " << d.ports.size() << " ;\n";
    for (const Port& p : d.ports) {
        const bool clk = p.net >= 0 && d.nets[p.net].isClock;
        f << "- " << p.name << " + NET " << (p.net >= 0 ? d.nets[p.net].name : p.name) << " + DIRECTION "
          << (p.dir == PinDirection::Input ? "INPUT" : "OUTPUT") << " + USE " << (clk ? "CLOCK" : "SIGNAL") << "\n";
        f << "  + LAYER " << t.metals[p.layer].name << " ( -35 -35 ) ( 35 35 )";
        if (p.placed) f << "\n  + PLACED ( " << dbu(p.x) << " " << dbu(p.y) << " ) N";
        f << " ;\n";
    }
    f << "END PINS\n\n";
    if (!d.power.empty()) {
        f << "SPECIALNETS 2 ;\n";
        for (int vdd = 1; vdd >= 0; --vdd) {
            f << "- " << (vdd ? "VDD" : "VSS") << " ( * " << (vdd ? "VDD" : "VSS") << " ) + USE " << (vdd ? "POWER" : "GROUND");
            bool first = true;
            for (const PowerStripe& ps : d.power) {
                if (ps.vdd != (vdd == 1)) continue;
                const bool horiz = ps.r.w() >= ps.r.h();
                const long w = dbu(horiz ? ps.r.h() : ps.r.w());
                f << (first ? "\n  + ROUTED " : "\n    NEW ") << t.metals[ps.layer].name << " " << w << " ";
                if (horiz) f << "( " << dbu(ps.r.x0) << " " << dbu(0.5 * (ps.r.y0 + ps.r.y1)) << " ) ( " << dbu(ps.r.x1) << " * )";
                else f << "( " << dbu(0.5 * (ps.r.x0 + ps.r.x1)) << " " << dbu(ps.r.y0) << " ) ( * " << dbu(ps.r.y1) << " )";
                first = false;
            }
            f << " ;\n";
        }
        f << "END SPECIALNETS\n\n";
    }
    f << "NETS " << d.nets.size() << " ;\n";
    for (int n = 0; n < (int)d.nets.size(); ++n) {
        const Net& net = d.nets[n];
        f << "- " << net.name;
        int col = 0;
        for (const PinRef& p : net.pins) {
            if (p.isPort()) f << " ( PIN " << d.ports[p.pin].name << " )";
            else f << " ( " << defName(d.insts[p.inst].name) << " " << t.cells[d.insts[p.inst].cell].pins[p.pin].name << " )";
            if (++col % 4 == 0) f << "\n ";
        }
        if (net.isClock) f << " + USE CLOCK";
        bool first = true;
        if (n < (int)d.wires.size()) {
            for (const WireSeg& w : d.wires[n]) {
                f << (first ? "\n  + ROUTED " : "\n    NEW ") << t.metals[w.layer].name << " ( " << dbu(w.x0) << " " << dbu(w.y0) << " ) ( ";
                f << (dbu(w.x1) == dbu(w.x0) ? std::string("*") : std::to_string(dbu(w.x1))) << " "
                  << (dbu(w.y1) == dbu(w.y0) ? std::string("*") : std::to_string(dbu(w.y1))) << " )";
                first = false;
            }
            for (const ViaInst& v : d.vias[n]) {
                f << (first ? "\n  + ROUTED " : "\n    NEW ") << t.metals[v.lower].name << " ( " << dbu(v.x) << " " << dbu(v.y)
                  << " ) " << t.vias[v.lower].name;
                first = false;
            }
        }
        f << " ;\n";
    }
    f << "END NETS\n\nEND DESIGN\n";
    log += "write_def: " + path + " (" + std::to_string(d.insts.size()) + " components, " + std::to_string(d.nets.size()) + " nets)\n";
    return true;
}

bool writeVerilog(const Design& d, const std::string& path, std::string& log) {
    std::ofstream f(path);
    if (!f) { log += "error: cannot write " + path + "\n"; return false; }
    const Technology& t = *d.tech;
    f << "// Gate-level netlist written by Circuitry (edu45 library)\nmodule " << vlogName(d.name) << " (";
    for (size_t p = 0; p < d.ports.size(); ++p) f << (p ? ", " : "") << vlogName(d.ports[p].name);
    f << ");\n";
    std::set<int> portNets;
    for (const Port& p : d.ports) {
        f << "  " << (p.dir == PinDirection::Input ? "input " : "output ") << vlogName(p.name) << ";\n";
    }
    for (const Port& p : d.ports)
        if (p.net >= 0 && d.nets[p.net].name != p.name) f << "  assign " << (p.dir == PinDirection::Output ? vlogName(p.name) + " = " + vlogName(d.nets[p.net].name) : vlogName(d.nets[p.net].name) + " = " + vlogName(p.name)) << ";\n";
    for (const Net& n : d.nets) {
        bool isPort = false;
        for (const Port& p : d.ports) isPort = isPort || p.name == n.name;
        if (!isPort) f << "  wire " << vlogName(n.name) << ";\n";
    }
    for (const Instance& i : d.insts) {
        if (i.filler) continue;
        const LibCell& c = t.cells[i.cell];
        f << "  " << c.name << " " << vlogName(i.name) << " (";
        bool first = true;
        for (size_t p = 0; p < i.conn.size(); ++p) {
            if (i.conn[p] < 0) continue;
            f << (first ? "" : ", ") << "." << c.pins[p].name << "(" << vlogName(d.nets[i.conn[p]].name) << ")";
            first = false;
        }
        f << ");\n";
    }
    f << "endmodule\n";
    log += "write_verilog: " + path + "\n";
    return true;
}

bool writeGds(const Design& d, const std::string& path, std::string& log) {
    const Technology& t = *d.tech;
    Gds g;
    std::time_t now = std::time(nullptr);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &now);
#else
    tm = *std::localtime(&now);
#endif
    g.i16(HEADER, {600});
    g.i16(BGNLIB, {tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec,
                   tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec});
    g.str(LIBNAME, gdsName(d.name) + ".DB");
    g.r8(UNITS, {0.001, 1e-9}); // 1 database unit = 1 nm, user unit = 1 um
    const int outline = 235;
    std::set<int> used;
    for (const Instance& i : d.insts)
        if (i.placed) used.insert(i.cell);
    for (int ci : used) {
        const LibCell& c = t.cells[ci];
        g.beginStruct(gdsName(c.name), tm);
        g.rect(outline, 0, 0, 0, c.width, c.height);
        g.rect(t.metals[0].gdsLayer, 0, 0, -0.085, c.width, 0.085);          // VSS rail
        g.rect(t.metals[0].gdsLayer, 0, 0, c.height - 0.085, c.width, c.height + 0.085); // VDD rail
        for (const LibPin& p : c.pins) {
            g.rect(t.metals[0].gdsLayer, 0, p.x - 0.035, p.y - 0.1, p.x + 0.035, p.y + 0.1);
            g.text(t.metals[0].gdsLayer, p.name, p.x, p.y);
        }
        g.none(ENDSTR);
    }
    g.beginStruct(gdsName(d.name), tm);
    g.rect(outline, 0, d.die.x0, d.die.y0, d.die.x1, d.die.y1);
    for (const Instance& i : d.insts) {
        if (!i.placed) continue;
        const LibCell& c = t.cells[i.cell];
        g.none(SREF);
        g.str(SNAME, gdsName(c.name));
        if (i.flip) {
            g.bits(STRANS, 0x8000); // reflect about the x axis, then translate up by the cell height
            g.i32(XY, {dbu(i.x), dbu(i.y + c.height)});
        } else {
            g.i32(XY, {dbu(i.x), dbu(i.y)});
        }
        g.none(ENDEL);
    }
    for (const PowerStripe& ps : d.power) g.rect(t.metals[ps.layer].gdsLayer, 0, ps.r.x0, ps.r.y0, ps.r.x1, ps.r.y1);
    size_t wires = 0, viaCount = 0;
    for (size_t n = 0; n < d.wires.size(); ++n) {
        for (const WireSeg& w : d.wires[n]) {
            if (w.x0 == w.x1 && w.y0 == w.y1) continue;
            g.path(t.metals[w.layer].gdsLayer, t.metals[w.layer].width, w.x0, w.y0, w.x1, w.y1);
            ++wires;
        }
        for (const ViaInst& v : d.vias[n]) {
            const double s = 0.5 * t.vias[v.lower].size;
            g.rect(t.vias[v.lower].gdsLayer, 0, v.x - s, v.y - s, v.x + s, v.y + s);
            ++viaCount;
        }
    }
    for (const Port& p : d.ports) {
        if (!p.placed) continue;
        const int L = t.metals[p.layer].gdsLayer;
        g.rect(L, 0, p.x - 0.1, p.y - 0.1, p.x + 0.1, p.y + 0.1);
        g.text(L, p.name, p.x, p.y);
    }
    g.none(ENDSTR);
    g.none(ENDLIB);
    std::ofstream f(path, std::ios::binary);
    if (!f) { log += "error: cannot write " + path + "\n"; return false; }
    f.write((const char*)g.buf.data(), (std::streamsize)g.buf.size());
    std::ostringstream os;
    os << "write_gds: " << path << " (" << used.size() + 1 << " structures, " << d.insts.size() << " references, " << wires
       << " paths, " << viaCount << " vias, " << g.buf.size() / 1024 << " KiB)\n";
    log += os.str();
    return true;
}

GdsCheck checkGds(const std::string& path) {
    GdsCheck c;
    std::ifstream f(path, std::ios::binary);
    if (!f) { c.error = "cannot open " + path; return c; }
    std::vector<uint8_t> b((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    size_t p = 0;
    std::set<std::string> defined, referenced;
    bool inStruct = false, seenHeader = false, seenEnd = false;
    std::string lastStruct;
    while (p + 4 <= b.size()) {
        const size_t len = (size_t(b[p]) << 8) | b[p + 1];
        const uint8_t type = b[p + 2];
        if (len < 4 || (len & 1) || p + len > b.size()) { c.error = "bad record length at byte " + std::to_string(p); return c; }
        const uint8_t* data = b.data() + p + 4;
        const size_t dl = len - 4;
        auto str = [&]() { std::string s((const char*)data, dl); while (!s.empty() && s.back() == '\0') s.pop_back(); return s; };
        ++c.records;
        if (c.records == 1 && type != HEADER) { c.error = "stream does not start with HEADER"; return c; }
        switch (type) {
        case HEADER: seenHeader = true; break;
        case LIBNAME: c.libName = str(); break;
        case UNITS: {
            if (dl != 16) { c.error = "UNITS record has wrong size"; return c; }
            uint64_t u = 0, m = 0;
            for (int k = 0; k < 8; ++k) { u = (u << 8) | data[k]; m = (m << 8) | data[8 + k]; }
            c.userUnit = fromReal8(u);
            c.dbUnitMeters = fromReal8(m);
            break;
        }
        case BGNSTR:
            if (inStruct) { c.error = "nested BGNSTR"; return c; }
            inStruct = true;
            ++c.structures;
            break;
        case STRNAME: lastStruct = str(); defined.insert(lastStruct); c.topName = lastStruct; break;
        case ENDSTR:
            if (!inStruct) { c.error = "ENDSTR without BGNSTR"; return c; }
            inStruct = false;
            break;
        case BOUNDARY: ++c.boundaries; break;
        case PATH: ++c.paths; break;
        case SREF: ++c.srefs; break;
        case TEXT: ++c.texts; break;
        case SNAME: referenced.insert(str()); break;
        case XY:
            if (dl % 8) { c.error = "XY record not a list of point pairs"; return c; }
            break;
        case ENDLIB: seenEnd = true; break;
        default: break;
        }
        p += len;
        if (seenEnd) break;
    }
    if (!seenHeader || !seenEnd) { c.error = "missing HEADER or ENDLIB"; return c; }
    if (inStruct) { c.error = "unterminated structure"; return c; }
    for (const std::string& r : referenced)
        if (!defined.count(r)) { c.error = "reference to undefined structure " + r; return c; }
    if (std::fabs(c.userUnit - 0.001) > 1e-9 || std::fabs(c.dbUnitMeters - 1e-9) > 1e-18) { c.error = "unexpected UNITS"; return c; }
    c.ok = true;
    return c;
}

} // namespace circuit
