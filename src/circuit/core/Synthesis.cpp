// Elaboration + logic synthesis + technology mapping.
//
// 1. Elaborate: flatten the module hierarchy (parameters per instance), create a
//    signal per declared bit, and turn continuous assigns and always blocks into
//    a structurally hashed logic DAG (AND / OR / XOR / NOT / MUX with constant
//    propagation). always @(posedge) blocks are symbolically executed with
//    non-blocking semantics: each assigned register bit gets a next-state function.
// 2. Resolve: substitute every combinational signal by its driver (global
//    constant propagation / redundancy removal), keeping cut points at inputs,
//    flip-flop outputs, cell-instance outputs and combinational loops.
// 3. Map: greedy tree covering from the roots (outputs, flip-flop D pins, cell
//    inputs) onto the library: NAND2/3, NOR2/3, AOI21, OAI21, AND2/3, OR2/3,
//    XOR2, XNOR2, MUX2, INV, DFF, TIEHI/TIELO. Dead logic is never mapped.
#include "Verilog.h"
#include "VerilogAst.h"
#include <algorithm>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>

namespace circuit {
using namespace vlog;

namespace {

struct SynthError : std::runtime_error {
    explicit SynthError(const std::string& m) : std::runtime_error(m) {}
};

// ---------------------------------------------------------------------------
// Logic DAG
// ---------------------------------------------------------------------------
enum class Op : uint8_t { C0, C1, Var, Not, And, Or, Xor, Mux };
struct Node {
    Op op = Op::C0;
    int a = -1, b = -1, c = -1;
    int scope = 0;
};

struct NodeKey {
    uint8_t op;
    int a, b, c;
    bool operator==(const NodeKey& o) const { return op == o.op && a == o.a && b == o.b && c == o.c; }
};
struct NodeKeyHash {
    size_t operator()(const NodeKey& k) const {
        uint64_t h = 0x9E3779B97F4A7C15ull * (k.op + 1);
        h ^= uint64_t(uint32_t(k.a)) + 0x9E3779B97F4A7C15ull + (h << 6) + (h >> 2);
        h ^= uint64_t(uint32_t(k.b)) + 0xC2B2AE3D27D4EB4Full + (h << 6) + (h >> 2);
        h ^= uint64_t(uint32_t(k.c)) + 0x165667B19E3779F9ull + (h << 6) + (h >> 2);
        return size_t(h);
    }
};

class Logic {
public:
    std::vector<Node> nodes;
    std::unordered_map<NodeKey, int, NodeKeyHash> table;
    int scope = 0;

    Logic() {
        nodes.push_back({Op::C0});
        nodes.push_back({Op::C1});
    }
    Op op(int n) const { return nodes[n].op; }
    int make(Op o, int a, int b = -1, int c = -1) {
        const NodeKey k{uint8_t(o), a, b, c};
        auto it = table.find(k);
        if (it != table.end()) return it->second;
        Node n;
        n.op = o; n.a = a; n.b = b; n.c = c; n.scope = scope;
        nodes.push_back(n);
        const int id = (int)nodes.size() - 1;
        table.emplace(k, id);
        return id;
    }
    int var(int sig) { return make(Op::Var, sig); }
    int NOT(int a) {
        if (a == 0) return 1;
        if (a == 1) return 0;
        if (op(a) == Op::Not) return nodes[a].a;
        return make(Op::Not, a);
    }
    bool complementary(int a, int b) const {
        return (op(a) == Op::Not && nodes[a].a == b) || (op(b) == Op::Not && nodes[b].a == a);
    }
    int AND(int a, int b) {
        if (a == 0 || b == 0) return 0;
        if (a == 1) return b;
        if (b == 1) return a;
        if (a == b) return a;
        if (complementary(a, b)) return 0;
        if (a > b) std::swap(a, b);
        return make(Op::And, a, b);
    }
    int OR(int a, int b) {
        if (a == 1 || b == 1) return 1;
        if (a == 0) return b;
        if (b == 0) return a;
        if (a == b) return a;
        if (complementary(a, b)) return 1;
        if (a > b) std::swap(a, b);
        return make(Op::Or, a, b);
    }
    int XOR(int a, int b) {
        if (a == 0) return b;
        if (b == 0) return a;
        if (a == 1) return NOT(b);
        if (b == 1) return NOT(a);
        if (a == b) return 0;
        if (complementary(a, b)) return 1;
        const bool na = op(a) == Op::Not, nb = op(b) == Op::Not;
        if (na && nb) return XOR(nodes[a].a, nodes[b].a);
        if (na) return NOT(XOR(nodes[a].a, b));
        if (nb) return NOT(XOR(a, nodes[b].a));
        if (a > b) std::swap(a, b);
        return make(Op::Xor, a, b);
    }
    // s ? b : a
    int MUX(int s, int a, int b) {
        if (s == 0) return a;
        if (s == 1) return b;
        if (a == b) return a;
        if (a == 0 && b == 1) return s;
        if (a == 1 && b == 0) return NOT(s);
        if (a == 0) return AND(s, b);
        if (b == 0) return AND(NOT(s), a);
        if (a == 1) return OR(NOT(s), b);
        if (b == 1) return OR(s, a);
        if (op(s) == Op::Not) return MUX(nodes[s].a, b, a);
        return make(Op::Mux, s, a, b);
    }
};

using Bits = std::vector<int>; // literals, LSB first

// ---------------------------------------------------------------------------
// Elaboration
// ---------------------------------------------------------------------------
struct Signal {
    std::string name;
    enum Kind : uint8_t { Undriven, Comb, Input, Reg, CellOut } kind = Undriven;
    int driver = -1;  // Comb: literal; Reg: next-state literal; CellOut: cell index
    int clock = -1;   // Reg: clock signal
    bool isTopOut = false;
};

struct VecInfo {
    std::vector<int> bits;  // signal per bit, index = (bit - lo)
    int lo = 0, hi = 0;     // declared index range
    bool isReg = false;
    Decl::Dir dir = Decl::None;
    int width() const { return (int)bits.size(); }
};

struct Scope {
    std::string prefix;
    const Module* mod = nullptr;
    std::unordered_map<std::string, VecInfo> vars;
    std::unordered_map<std::string, long long> params;
    int id = 0;
};

struct CellInst {
    std::string name;
    int cell = -1;
    std::vector<int> inLit;  // per lib input pin
    int outSig = -1;
    int scope = 0;
};

class Elaborator {
public:
    Elaborator(const std::vector<std::unique_ptr<Module>>& mods, const Technology& tech, std::string& log)
        : mods_(mods), tech_(tech), log_(log) {}

    void run(const std::string& top, Design& d, const SynthOptions& opt, SynthStats& stats);

private:
    const std::vector<std::unique_ptr<Module>>& mods_;
    const Technology& tech_;
    std::string& log_;
    Logic L;
    std::vector<Signal> sigs_;
    std::vector<std::string> scopeNames_;
    std::vector<CellInst> cells_;
    int depth_ = 0;
    std::set<int> warnedUndriven_;

    const Module* findModule(const std::string& n) const {
        for (const auto& m : mods_)
            if (m->name == n) return m.get();
        return nullptr;
    }
    [[noreturn]] void fail(const Scope& s, int line, const std::string& msg) const {
        throw SynthError((s.mod ? s.mod->file + ":" + std::to_string(line) + ": " : std::string()) + msg);
    }
    int newSignal(const std::string& n) {
        Signal s;
        s.name = n;
        sigs_.push_back(s);
        return (int)sigs_.size() - 1;
    }
    void drive(const Scope& s, int line, int sig, int lit) {
        Signal& g = sigs_[sig];
        if (g.kind != Signal::Undriven) fail(s, line, "multiple drivers for " + g.name);
        g.kind = Signal::Comb;
        g.driver = lit;
    }

    Scope elaborate(const Module& m, const std::string& prefix, const std::map<std::string, long long>& overrides);
    VecInfo& declare(Scope& s, const std::string& name, int hi, int lo, bool isReg, Decl::Dir dir);
    VecInfo& lookup(Scope& s, const std::string& name, int line);

    long long constEval(const Expr& e, const Scope& s) const;
    int widthOf(const Expr& e, Scope& s);
    Bits eval(const Expr& e, Scope& s, int ctx, const std::map<int, int>* env);
    std::vector<int> lvalue(const Expr& e, Scope& s);
    int readBit(int sig, const std::map<int, int>* env) {
        if (env) {
            auto it = env->find(sig);
            if (it != env->end()) return it->second;
        }
        return L.var(sig);
    }

    // arithmetic
    Bits extend(Bits b, int w) const { b.resize(std::max<size_t>(1, w), 0); return b; }
    Bits add(const Bits& a, const Bits& b, int cin, int w, int* coutOut = nullptr);
    Bits mul(const Bits& a, const Bits& b, int w);
    int reduce(const Bits& b, Op op);
    int equal(const Bits& a, const Bits& b);
    int lessThan(const Bits& a, const Bits& b);
    Bits shiftConst(const Bits& a, long long k, bool left, int w) const;
    Bits shiftVar(const Bits& a, const Bits& amt, bool left, int w);

    // always blocks
    void execAlways(const Always& al, Scope& s);
    void exec(const Stmt& st, Scope& s, std::map<int, int>& env, bool seq, const std::map<int, int>& outer);
    int baseValue(int sig, bool seq, const std::map<int, int>& outer) {
        auto it = outer.find(sig);
        if (it != outer.end()) return it->second;
        return seq ? L.var(sig) : 0;
    }

    void instantiate(const Inst& inst, Scope& s);

    // resolution + mapping
    std::unordered_map<int, int> memo_;
    std::vector<uint8_t> sigState_;
    std::vector<int> sigRes_;
    std::vector<int> loopCuts_;
    int resolveLit(int n);
    int resolveSig(int s);
};

VecInfo& Elaborator::declare(Scope& s, const std::string& name, int hi, int lo, bool isReg, Decl::Dir dir) {
    auto it = s.vars.find(name);
    if (it != s.vars.end()) {
        VecInfo& v = it->second;
        v.isReg = v.isReg || isReg;
        if (dir != Decl::None) v.dir = dir;
        return v;
    }
    VecInfo v;
    v.hi = hi;
    v.lo = lo;
    v.isReg = isReg;
    v.dir = dir;
    const int a = std::min(hi, lo), b = std::max(hi, lo);
    const bool scalar = (hi == 0 && lo == 0 && !s.vars.count("$vector$" + name));
    for (int i = a; i <= b; ++i) {
        const std::string bitName = scalar ? s.prefix + name : s.prefix + name + "[" + std::to_string(i) + "]";
        v.bits.push_back(newSignal(bitName));
    }
    return s.vars.emplace(name, std::move(v)).first->second;
}

VecInfo& Elaborator::lookup(Scope& s, const std::string& name, int line) {
    auto it = s.vars.find(name);
    if (it != s.vars.end()) return it->second;
    (void)line;
    return declare(s, name, 0, 0, false, Decl::None); // implicit 1-bit wire
}

long long Elaborator::constEval(const Expr& e, const Scope& s) const {
    switch (e.kind) {
    case Expr::Number: {
        long long v = 0;
        for (size_t i = 0; i < e.bits.size() && i < 63; ++i) v |= (long long)e.bits[i] << i;
        return v;
    }
    case Expr::Ident: {
        auto it = s.params.find(e.name);
        if (it == s.params.end()) fail(s, e.line, "'" + e.name + "' is not a constant");
        return it->second;
    }
    case Expr::Unary: {
        const long long a = constEval(*e.args[0], s);
        if (e.name == "-") return -a;
        if (e.name == "+") return a;
        if (e.name == "~") return ~a;
        if (e.name == "!") return !a;
        break;
    }
    case Expr::Binary: {
        const long long a = constEval(*e.args[0], s), b = constEval(*e.args[1], s);
        const std::string& o = e.name;
        if (o == "+") return a + b;
        if (o == "-") return a - b;
        if (o == "*") return a * b;
        if (o == "/") return b ? a / b : 0;
        if (o == "%") return b ? a % b : 0;
        if (o == "<<" || o == "<<<") return a << b;
        if (o == ">>" || o == ">>>") return a >> b;
        if (o == "&") return a & b;
        if (o == "|") return a | b;
        if (o == "^") return a ^ b;
        if (o == "==") return a == b;
        if (o == "!=") return a != b;
        if (o == "<") return a < b;
        if (o == "<=") return a <= b;
        if (o == ">") return a > b;
        if (o == ">=") return a >= b;
        if (o == "&&") return a && b;
        if (o == "||") return a || b;
        if (o == "**") { long long r = 1; for (long long i = 0; i < b && i < 63; ++i) r *= a; return r; }
        break;
    }
    case Expr::Ternary: return constEval(*e.args[0], s) ? constEval(*e.args[1], s) : constEval(*e.args[2], s);
    default: break;
    }
    fail(s, e.line, "expression is not constant");
}

int Elaborator::widthOf(const Expr& e, Scope& s) {
    switch (e.kind) {
    case Expr::Ident: {
        if (s.params.count(e.name)) return 32;
        return lookup(s, e.name, e.line).width();
    }
    case Expr::Number: return e.width > 0 ? e.width : (int)e.bits.size();
    case Expr::Index: return 1;
    case Expr::Slice: {
        if (e.name == "+:" || e.name == "-:") return (int)constEval(*e.args[2], s);
        return (int)std::llabs(constEval(*e.args[1], s) - constEval(*e.args[2], s)) + 1;
    }
    case Expr::Concat: {
        int w = 0;
        for (const ExprP& a : e.args) w += widthOf(*a, s);
        return w;
    }
    case Expr::Repl: {
        int w = 0;
        for (size_t i = 1; i < e.args.size(); ++i) w += widthOf(*e.args[i], s);
        return (int)constEval(*e.args[0], s) * w;
    }
    case Expr::Unary:
        if (e.name == "~" || e.name == "-" || e.name == "+") return widthOf(*e.args[0], s);
        return 1;
    case Expr::Binary: {
        const std::string& o = e.name;
        if (o == "==" || o == "!=" || o == "===" || o == "!==" || o == "<" || o == "<=" || o == ">" || o == ">=" ||
            o == "&&" || o == "||")
            return 1;
        if (o == "<<" || o == ">>" || o == "<<<" || o == ">>>") return widthOf(*e.args[0], s);
        return std::max(widthOf(*e.args[0], s), widthOf(*e.args[1], s));
    }
    case Expr::Ternary: return std::max(widthOf(*e.args[1], s), widthOf(*e.args[2], s));
    }
    return 1;
}

Bits Elaborator::add(const Bits& a, const Bits& b, int cin, int w, int* coutOut) {
    Bits r(w);
    int c = cin;
    for (int i = 0; i < w; ++i) {
        const int x = i < (int)a.size() ? a[i] : 0;
        const int y = i < (int)b.size() ? b[i] : 0;
        const int p = L.XOR(x, y);
        r[i] = L.XOR(p, c);
        c = L.OR(L.AND(x, y), L.AND(c, p));
    }
    if (coutOut) *coutOut = c;
    return r;
}

Bits Elaborator::mul(const Bits& a, const Bits& b, int w) {
    Bits acc(w, 0);
    for (int i = 0; i < (int)b.size() && i < w; ++i) {
        if (b[i] == 0) continue;
        Bits pp(w, 0);
        for (int j = 0; j + i < w && j < (int)a.size(); ++j) pp[j + i] = L.AND(a[j], b[i]);
        acc = add(acc, pp, 0, w);
    }
    return acc;
}

int Elaborator::reduce(const Bits& b, Op op) {
    if (b.empty()) return 0;
    std::vector<int> cur = b;
    while (cur.size() > 1) { // balanced tree keeps logic depth logarithmic
        std::vector<int> next;
        for (size_t i = 0; i + 1 < cur.size(); i += 2)
            next.push_back(op == Op::And ? L.AND(cur[i], cur[i + 1])
                           : op == Op::Or ? L.OR(cur[i], cur[i + 1])
                                          : L.XOR(cur[i], cur[i + 1]));
        if (cur.size() & 1) next.push_back(cur.back());
        cur.swap(next);
    }
    return cur[0];
}

int Elaborator::equal(const Bits& a, const Bits& b) {
    const size_t w = std::max(a.size(), b.size());
    Bits diff;
    for (size_t i = 0; i < w; ++i) diff.push_back(L.XOR(i < a.size() ? a[i] : 0, i < b.size() ? b[i] : 0));
    return L.NOT(reduce(diff, Op::Or));
}

int Elaborator::lessThan(const Bits& a, const Bits& b) {
    const int w = (int)std::max(a.size(), b.size());
    Bits nb(w);
    for (int i = 0; i < w; ++i) nb[i] = L.NOT(i < (int)b.size() ? b[i] : 0);
    int cout = 0;
    add(a, nb, 1, w, &cout); // a - b: carry out = (a >= b)
    return L.NOT(cout);
}

Bits Elaborator::shiftConst(const Bits& a, long long k, bool left, int w) const {
    Bits r(w, 0);
    for (int i = 0; i < w; ++i) {
        const long long src = left ? i - k : i + k;
        if (src >= 0 && src < (long long)a.size()) r[i] = a[(size_t)src];
    }
    return r;
}

Bits Elaborator::shiftVar(const Bits& a, const Bits& amt, bool left, int w) {
    Bits cur = extend(a, w);
    for (size_t j = 0; j < amt.size() && j < 16; ++j) {
        const Bits sh = shiftConst(cur, 1ll << j, left, w);
        for (int i = 0; i < w; ++i) cur[i] = L.MUX(amt[j], cur[i], sh[i]);
    }
    for (size_t j = 16; j < amt.size(); ++j) { // huge shift amounts zero the result
        const int big = amt[j];
        for (int i = 0; i < w; ++i) cur[i] = L.AND(cur[i], L.NOT(big));
    }
    return cur;
}

Bits Elaborator::eval(const Expr& e, Scope& s, int ctx, const std::map<int, int>* env) {
    switch (e.kind) {
    case Expr::Number: {
        Bits r;
        for (uint8_t b : e.bits) r.push_back(b ? 1 : 0);
        if (e.width > 0) r.resize(e.width, 0);
        return r;
    }
    case Expr::Ident: {
        auto pit = s.params.find(e.name);
        if (pit != s.params.end()) {
            Bits r;
            for (int i = 0; i < 32; ++i) r.push_back(((unsigned long long)pit->second >> i) & 1 ? 1 : 0);
            return r;
        }
        const VecInfo& v = lookup(s, e.name, e.line);
        Bits r;
        for (int sig : v.bits) r.push_back(readBit(sig, env));
        return r;
    }
    case Expr::Index: {
        const Expr& base = *e.args[0];
        Bits bv = eval(base, s, 0, env);
        int lo = 0;
        if (base.kind == Expr::Ident && !s.params.count(base.name)) lo = std::min(lookup(s, base.name, e.line).lo, lookup(s, base.name, e.line).hi);
        try {
            const long long idx = constEval(*e.args[1], s) - lo;
            if (idx < 0 || idx >= (long long)bv.size()) return {0};
            return {bv[(size_t)idx]};
        } catch (const SynthError&) {
            // variable index: multiplexer tree
            Bits sel = eval(*e.args[1], s, 0, env);
            if (lo != 0) {
                Bits off;
                for (int i = 0; i < 32; ++i) off.push_back(((unsigned)(-lo) >> i) & 1);
                sel = add(sel, off, 0, (int)std::max<size_t>(sel.size(), 8));
            }
            const Bits shifted = shiftVar(bv, sel, false, (int)bv.size());
            return {shifted.empty() ? 0 : shifted[0]};
        }
    }
    case Expr::Slice: {
        const Expr& base = *e.args[0];
        Bits bv = eval(base, s, 0, env);
        int lo = 0;
        if (base.kind == Expr::Ident && !s.params.count(base.name)) {
            const VecInfo& v = lookup(s, base.name, e.line);
            lo = std::min(v.lo, v.hi);
        }
        long long a, b;
        if (e.name == "+:") { a = constEval(*e.args[1], s); b = a + constEval(*e.args[2], s) - 1; }
        else if (e.name == "-:") { b = constEval(*e.args[1], s); a = b - constEval(*e.args[2], s) + 1; }
        else { a = constEval(*e.args[1], s); b = constEval(*e.args[2], s); }
        const long long from = std::min(a, b) - lo, to = std::max(a, b) - lo;
        Bits r;
        for (long long i = from; i <= to; ++i) r.push_back(i >= 0 && i < (long long)bv.size() ? bv[(size_t)i] : 0);
        return r;
    }
    case Expr::Concat: {
        Bits r;
        for (int i = (int)e.args.size() - 1; i >= 0; --i) {
            Bits p = eval(*e.args[i], s, 0, env);
            p = extend(p, widthOf(*e.args[i], s));
            r.insert(r.end(), p.begin(), p.end());
        }
        return r;
    }
    case Expr::Repl: {
        const long long n = constEval(*e.args[0], s);
        Bits unit;
        for (int i = (int)e.args.size() - 1; i >= 1; --i) {
            Bits p = extend(eval(*e.args[i], s, 0, env), widthOf(*e.args[i], s));
            unit.insert(unit.end(), p.begin(), p.end());
        }
        Bits r;
        for (long long k = 0; k < n; ++k) r.insert(r.end(), unit.begin(), unit.end());
        return r;
    }
    case Expr::Unary: {
        const std::string& o = e.name;
        if (o == "~" || o == "-" || o == "+") {
            const int w = std::max(ctx, widthOf(*e.args[0], s));
            Bits a = extend(eval(*e.args[0], s, w, env), w);
            if (o == "+") return a;
            for (int& x : a) x = L.NOT(x);
            if (o == "~") return a;
            Bits one(w, 0);
            one[0] = 1;
            return add(a, one, 0, w);
        }
        const Bits a = eval(*e.args[0], s, 0, env);
        if (o == "!") return {L.NOT(reduce(a, Op::Or))};
        if (o == "&") return {reduce(a, Op::And)};
        if (o == "|") return {reduce(a, Op::Or)};
        if (o == "^") return {reduce(a, Op::Xor)};
        if (o == "~&") return {L.NOT(reduce(a, Op::And))};
        if (o == "~|") return {L.NOT(reduce(a, Op::Or))};
        return {L.NOT(reduce(a, Op::Xor))}; // ~^ ^~
    }
    case Expr::Binary: {
        const std::string& o = e.name;
        if (o == "&&" || o == "||") {
            const int a = reduce(eval(*e.args[0], s, 0, env), Op::Or);
            const int b = reduce(eval(*e.args[1], s, 0, env), Op::Or);
            return {o == "&&" ? L.AND(a, b) : L.OR(a, b)};
        }
        if (o == "==" || o == "!=" || o == "===" || o == "!==" || o == "<" || o == "<=" || o == ">" || o == ">=") {
            const int w = std::max(widthOf(*e.args[0], s), widthOf(*e.args[1], s));
            const Bits a = extend(eval(*e.args[0], s, w, env), w), b = extend(eval(*e.args[1], s, w, env), w);
            if (o == "==" || o == "===") return {equal(a, b)};
            if (o == "!=" || o == "!==") return {L.NOT(equal(a, b))};
            if (o == "<") return {lessThan(a, b)};
            if (o == ">") return {lessThan(b, a)};
            if (o == "<=") return {L.NOT(lessThan(b, a))};
            return {L.NOT(lessThan(a, b))};
        }
        if (o == "<<" || o == ">>" || o == "<<<" || o == ">>>") {
            const int w = std::max(ctx, widthOf(*e.args[0], s));
            const Bits a = extend(eval(*e.args[0], s, w, env), w);
            const bool left = o[0] == '<';
            try {
                return shiftConst(a, constEval(*e.args[1], s), left, w);
            } catch (const SynthError&) {
                return shiftVar(a, eval(*e.args[1], s, 0, env), left, w);
            }
        }
        if (o == "/" || o == "%" || o == "**") {
            const long long v = constEval(e, s);
            Bits r;
            for (int i = 0; i < 64; ++i) r.push_back(((unsigned long long)v >> i) & 1);
            return extend(r, std::max(ctx, 32));
        }
        const int w = std::max({ctx, widthOf(*e.args[0], s), widthOf(*e.args[1], s)});
        const Bits a = extend(eval(*e.args[0], s, w, env), w), b = extend(eval(*e.args[1], s, w, env), w);
        Bits r(w);
        if (o == "+") return add(a, b, 0, w);
        if (o == "-") {
            Bits nb(w);
            for (int i = 0; i < w; ++i) nb[i] = L.NOT(b[i]);
            return add(a, nb, 1, w);
        }
        if (o == "*") return mul(a, b, w);
        for (int i = 0; i < w; ++i) {
            if (o == "&") r[i] = L.AND(a[i], b[i]);
            else if (o == "|") r[i] = L.OR(a[i], b[i]);
            else if (o == "^") r[i] = L.XOR(a[i], b[i]);
            else if (o == "~^" || o == "^~") r[i] = L.NOT(L.XOR(a[i], b[i]));
            else fail(s, e.line, "unsupported operator '" + o + "'");
        }
        return r;
    }
    case Expr::Ternary: {
        const int c = reduce(eval(*e.args[0], s, 0, env), Op::Or);
        const int w = std::max({ctx, widthOf(*e.args[1], s), widthOf(*e.args[2], s)});
        const Bits a = extend(eval(*e.args[1], s, w, env), w), b = extend(eval(*e.args[2], s, w, env), w);
        Bits r(w);
        for (int i = 0; i < w; ++i) r[i] = L.MUX(c, b[i], a[i]);
        return r;
    }
    }
    return {0};
}

std::vector<int> Elaborator::lvalue(const Expr& e, Scope& s) {
    switch (e.kind) {
    case Expr::Ident: return lookup(s, e.name, e.line).bits;
    case Expr::Index: {
        if (e.args[0]->kind != Expr::Ident) fail(s, e.line, "unsupported assignment target");
        const VecInfo& v = lookup(s, e.args[0]->name, e.line);
        const long long idx = constEval(*e.args[1], s) - std::min(v.lo, v.hi);
        if (idx < 0 || idx >= v.width()) fail(s, e.line, "bit index out of range");
        return {v.bits[(size_t)idx]};
    }
    case Expr::Slice: {
        if (e.args[0]->kind != Expr::Ident) fail(s, e.line, "unsupported assignment target");
        const VecInfo& v = lookup(s, e.args[0]->name, e.line);
        long long a, b;
        if (e.name == "+:") { a = constEval(*e.args[1], s); b = a + constEval(*e.args[2], s) - 1; }
        else if (e.name == "-:") { b = constEval(*e.args[1], s); a = b - constEval(*e.args[2], s) + 1; }
        else { a = constEval(*e.args[1], s); b = constEval(*e.args[2], s); }
        const int lo = std::min(v.lo, v.hi);
        std::vector<int> r;
        for (long long i = std::min(a, b); i <= std::max(a, b); ++i) {
            if (i - lo < 0 || i - lo >= v.width()) fail(s, e.line, "part select out of range");
            r.push_back(v.bits[(size_t)(i - lo)]);
        }
        return r;
    }
    case Expr::Concat: {
        std::vector<int> r;
        for (int i = (int)e.args.size() - 1; i >= 0; --i) {
            std::vector<int> p = lvalue(*e.args[i], s);
            r.insert(r.end(), p.begin(), p.end());
        }
        return r;
    }
    default: fail(s, e.line, "unsupported assignment target");
    }
}

void Elaborator::exec(const Stmt& st, Scope& s, std::map<int, int>& env, bool seq, const std::map<int, int>& outer) {
    switch (st.kind) {
    case Stmt::Nop: return;
    case Stmt::Block:
        for (const StmtP& c : st.body) exec(*c, s, env, seq, outer);
        return;
    case Stmt::Assign: {
        const std::vector<int> tgt = lvalue(*st.lhs, s);
        // Non-blocking assignments read the values from before the clock edge.
        const bool seeUpdates = !seq || st.blocking;
        std::map<int, int> view = outer;
        for (auto& kv : env) view[kv.first] = kv.second;
        const Bits v = extend(eval(*st.rhs, s, (int)tgt.size(), seeUpdates ? &view : nullptr), (int)tgt.size());
        for (size_t i = 0; i < tgt.size(); ++i) env[tgt[i]] = v[i];
        return;
    }
    case Stmt::If: {
        std::map<int, int> view = outer;
        for (auto& kv : env) view[kv.first] = kv.second;
        const int c = reduce(eval(*st.cond, s, 0, seq ? nullptr : &view), Op::Or);
        std::map<int, int> te = env, ee = env;
        exec(*st.thenS, s, te, seq, outer);
        if (st.elseS) exec(*st.elseS, s, ee, seq, outer);
        std::set<int> keys;
        for (auto& kv : te) keys.insert(kv.first);
        for (auto& kv : ee) keys.insert(kv.first);
        for (int k : keys) {
            const int base = env.count(k) ? env[k] : baseValue(k, seq, outer);
            const int tv = te.count(k) ? te[k] : base;
            const int ev = ee.count(k) ? ee[k] : base;
            env[k] = L.MUX(c, ev, tv);
        }
        return;
    }
    case Stmt::Case: {
        std::map<int, int> view = outer;
        for (auto& kv : env) view[kv.first] = kv.second;
        const Bits sel = eval(*st.cond, s, 0, seq ? nullptr : &view);
        std::map<int, int> result = env;
        for (const CaseItem& it : st.items)
            if (it.labels.empty()) exec(*it.body, s, result, seq, outer);
        for (int i = (int)st.items.size() - 1; i >= 0; --i) {
            const CaseItem& it = st.items[i];
            if (it.labels.empty()) continue;
            int match = 0;
            for (const ExprP& lab : it.labels) {
                const Bits lv = eval(*lab, s, (int)sel.size(), nullptr);
                Bits diff;
                for (size_t b = 0; b < sel.size(); ++b) {
                    const bool care = !(st.wildcard && lab->kind == Expr::Number && b < lab->care.size() && !lab->care[b]);
                    if (care) diff.push_back(L.XOR(sel[b], b < lv.size() ? lv[b] : 0));
                }
                match = L.OR(match, L.NOT(reduce(diff, Op::Or)));
            }
            std::map<int, int> ie = env;
            exec(*it.body, s, ie, seq, outer);
            std::set<int> keys;
            for (auto& kv : result) keys.insert(kv.first);
            for (auto& kv : ie) keys.insert(kv.first);
            for (int k : keys) {
                const int base = env.count(k) ? env[k] : baseValue(k, seq, outer);
                const int rv = result.count(k) ? result[k] : base;
                const int iv = ie.count(k) ? ie[k] : base;
                result[k] = L.MUX(match, rv, iv);
            }
        }
        env = result;
        return;
    }
    }
}

void Elaborator::execAlways(const Always& al, Scope& s) {
    std::map<int, int> env;
    const std::map<int, int> outer;
    exec(*al.body, s, env, al.sequential, outer);
    if (al.sequential) {
        const VecInfo& ck = lookup(s, al.clock, al.line);
        for (auto& kv : env) {
            Signal& g = sigs_[kv.first];
            if (g.kind != Signal::Undriven) fail(s, al.line, "multiple drivers for register " + g.name);
            g.kind = Signal::Reg;
            g.driver = kv.second;
            g.clock = ck.bits[0];
        }
        if (!al.asyncSignals.empty())
            log_ += "note: asynchronous reset/set (" + al.asyncSignals[0] + ") synthesised as synchronous\n";
    } else {
        for (auto& kv : env) drive(s, al.line, kv.first, kv.second);
    }
}

void Elaborator::instantiate(const Inst& inst, Scope& s) {
    const int cellIdx = tech_.findCell(inst.type);
    if (cellIdx >= 0) {
        const LibCell& lc = tech_.cells[cellIdx];
        CellInst ci;
        ci.name = s.prefix + inst.name;
        ci.cell = cellIdx;
        ci.scope = s.id;
        ci.inLit.assign(lc.numInputs, 0);
        for (size_t k = 0; k < inst.conns.size(); ++k) {
            const Conn& c = inst.conns[k];
            int pin = c.port.empty() ? (int)k : lc.findPin(c.port);
            if (pin < 0 || pin >= (int)lc.pins.size()) fail(s, inst.line, "cell " + lc.name + " has no pin " + c.port);
            if (!c.expr) continue;
            if (lc.pins[pin].dir == PinDirection::Input) {
                ci.inLit[pin] = eval(*c.expr, s, 1, nullptr)[0];
            } else {
                const std::vector<int> t = lvalue(*c.expr, s);
                if (t.size() != 1) fail(s, inst.line, "cell output must connect to a single bit");
                ci.outSig = t[0];
            }
        }
        if (ci.outSig >= 0) {
            Signal& g = sigs_[ci.outSig];
            if (g.kind != Signal::Undriven) fail(s, inst.line, "multiple drivers for " + g.name);
            g.kind = Signal::CellOut;
            g.driver = (int)cells_.size();
        }
        cells_.push_back(ci);
        return;
    }
    const Module* child = findModule(inst.type);
    if (!child) fail(s, inst.line, "unknown module or cell '" + inst.type + "'");
    if (++depth_ > 64) fail(s, inst.line, "hierarchy too deep (recursive instantiation?)");
    std::map<std::string, long long> overrides;
    {
        std::vector<std::string> overridable;
        for (const Param& p : child->params)
            if (!p.local) overridable.push_back(p.name);
        for (size_t k = 0; k < inst.params.size(); ++k) {
            const Conn& c = inst.params[k];
            if (!c.expr) continue;
            const std::string name = c.port.empty() ? (k < overridable.size() ? overridable[k] : "") : c.port;
            if (!name.empty()) overrides[name] = constEval(*c.expr, s);
        }
    }
    Scope cs = elaborate(*child, s.prefix + inst.name + "/", overrides);
    --depth_;
    L.scope = s.id;
    for (size_t k = 0; k < inst.conns.size(); ++k) {
        const Conn& c = inst.conns[k];
        const std::string port = c.port.empty() ? (k < child->ports.size() ? child->ports[k] : "") : c.port;
        auto it = cs.vars.find(port);
        if (port.empty() || it == cs.vars.end()) fail(s, inst.line, "module " + child->name + " has no port " + c.port);
        if (!c.expr) continue;
        VecInfo& cv = it->second;
        if (cv.dir == Decl::Out) {
            const std::vector<int> t = lvalue(*c.expr, s);
            for (size_t i = 0; i < t.size() && i < cv.bits.size(); ++i) drive(s, inst.line, t[i], L.var(cv.bits[i]));
        } else {
            const Bits v = extend(eval(*c.expr, s, cv.width(), nullptr), cv.width());
            for (size_t i = 0; i < cv.bits.size(); ++i) drive(s, inst.line, cv.bits[i], v[i]);
        }
    }
}

Scope Elaborator::elaborate(const Module& m, const std::string& prefix, const std::map<std::string, long long>& overrides) {
    Scope s;
    s.prefix = prefix;
    s.mod = &m;
    s.id = (int)scopeNames_.size();
    scopeNames_.push_back(prefix);
    L.scope = s.id;
    for (const Param& p : m.params) {
        auto it = overrides.find(p.name);
        s.params[p.name] = (it != overrides.end() && !p.local) ? it->second : constEval(*p.value, s);
    }
    for (const Decl& d : m.decls) {
        int hi = 0, lo = 0;
        if (d.msb) { hi = (int)constEval(*d.msb, s); lo = (int)constEval(*d.lsb, s); }
        if (std::abs(hi - lo) > 4096) fail(s, d.line, "vector too wide");
        if (d.msb) s.vars["$vector$" + d.name]; // marks a vector so bit names keep [i]
        declare(s, d.name, hi, lo, d.isReg, d.dir);
    }
    for (const ContAssign& a : m.assigns) {
        L.scope = s.id;
        const std::vector<int> tgt = lvalue(*a.lhs, s);
        const Bits v = extend(eval(*a.rhs, s, (int)tgt.size(), nullptr), (int)tgt.size());
        for (size_t i = 0; i < tgt.size(); ++i) drive(s, a.line, tgt[i], v[i]);
    }
    for (const Always& al : m.always) {
        L.scope = s.id;
        execAlways(al, s);
    }
    for (const Inst& inst : m.insts) {
        L.scope = s.id;
        instantiate(inst, s);
    }
    return s;
}

int Elaborator::resolveSig(int s) {
    if (sigState_[s] == 2) return sigRes_[s];
    Signal& g = sigs_[s];
    if (g.kind == Signal::Undriven) {
        if (warnedUndriven_.insert(s).second && warnedUndriven_.size() <= 20)
            log_ += "warning: " + g.name + " is undriven (tied to 0)\n";
        sigState_[s] = 2;
        sigRes_[s] = 0;
        return 0;
    }
    if (g.kind != Signal::Comb) return L.var(s);
    if (sigState_[s] == 1) { // combinational loop: keep the signal as a cut point
        loopCuts_.push_back(s);
        g.kind = Signal::CellOut; // treated as a materialised net from now on
        g.driver = -2;
        log_ += "warning: combinational loop through " + g.name + "\n";
        return L.var(s);
    }
    sigState_[s] = 1;
    const int drv = g.driver;
    const int r = resolveLit(drv);
    if (sigs_[s].kind == Signal::CellOut && sigs_[s].driver == -2) { // became a loop cut while resolving
        sigs_[s].driver = r;
        sigState_[s] = 2;
        sigRes_[s] = L.var(s);
        return sigRes_[s];
    }
    sigState_[s] = 2;
    sigRes_[s] = r;
    return r;
}

int Elaborator::resolveLit(int n) {
    auto it = memo_.find(n);
    if (it != memo_.end()) return it->second;
    const Node nd = L.nodes[n];
    int r = n;
    const int savedScope = L.scope;
    L.scope = nd.scope;
    switch (nd.op) {
    case Op::C0: case Op::C1: r = n; break;
    case Op::Var: r = resolveSig(nd.a); break;
    case Op::Not: r = L.NOT(resolveLit(nd.a)); break;
    case Op::And: { const int a = resolveLit(nd.a); r = L.AND(a, resolveLit(nd.b)); break; }
    case Op::Or: { const int a = resolveLit(nd.a); r = L.OR(a, resolveLit(nd.b)); break; }
    case Op::Xor: { const int a = resolveLit(nd.a); r = L.XOR(a, resolveLit(nd.b)); break; }
    case Op::Mux: {
        const int sel = resolveLit(nd.a), a = resolveLit(nd.b);
        r = L.MUX(sel, a, resolveLit(nd.c));
        break;
    }
    }
    L.scope = savedScope;
    memo_[n] = r;
    return r;
}

// ---------------------------------------------------------------------------
// Technology mapping
// ---------------------------------------------------------------------------
class Mapper {
public:
    Mapper(Logic& L, const Technology& t, Design& d, const std::vector<Signal>& sigs, const std::vector<std::string>& scopes)
        : L(L), tech(t), d(d), sigs(sigs), scopes(scopes) {
        fan.assign(L.nodes.size(), 0);
        nodeNet.assign(L.nodes.size(), -1);
        sigNet.assign(sigs.size(), -1);
        isRoot.assign(L.nodes.size(), 0);
    }
    Logic& L;
    const Technology& tech;
    Design& d;
    const std::vector<Signal>& sigs;
    const std::vector<std::string>& scopes;
    std::vector<int> fan, nodeNet, sigNet;
    std::vector<uint8_t> isRoot;
    int tieNet[2] = {-1, -1}, tieUses[2] = {0, 0}, tieCount = 0;
    int gateCount = 0;
    size_t cellsMade = 0;

    void addRoot(int lit) {
        if (lit >= (int)isRoot.size()) return;
        isRoot[lit] = 1;
        countFrom(lit);
    }
    void countFrom(int root) {
        std::vector<int> stack{root};
        std::vector<uint8_t>& seen = seen_;
        if (seen.size() < L.nodes.size()) seen.resize(L.nodes.size(), 0);
        while (!stack.empty()) {
            const int n = stack.back();
            stack.pop_back();
            if (seen[n]) continue;
            seen[n] = 1;
            const Node& nd = L.nodes[n];
            if (nd.op == Op::C0 || nd.op == Op::C1 || nd.op == Op::Var) continue;
            for (int ch : {nd.a, nd.b, nd.c})
                if (ch >= 0) { ++fan[ch]; stack.push_back(ch); }
        }
    }
    std::vector<uint8_t> seen_;

    int netForSig(int s) {
        if (sigNet[s] < 0) sigNet[s] = d.addNet(sigs[s].name);
        return sigNet[s];
    }
    int tie(int v) {
        if (tieNet[v] < 0 || tieUses[v] >= 16) {
            const int cell = tech.findCell(v ? "TIEHI" : "TIELO");
            const int inst = d.addInstance(std::string(v ? "tie_hi_" : "tie_lo_") + std::to_string(tieCount++), cell);
            tieNet[v] = d.addNet(std::string(v ? "const1_" : "const0_") + std::to_string(tieCount));
            d.connect(inst, tech.cells[cell].outputPin(), tieNet[v]);
            tieUses[v] = 0;
            ++cellsMade;
        }
        ++tieUses[v];
        return tieNet[v];
    }
    bool inner(int x) const {
        return x > 1 && L.nodes[x].op != Op::Var && fan[x] == 1 && !isRoot[x] && nodeNet[x] < 0;
    }
    int litNet(int lit, const std::string& preferred = std::string()) {
        const Node& nd = L.nodes[lit];
        if (nd.op == Op::C0) return tie(0);
        if (nd.op == Op::C1) return tie(1);
        if (nd.op == Op::Var) return netForSig(nd.a);
        if (nodeNet[lit] >= 0) return nodeNet[lit];
        const int net = d.addNet(preferred.empty() ? scopes[nd.scope] + "n" + std::to_string(lit) : preferred);
        nodeNet[lit] = net;
        mapNode(lit, net);
        return net;
    }
    void gate(const char* name, const std::vector<int>& ins, int outNet, int scope) {
        const int cell = tech.findCell(name);
        const int inst = d.addInstance(scopes[scope] + "g" + std::to_string(gateCount++), cell);
        const LibCell& lc = tech.cells[cell];
        for (size_t i = 0; i < ins.size(); ++i) d.connect(inst, (int)i, litNet(ins[i]));
        d.connect(inst, lc.outputPin(), outNet);
        ++cellsMade;
    }
    void mapNode(int n, int out) {
        const Node nd = L.nodes[n];
        const auto& N = L.nodes;
        switch (nd.op) {
        case Op::Not: {
            const int x = nd.a;
            if (inner(x)) {
                const Node& xn = N[x];
                if (xn.op == Op::And) {
                    for (int k = 0; k < 2; ++k) {
                        const int p = k ? xn.b : xn.a, q = k ? xn.a : xn.b;
                        if (inner(p) && N[p].op == Op::Or) { gate("OAI21_X1", {N[p].a, N[p].b, q}, out, nd.scope); return; }
                    }
                    for (int k = 0; k < 2; ++k) {
                        const int p = k ? xn.b : xn.a, q = k ? xn.a : xn.b;
                        if (inner(p) && N[p].op == Op::And) { gate("NAND3_X1", {N[p].a, N[p].b, q}, out, nd.scope); return; }
                    }
                    gate("NAND2_X1", {xn.a, xn.b}, out, nd.scope);
                    return;
                }
                if (xn.op == Op::Or) {
                    for (int k = 0; k < 2; ++k) {
                        const int p = k ? xn.b : xn.a, q = k ? xn.a : xn.b;
                        if (inner(p) && N[p].op == Op::And) { gate("AOI21_X1", {N[p].a, N[p].b, q}, out, nd.scope); return; }
                    }
                    for (int k = 0; k < 2; ++k) {
                        const int p = k ? xn.b : xn.a, q = k ? xn.a : xn.b;
                        if (inner(p) && N[p].op == Op::Or) { gate("NOR3_X1", {N[p].a, N[p].b, q}, out, nd.scope); return; }
                    }
                    gate("NOR2_X1", {xn.a, xn.b}, out, nd.scope);
                    return;
                }
                if (xn.op == Op::Xor) { gate("XNOR2_X1", {xn.a, xn.b}, out, nd.scope); return; }
            }
            gate("INV_X1", {x}, out, nd.scope);
            return;
        }
        case Op::And:
        case Op::Or: {
            const Op o = nd.op;
            for (int k = 0; k < 2; ++k) {
                const int p = k ? nd.b : nd.a, q = k ? nd.a : nd.b;
                if (inner(p) && N[p].op == o) { gate(o == Op::And ? "AND3_X1" : "OR3_X1", {N[p].a, N[p].b, q}, out, nd.scope); return; }
            }
            gate(o == Op::And ? "AND2_X1" : "OR2_X1", {nd.a, nd.b}, out, nd.scope);
            return;
        }
        case Op::Xor: gate("XOR2_X1", {nd.a, nd.b}, out, nd.scope); return;
        case Op::Mux: gate("MUX2_X1", {nd.b, nd.c, nd.a}, out, nd.scope); return;
        default: return;
        }
    }
};

std::string regInstName(const std::string& sig) {
    const size_t br = sig.rfind('[');
    const size_t sl = sig.rfind('/');
    if (br != std::string::npos && (sl == std::string::npos || br > sl)) return sig.substr(0, br) + "_reg" + sig.substr(br);
    return sig + "_reg";
}

void Elaborator::run(const std::string& topName, Design& d, const SynthOptions& opt, SynthStats& stats) {
    const Module* top = findModule(topName);
    if (!top) throw SynthError("top module '" + topName + "' not found");
    Scope ts = elaborate(*top, "", {});
    std::vector<int> inputs, outputs; // signal ids of top port bits, in port order
    std::vector<std::string> outNames;
    for (const std::string& pn : top->ports) {
        auto it = ts.vars.find(pn);
        if (it == ts.vars.end()) continue;
        VecInfo& v = it->second;
        for (int sig : v.bits) {
            if (v.dir == Decl::In || v.dir == Decl::InOut) {
                if (sigs_[sig].kind != Signal::Undriven) throw SynthError("input port " + sigs_[sig].name + " is driven inside the module");
                sigs_[sig].kind = Signal::Input;
                inputs.push_back(sig);
            } else if (v.dir == Decl::Out) {
                sigs_[sig].isTopOut = true;
                outputs.push_back(sig);
            }
        }
    }
    stats.nodesBefore = L.nodes.size();

    // ---- resolve ----
    sigState_.assign(sigs_.size(), 0);
    sigRes_.assign(sigs_.size(), -1);
    std::vector<int> outLits;
    for (int s : outputs) outLits.push_back(resolveSig(s));
    std::vector<std::pair<int, int>> regD; // (signal, resolved D)
    for (int s = 0; s < (int)sigs_.size(); ++s)
        if (sigs_[s].kind == Signal::Reg) regD.push_back({s, resolveLit(sigs_[s].driver)});
    std::vector<std::vector<int>> cellIns(cells_.size());
    for (size_t c = 0; c < cells_.size(); ++c)
        for (int lit : cells_[c].inLit) cellIns[c].push_back(resolveLit(lit));
    std::vector<int> regClk(sigs_.size(), -1);
    for (auto& rd : regD) regClk[rd.first] = resolveSig(sigs_[rd.first].clock);
    // loop cuts may have been discovered late: resolve their drivers too
    std::vector<std::pair<int, int>> cutD;
    for (size_t k = 0; k < loopCuts_.size(); ++k) {
        const int s = loopCuts_[k];
        cutD.push_back({s, sigs_[s].driver >= 0 ? sigs_[s].driver : 0});
    }

    // ---- map ----
    d.clear();
    d.name = topName;
    Mapper M(L, tech_, d, sigs_, scopeNames_);
    for (int lit : outLits) M.addRoot(lit);
    for (auto& rd : regD) M.addRoot(rd.second);
    for (auto& ci : cellIns)
        for (int lit : ci) M.addRoot(lit);
    for (auto& cd : cutD) M.addRoot(cd.second);
    for (int lit : regClk)
        if (lit >= 0) M.addRoot(lit);

    for (int s : inputs) {
        const int p = d.addPort(sigs_[s].name, PinDirection::Input);
        d.ports[p].net = M.netForSig(s);
    }
    // Registers
    const int dff = tech_.findCell("DFF_X1");
    std::set<int> clockNets;
    for (auto& rd : regD) {
        const int inst = d.addInstance(regInstName(sigs_[rd.first].name), dff);
        const int dNet = M.litNet(rd.second);
        const int ckLit = regClk[rd.first];
        const int ckNet = M.litNet(ckLit);
        d.connect(inst, 0, dNet);
        d.connect(inst, 1, ckNet);
        d.connect(inst, 2, M.netForSig(rd.first));
        clockNets.insert(ckNet);
        ++stats.flops;
    }
    // Structural cell instances
    for (size_t c = 0; c < cells_.size(); ++c) {
        const CellInst& ci = cells_[c];
        const int inst = d.addInstance(ci.name, ci.cell);
        const LibCell& lc = tech_.cells[ci.cell];
        for (size_t p = 0; p < cellIns[c].size(); ++p) d.connect(inst, (int)p, M.litNet(cellIns[c][p]));
        if (ci.outSig >= 0) d.connect(inst, lc.outputPin(), M.netForSig(ci.outSig));
        if (lc.func == CellFunc::Dff) clockNets.insert(d.insts[inst].conn[1]);
    }
    // Loop cuts: the signal's net is driven by its own logic.
    for (auto& cd : cutD) {
        const int out = M.netForSig(cd.first);
        const int lit = cd.second;
        const Node& nd = L.nodes[lit];
        if (nd.op == Op::Var || nd.op == Op::C0 || nd.op == Op::C1) {
            const int buf = d.addInstance("loop_buf_" + std::to_string(cd.first), tech_.findCell("BUF_X1"));
            d.connect(buf, 0, M.litNet(lit));
            d.connect(buf, 1, out);
        } else if (M.nodeNet[lit] >= 0) {
            const int buf = d.addInstance("loop_buf_" + std::to_string(cd.first), tech_.findCell("BUF_X1"));
            d.connect(buf, 0, M.nodeNet[lit]);
            d.connect(buf, 1, out);
        } else {
            M.nodeNet[lit] = out;
            M.mapNode(lit, out);
        }
    }
    // Outputs
    for (size_t k = 0; k < outputs.size(); ++k) {
        const int s = outputs[k];
        const int p = d.addPort(sigs_[s].name, PinDirection::Output);
        const int lit = outLits[k];
        int net;
        const Node& nd = L.nodes[lit];
        if (nd.op != Op::Var && nd.op != Op::C0 && nd.op != Op::C1 && M.nodeNet[lit] < 0) net = M.litNet(lit, sigs_[s].name);
        else net = M.litNet(lit);
        d.ports[p].net = net;
    }
    d.rebuildConnectivity();
    for (int n : clockNets) {
        d.nets[n].isClock = true;
        for (const PinRef& pr : d.nets[n].pins)
            if (pr.isPort() && d.clock.port.empty()) d.clock.port = d.ports[pr.pin].name;
    }
    stats.nodesAfter = L.nodes.size();
    if (opt.bufferHighFanout) stats.buffers = bufferHighFanoutNets(d, opt.maxFanout);
    stats.cells = d.insts.size();
    for (const Instance& i : d.insts)
        if (tech_.cells[i.cell].func == CellFunc::TieHi || tech_.cells[i.cell].func == CellFunc::TieLo) ++stats.ties;
    std::map<std::string, int> hist;
    for (const Instance& i : d.insts) hist[tech_.cells[i.cell].name]++;
    std::ostringstream os;
    os << "synthesised " << topName << ": " << stats.cells << " cells (" << stats.flops << " flops, " << stats.buffers
       << " fanout buffers), " << d.nets.size() << " nets, " << d.ports.size() << " ports, area "
       << (int)d.cellArea() << " um^2\n  ";
    int col = 0;
    for (auto& h : hist) {
        os << h.first << ":" << h.second << "  ";
        if (++col % 8 == 0) os << "\n  ";
    }
    os << "\n";
    stats.summary = os.str();
}

} // namespace

// ---------------------------------------------------------------------------
size_t bufferHighFanoutNets(Design& d, int maxFanout) {
    const Technology& t = *d.tech;
    const int buf = t.cellFor("BUF", 4);
    size_t added = 0;
    const size_t nNets = d.nets.size();
    for (size_t n = 0; n < nNets; ++n) {
        if (d.nets[n].isClock || d.nets[n].driver < 0) continue;
        std::vector<PinRef> sinks;
        for (size_t k = 0; k < d.nets[n].pins.size(); ++k)
            if ((int)k != d.nets[n].driver) sinks.push_back(d.nets[n].pins[k]);
        if ((int)sinks.size() <= maxFanout) continue;
        int level = 0;
        while ((int)sinks.size() > maxFanout) {
            std::vector<PinRef> next;
            for (size_t c = 0; c < sinks.size(); c += maxFanout) {
                const std::string base = d.nets[n].name + "_fo" + std::to_string(level) + "_" + std::to_string(c / maxFanout);
                const int inst = d.addInstance("fanout_buf/" + base, buf);
                const int net = d.addNet(base);
                for (size_t k = c; k < std::min(sinks.size(), c + maxFanout); ++k) {
                    const PinRef& pr = sinks[k];
                    if (pr.isPort()) d.ports[pr.pin].net = net;
                    else d.insts[pr.inst].conn[pr.pin] = net;
                }
                d.connect(inst, 1, net);
                d.connect(inst, 0, (int)n);
                next.push_back({inst, 0});
                ++added;
            }
            sinks.swap(next);
            ++level;
        }
    }
    if (added) d.rebuildConnectivity();
    return added;
}

VerilogLibrary::VerilogLibrary() = default;
VerilogLibrary::~VerilogLibrary() = default;

void VerilogLibrary::clear() { modules_.clear(); }
bool VerilogLibrary::empty() const { return modules_.empty(); }

bool VerilogLibrary::readString(const std::string& text, const std::string& source, std::string& log) {
    std::vector<std::unique_ptr<Module>> mods;
    std::string err;
    if (!parseVerilog(text, source, mods, err)) { log += "error: " + err + "\n"; return false; }
    for (auto& m : mods) {
        for (auto it = modules_.begin(); it != modules_.end(); ++it)
            if ((*it)->name == m->name) { modules_.erase(it); break; }
        log += "read module " + m->name + " (" + std::to_string(m->insts.size()) + " instances, " +
               std::to_string(m->assigns.size()) + " assigns, " + std::to_string(m->always.size()) + " always)\n";
        modules_.push_back(std::move(m));
    }
    return true;
}

bool VerilogLibrary::readFile(const std::string& path, std::string& log) {
    std::ifstream in(path, std::ios::binary);
    if (!in) { log += "error: cannot open " + path + "\n"; return false; }
    std::stringstream ss;
    ss << in.rdbuf();
    return readString(ss.str(), path, log);
}

std::vector<std::string> VerilogLibrary::moduleNames() const {
    std::vector<std::string> v;
    for (const auto& m : modules_) v.push_back(m->name);
    return v;
}

std::string VerilogLibrary::guessTop() const {
    std::set<std::string> used;
    for (const auto& m : modules_)
        for (const Inst& i : m->insts) used.insert(i.type);
    std::string top;
    for (const auto& m : modules_)
        if (!used.count(m->name)) top = m->name; // last unreferenced module
    return top.empty() && !modules_.empty() ? modules_.back()->name : top;
}

bool VerilogLibrary::link(const std::string& top, Design& d, std::string& log, const SynthOptions& opt,
                          SynthStats* statsOut) const {
    SynthStats stats;
    try {
        Elaborator e(modules_, *d.tech, log);
        e.run(top, d, opt, stats);
    } catch (const std::exception& ex) {
        log += std::string("error: ") + ex.what() + "\n";
        return false;
    }
    log += stats.summary;
    if (statsOut) *statsOut = stats;
    return true;
}

} // namespace circuit
