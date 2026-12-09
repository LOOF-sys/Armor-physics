// Lexer + recursive-descent parser for the supported Verilog subset.
#include "VerilogAst.h"
#include <cctype>
#include <stdexcept>

namespace circuit::vlog {

namespace {

struct Tok {
    enum T { Id, Num, Sym, End } t = End;
    std::string s;
    int line = 1;
};

struct ParseError : std::runtime_error {
    int line;
    ParseError(const std::string& m, int l) : std::runtime_error(m), line(l) {}
};

std::vector<Tok> lex(const std::string& src) {
    std::vector<Tok> out;
    int line = 1;
    size_t i = 0;
    const size_t n = src.size();
    static const char* multi[] = {"<<<", ">>>", "===", "!==", "<=", ">=", "==", "!=", "&&", "||", "<<", ">>",
                                  "~&", "~|", "~^", "^~", "**", "+:", "-:"};
    while (i < n) {
        const char c = src[i];
        if (c == '\n') { ++line; ++i; continue; }
        if (std::isspace((unsigned char)c)) { ++i; continue; }
        if (c == '/' && i + 1 < n && src[i + 1] == '/') {
            while (i < n && src[i] != '\n') ++i;
            continue;
        }
        if (c == '/' && i + 1 < n && src[i + 1] == '*') {
            i += 2;
            while (i + 1 < n && !(src[i] == '*' && src[i + 1] == '/')) { if (src[i] == '\n') ++line; ++i; }
            i += 2;
            continue;
        }
        if (c == '`') { // compiler directive: skip the line
            while (i < n && src[i] != '\n') ++i;
            continue;
        }
        if (c == '(' && i + 2 < n && src[i + 1] == '*' && src[i + 2] != ')') { // attribute (* ... *), not @(*)
            i += 2;
            while (i + 1 < n && !(src[i] == '*' && src[i + 1] == ')')) { if (src[i] == '\n') ++line; ++i; }
            i += 2;
            continue;
        }
        Tok t;
        t.line = line;
        if (c == '\\') { // escaped identifier
            size_t j = i + 1;
            while (j < n && !std::isspace((unsigned char)src[j])) ++j;
            t.t = Tok::Id;
            t.s = src.substr(i + 1, j - i - 1);
            i = j;
            out.push_back(t);
            continue;
        }
        if (std::isalpha((unsigned char)c) || c == '_' || c == '$') {
            size_t j = i;
            while (j < n && (std::isalnum((unsigned char)src[j]) || src[j] == '_' || src[j] == '$')) ++j;
            t.t = Tok::Id;
            t.s = src.substr(i, j - i);
            i = j;
            out.push_back(t);
            continue;
        }
        if (std::isdigit((unsigned char)c) || (c == '\'' && i + 1 < n && std::strchr("bBoOdDhHsS", src[i + 1]))) {
            size_t j = i;
            while (j < n && (std::isdigit((unsigned char)src[j]) || src[j] == '_')) ++j;
            // optional whitespace before the base
            size_t k = j;
            while (k < n && (src[k] == ' ' || src[k] == '\t')) ++k;
            if (k < n && src[k] == '\'') {
                j = k + 1;
                if (j < n && (src[j] == 's' || src[j] == 'S')) ++j;
                if (j < n) ++j; // base letter
                while (j < n && (src[j] == ' ' || src[j] == '\t')) ++j;
                while (j < n && (std::isxdigit((unsigned char)src[j]) || std::strchr("xXzZ?_", src[j]))) ++j;
            }
            t.t = Tok::Num;
            t.s = src.substr(i, j - i);
            i = j;
            out.push_back(t);
            continue;
        }
        if (c == '"') { // string: skip (only used in attributes/system tasks)
            size_t j = i + 1;
            while (j < n && src[j] != '"') ++j;
            i = j + 1;
            continue;
        }
        t.t = Tok::Sym;
        bool matched = false;
        for (const char* m : multi) {
            const size_t L = std::strlen(m);
            if (src.compare(i, L, m) == 0) { t.s = m; i += L; matched = true; break; }
        }
        if (!matched) { t.s = std::string(1, c); ++i; }
        out.push_back(t);
    }
    Tok e;
    e.t = Tok::End;
    e.line = line;
    out.push_back(e);
    return out;
}

// Parses a number literal into bits (LSB first) with a care mask.
void parseNumber(const std::string& text, Expr& e) {
    std::string s;
    for (char c : text)
        if (c != '_' && c != ' ' && c != '\t') s += c;
    const size_t q = s.find('\'');
    if (q == std::string::npos) {
        unsigned long long v = std::stoull(s);
        e.width = 0;
        for (int b = 0; b < 64; ++b) { e.bits.push_back((v >> b) & 1); e.care.push_back(1); }
        while (e.bits.size() > 1 && e.bits.back() == 0) { e.bits.pop_back(); e.care.pop_back(); }
        return;
    }
    e.width = q > 0 ? std::stoi(s.substr(0, q)) : 0;
    size_t p = q + 1;
    if (p < s.size() && (s[p] == 's' || s[p] == 'S')) ++p;
    const char base = (char)std::tolower(s[p]);
    const std::string digits = s.substr(p + 1);
    std::vector<uint8_t> bits, care;
    if (base == 'd') {
        unsigned long long v = digits.empty() ? 0 : std::stoull(digits);
        for (int b = 0; b < 64; ++b) { bits.push_back((v >> b) & 1); care.push_back(1); }
    } else {
        const int bpd = base == 'b' ? 1 : base == 'o' ? 3 : 4;
        for (int d = (int)digits.size() - 1; d >= 0; --d) {
            const char ch = (char)std::tolower(digits[d]);
            const bool wild = ch == 'x' || ch == 'z' || ch == '?';
            const int v = wild ? 0 : (std::isdigit((unsigned char)ch) ? ch - '0' : ch - 'a' + 10);
            for (int b = 0; b < bpd; ++b) { bits.push_back((v >> b) & 1); care.push_back(wild ? 0 : 1); }
        }
    }
    if (e.width > 0) {
        bits.resize(e.width, 0);
        care.resize(e.width, 1);
    } else {
        while (bits.size() > 1 && bits.back() == 0 && care.back()) { bits.pop_back(); care.pop_back(); }
    }
    e.bits = bits;
    e.care = care;
}

class Parser {
public:
    Parser(std::vector<Tok> toks, const std::string& file) : t_(std::move(toks)), file_(file) {}

    void parse(std::vector<std::unique_ptr<Module>>& out) {
        while (!at(Tok::End)) {
            if (isKw("module") || isKw("macromodule")) out.push_back(module());
            else ++p_; // ignore stray tokens outside modules
        }
    }

private:
    std::vector<Tok> t_;
    size_t p_ = 0;
    std::string file_;

    const Tok& cur() const { return t_[p_]; }
    bool at(Tok::T t) const { return cur().t == t; }
    bool isKw(const char* k) const { return cur().t == Tok::Id && cur().s == k; }
    bool isSym(const char* s) const { return cur().t == Tok::Sym && cur().s == s; }
    [[noreturn]] void fail(const std::string& m) const { throw ParseError(m + " near '" + cur().s + "'", cur().line); }
    void expectSym(const char* s) {
        if (!isSym(s)) fail(std::string("expected '") + s + "'");
        ++p_;
    }
    bool acceptSym(const char* s) {
        if (isSym(s)) { ++p_; return true; }
        return false;
    }
    bool acceptKw(const char* k) {
        if (isKw(k)) { ++p_; return true; }
        return false;
    }
    std::string ident() {
        if (!at(Tok::Id)) fail("expected identifier");
        return t_[p_++].s;
    }

    std::unique_ptr<Module> module() {
        auto m = std::make_unique<Module>();
        m->line = cur().line;
        m->file = file_;
        ++p_;
        m->name = ident();
        if (acceptSym("#")) {
            expectSym("(");
            while (!isSym(")")) {
                acceptKw("parameter");
                acceptKw("integer");
                if (isSym("[")) { range(); }
                Param prm;
                prm.name = ident();
                expectSym("=");
                prm.value = expr();
                m->params.push_back(std::move(prm));
                if (!acceptSym(",")) break;
            }
            expectSym(")");
        }
        if (acceptSym("(")) {
            Decl::Dir dir = Decl::None;
            bool isReg = false;
            ExprP msb, lsb;
            while (!isSym(")")) {
                if (isKw("input") || isKw("output") || isKw("inout")) {
                    dir = isKw("input") ? Decl::In : isKw("output") ? Decl::Out : Decl::InOut;
                    ++p_;
                    isReg = false;
                    msb.reset(); lsb.reset();
                    if (acceptKw("reg")) isReg = true;
                    else acceptKw("wire");
                    acceptKw("signed");
                    if (isSym("[")) { auto r = range(); msb = std::move(r.first); lsb = std::move(r.second); }
                }
                const std::string n = ident();
                m->ports.push_back(n);
                if (dir != Decl::None) {
                    Decl d;
                    d.dir = dir;
                    d.name = n;
                    d.isReg = isReg;
                    d.msb = msb ? clone(*msb) : nullptr;
                    d.lsb = lsb ? clone(*lsb) : nullptr;
                    d.line = cur().line;
                    m->decls.push_back(std::move(d));
                }
                if (!acceptSym(",")) break;
            }
            expectSym(")");
        }
        expectSym(";");
        while (!isKw("endmodule")) {
            if (at(Tok::End)) fail("missing endmodule");
            item(*m);
        }
        ++p_;
        return m;
    }

    static ExprP clone(const Expr& e) {
        auto c = std::make_unique<Expr>();
        c->kind = e.kind; c->name = e.name; c->bits = e.bits; c->care = e.care; c->width = e.width; c->line = e.line;
        for (const ExprP& a : e.args) c->args.push_back(a ? clone(*a) : nullptr);
        return c;
    }

    std::pair<ExprP, ExprP> range() {
        expectSym("[");
        ExprP a = expr();
        expectSym(":");
        ExprP b = expr();
        expectSym("]");
        return {std::move(a), std::move(b)};
    }

    void declList(Module& m, Decl::Dir dir, bool isReg) {
        ExprP msb, lsb;
        acceptKw("signed");
        if (isSym("[")) { auto r = range(); msb = std::move(r.first); lsb = std::move(r.second); }
        while (true) {
            Decl d;
            d.dir = dir;
            d.isReg = isReg;
            d.line = cur().line;
            d.name = ident();
            d.msb = msb ? clone(*msb) : nullptr;
            d.lsb = lsb ? clone(*lsb) : nullptr;
            if (isSym("[")) fail("memories (arrays) are not supported");
            if (acceptSym("=")) { // wire x = expr;
                ContAssign a;
                a.line = d.line;
                a.lhs = std::make_unique<Expr>();
                a.lhs->kind = Expr::Ident;
                a.lhs->name = d.name;
                a.rhs = expr();
                m.assigns.push_back(std::move(a));
            }
            m.decls.push_back(std::move(d));
            if (!acceptSym(",")) break;
        }
        expectSym(";");
    }

    void item(Module& m) {
        if (isKw("input") || isKw("output") || isKw("inout")) {
            const Decl::Dir dir = isKw("input") ? Decl::In : isKw("output") ? Decl::Out : Decl::InOut;
            ++p_;
            bool isReg = false;
            if (acceptKw("reg")) isReg = true;
            else acceptKw("wire");
            declList(m, dir, isReg);
            return;
        }
        if (isKw("wire") || isKw("tri") || isKw("supply0") || isKw("supply1")) { ++p_; declList(m, Decl::None, false); return; }
        if (isKw("reg") || isKw("logic")) { ++p_; declList(m, Decl::None, true); return; }
        if (isKw("integer") || isKw("genvar")) { // unsupported loop variables: parse and ignore
            ++p_;
            while (!acceptSym(";")) ++p_;
            return;
        }
        if (isKw("parameter") || isKw("localparam")) {
            const bool local = isKw("localparam");
            ++p_;
            acceptKw("integer");
            if (isSym("[")) range();
            while (true) {
                Param prm;
                prm.local = local;
                prm.name = ident();
                expectSym("=");
                prm.value = expr();
                m.params.push_back(std::move(prm));
                if (!acceptSym(",")) break;
            }
            expectSym(";");
            return;
        }
        if (acceptKw("assign")) {
            while (true) {
                ContAssign a;
                a.line = cur().line;
                a.lhs = lvalue();
                expectSym("=");
                a.rhs = expr();
                m.assigns.push_back(std::move(a));
                if (!acceptSym(",")) break;
            }
            expectSym(";");
            return;
        }
        if (isKw("always") || isKw("always_ff") || isKw("always_comb")) {
            Always a;
            a.line = cur().line;
            const bool comb = isKw("always_comb");
            ++p_;
            if (!comb) {
                expectSym("@");
                if (acceptSym("*")) {
                } else {
                    expectSym("(");
                    if (acceptSym("*")) {
                        expectSym(")");
                    } else {
                        bool first = true;
                        while (!isSym(")")) {
                            if (!first && !acceptKw("or")) expectSym(",");
                            first = false;
                            if (acceptKw("posedge")) {
                                const std::string s = ident();
                                if (!a.sequential) { a.sequential = true; a.clock = s; }
                                else a.asyncSignals.push_back(s);
                            } else if (acceptKw("negedge")) {
                                const std::string s = ident();
                                if (!a.sequential) fail("negedge clocks are not supported");
                                a.asyncSignals.push_back(s);
                            } else {
                                ident(); // plain sensitivity list entry: combinational
                            }
                        }
                        expectSym(")");
                    }
                }
            }
            a.body = stmt();
            m.always.push_back(std::move(a));
            return;
        }
        if (isKw("initial")) { ++p_; stmt(); return; }
        if (isKw("function") || isKw("task") || isKw("generate")) fail("'" + cur().s + "' is not supported");
        if (at(Tok::Id)) { instances(m); return; }
        if (acceptSym(";")) return;
        fail("unexpected token");
    }

    void instances(Module& m) {
        const std::string type = ident();
        std::vector<Conn> params;
        if (acceptSym("#")) {
            expectSym("(");
            connList(params);
            expectSym(")");
        }
        while (true) {
            Inst inst;
            inst.line = cur().line;
            inst.type = type;
            inst.name = ident();
            if (isSym("[")) fail("instance arrays are not supported");
            for (const Conn& c : params) inst.params.push_back({c.port, c.expr ? clone(*c.expr) : nullptr});
            expectSym("(");
            connList(inst.conns);
            expectSym(")");
            m.insts.push_back(std::move(inst));
            if (!acceptSym(",")) break;
        }
        expectSym(";");
    }

    void connList(std::vector<Conn>& out) {
        if (isSym(")")) return;
        while (true) {
            Conn c;
            if (acceptSym(".")) {
                c.port = ident();
                expectSym("(");
                if (!isSym(")")) c.expr = expr();
                expectSym(")");
            } else if (!isSym(",") && !isSym(")")) {
                c.expr = expr();
            }
            out.push_back(std::move(c));
            if (!acceptSym(",")) break;
        }
    }

    StmtP stmt() {
        auto s = std::make_unique<Stmt>();
        s->line = cur().line;
        if (acceptKw("begin")) {
            if (acceptSym(":")) ident();
            s->kind = Stmt::Block;
            while (!acceptKw("end")) {
                if (at(Tok::End)) fail("missing end");
                s->body.push_back(stmt());
            }
            return s;
        }
        if (acceptKw("if")) {
            s->kind = Stmt::If;
            expectSym("(");
            s->cond = expr();
            expectSym(")");
            s->thenS = stmt();
            if (acceptKw("else")) s->elseS = stmt();
            return s;
        }
        if (isKw("case") || isKw("casez") || isKw("casex")) {
            s->wildcard = !isKw("case");
            ++p_;
            s->kind = Stmt::Case;
            expectSym("(");
            s->cond = expr();
            expectSym(")");
            while (!acceptKw("endcase")) {
                if (at(Tok::End)) fail("missing endcase");
                CaseItem it;
                if (acceptKw("default")) {
                    acceptSym(":");
                } else {
                    while (true) {
                        it.labels.push_back(expr());
                        if (!acceptSym(",")) break;
                    }
                    expectSym(":");
                }
                it.body = stmt();
                s->items.push_back(std::move(it));
            }
            return s;
        }
        if (acceptSym(";")) { s->kind = Stmt::Nop; return s; }
        if (isKw("for") || isKw("while") || isKw("repeat") || isKw("forever")) fail("loops are not supported");
        if (at(Tok::Id) && cur().s[0] == '$') { // system task: skip to ;
            while (!acceptSym(";")) ++p_;
            s->kind = Stmt::Nop;
            return s;
        }
        s->kind = Stmt::Assign;
        s->lhs = lvalue();
        if (acceptSym("<=")) s->blocking = false;
        else { expectSym("="); s->blocking = true; }
        s->rhs = expr();
        expectSym(";");
        return s;
    }

    ExprP lvalue() {
        if (isSym("{")) return primary();
        auto e = std::make_unique<Expr>();
        e->line = cur().line;
        e->kind = Expr::Ident;
        e->name = ident();
        return selects(std::move(e));
    }

    ExprP selects(ExprP base) {
        while (isSym("[")) {
            ++p_;
            ExprP a = expr();
            if (acceptSym(":")) {
                ExprP b = expr();
                expectSym("]");
                auto s = std::make_unique<Expr>();
                s->kind = Expr::Slice;
                s->line = base->line;
                s->args.push_back(std::move(base));
                s->args.push_back(std::move(a));
                s->args.push_back(std::move(b));
                base = std::move(s);
            } else if (isSym("+:") || isSym("-:")) {
                const bool up = isSym("+:");
                ++p_;
                ExprP w = expr();
                expectSym("]");
                auto s = std::make_unique<Expr>();
                s->kind = Expr::Slice;
                s->name = up ? "+:" : "-:";
                s->line = base->line;
                s->args.push_back(std::move(base));
                s->args.push_back(std::move(a));
                s->args.push_back(std::move(w));
                base = std::move(s);
            } else {
                expectSym("]");
                auto s = std::make_unique<Expr>();
                s->kind = Expr::Index;
                s->line = base->line;
                s->args.push_back(std::move(base));
                s->args.push_back(std::move(a));
                base = std::move(s);
            }
        }
        return base;
    }

    // Precedence climbing.
    static int prec(const std::string& op) {
        if (op == "||") return 1;
        if (op == "&&") return 2;
        if (op == "|") return 3;
        if (op == "^" || op == "~^" || op == "^~") return 4;
        if (op == "&") return 5;
        if (op == "==" || op == "!=" || op == "===" || op == "!==") return 6;
        if (op == "<" || op == "<=" || op == ">" || op == ">=") return 7;
        if (op == "<<" || op == ">>" || op == "<<<" || op == ">>>") return 8;
        if (op == "+" || op == "-") return 9;
        if (op == "*" || op == "/" || op == "%") return 10;
        if (op == "**") return 11;
        return -1;
    }

    ExprP expr() {
        ExprP c = binary(1);
        if (acceptSym("?")) {
            auto t = std::make_unique<Expr>();
            t->kind = Expr::Ternary;
            t->line = c->line;
            ExprP a = expr();
            expectSym(":");
            ExprP b = expr();
            t->args.push_back(std::move(c));
            t->args.push_back(std::move(a));
            t->args.push_back(std::move(b));
            return t;
        }
        return c;
    }

    ExprP binary(int minPrec) {
        ExprP lhs = unary();
        while (cur().t == Tok::Sym) {
            const std::string op = cur().s;
            const int pr = prec(op);
            if (pr < minPrec) break;
            ++p_;
            ExprP rhs = binary(pr + 1);
            auto b = std::make_unique<Expr>();
            b->kind = Expr::Binary;
            b->name = op;
            b->line = lhs->line;
            b->args.push_back(std::move(lhs));
            b->args.push_back(std::move(rhs));
            lhs = std::move(b);
        }
        return lhs;
    }

    ExprP unary() {
        static const char* ops[] = {"~&", "~|", "~^", "^~", "!", "~", "-", "+", "&", "|", "^"};
        if (cur().t == Tok::Sym)
            for (const char* o : ops)
                if (cur().s == o) {
                    ++p_;
                    auto u = std::make_unique<Expr>();
                    u->kind = Expr::Unary;
                    u->name = o;
                    u->line = cur().line;
                    u->args.push_back(unary());
                    return u;
                }
        return primary();
    }

    ExprP primary() {
        auto e = std::make_unique<Expr>();
        e->line = cur().line;
        if (at(Tok::Num)) {
            e->kind = Expr::Number;
            parseNumber(t_[p_++].s, *e);
            return e;
        }
        if (acceptSym("(")) {
            ExprP inner = expr();
            expectSym(")");
            return inner;
        }
        if (acceptSym("{")) {
            ExprP first = expr();
            if (acceptSym("{")) { // replication {n{a,b}}
                e->kind = Expr::Repl;
                e->args.push_back(std::move(first));
                while (true) {
                    e->args.push_back(expr());
                    if (!acceptSym(",")) break;
                }
                expectSym("}");
                expectSym("}");
                return e;
            }
            e->kind = Expr::Concat;
            e->args.push_back(std::move(first));
            while (acceptSym(",")) e->args.push_back(expr());
            expectSym("}");
            return e;
        }
        if (at(Tok::Id)) {
            e->kind = Expr::Ident;
            e->name = ident();
            if (isSym("(")) fail("function calls are not supported");
            return selects(std::move(e));
        }
        fail("expected expression");
    }
};

} // namespace

bool parseVerilog(const std::string& text, const std::string& file, std::vector<std::unique_ptr<Module>>& out,
                  std::string& error) {
    try {
        Parser p(lex(text), file);
        p.parse(out);
        return true;
    } catch (const ParseError& e) {
        error = file + ":" + std::to_string(e.line) + ": " + e.what();
    } catch (const std::exception& e) {
        error = file + ": " + e.what();
    }
    return false;
}

} // namespace circuit::vlog
