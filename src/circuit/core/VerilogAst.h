// AST for the supported Verilog-2001 subset (structural + simple RTL).
#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace circuit::vlog {

struct Expr;
using ExprP = std::unique_ptr<Expr>;

struct Expr {
    enum Kind { Ident, Number, Index, Slice, Concat, Repl, Unary, Binary, Ternary } kind = Ident;
    std::string name;           // Ident name / Unary, Binary operator
    std::vector<uint8_t> bits;  // Number: value bits, LSB first
    std::vector<uint8_t> care;  // Number: 0 where the digit was x/z/? (casez wildcard)
    int width = 0;              // Number: declared width (0 = unsized)
    std::vector<ExprP> args;    // Index [base, idx]; Slice [base, msb, lsb]; Concat items (MSB first);
                                // Repl [count, item...]; Unary [a]; Binary [a, b]; Ternary [c, a, b]
    int line = 0;
};

struct Decl {
    enum Dir { None, In, Out, InOut } dir = None;
    std::string name;
    bool isReg = false;
    ExprP msb, lsb;             // null = scalar
    int line = 0;
};

struct Stmt;
using StmtP = std::unique_ptr<Stmt>;
struct CaseItem {
    std::vector<ExprP> labels;  // empty = default
    StmtP body;
};
struct Stmt {
    enum Kind { Block, If, Assign, Case, Nop } kind = Nop;
    bool blocking = false;
    ExprP lhs, rhs, cond;
    std::vector<StmtP> body;
    StmtP thenS, elseS;
    std::vector<CaseItem> items;
    bool wildcard = false;      // casez / casex
    int line = 0;
};

struct Always {
    bool sequential = false;
    std::string clock;
    std::vector<std::string> asyncSignals;
    StmtP body;
    int line = 0;
};

struct Conn {
    std::string port;           // empty = positional
    ExprP expr;                 // null = unconnected
};

struct Inst {
    std::string type, name;
    std::vector<Conn> conns;
    std::vector<Conn> params;
    int line = 0;
};

struct ContAssign {
    ExprP lhs, rhs;
    int line = 0;
};

struct Param {
    std::string name;
    ExprP value;
    bool local = false;
};

struct Module {
    std::string name;
    std::vector<std::string> ports;
    std::vector<Decl> decls;
    std::vector<Param> params;
    std::vector<ContAssign> assigns;
    std::vector<Always> always;
    std::vector<Inst> insts;
    std::string file;
    int line = 0;
};

// Parses Verilog source into modules. Returns false and fills `error` on failure.
bool parseVerilog(const std::string& text, const std::string& file, std::vector<std::unique_ptr<Module>>& out,
                  std::string& error);

} // namespace circuit::vlog
