// Verilog front end: reads structural gate-level netlists and a small RTL subset
// (continuous assigns, always @(posedge clk) registers, always @* logic,
// if/else/case, + - * comparisons shifts, hierarchy with parameters), synthesises
// RTL into a logic network and maps it onto the cell library.
#pragma once
#include "Design.h"
#include <memory>
#include <string>
#include <vector>

namespace circuit {

namespace vlog { struct Module; }

struct SynthOptions {
    int maxFanout = 16;        // buffer nets with more sinks than this (clock nets excluded)
    bool bufferHighFanout = true;
};

struct SynthStats {
    size_t cells = 0, flops = 0, buffers = 0, ties = 0, nodesBefore = 0, nodesAfter = 0;
    std::string summary;
};

class VerilogLibrary {
public:
    VerilogLibrary();
    ~VerilogLibrary();
    bool readFile(const std::string& path, std::string& log);
    bool readString(const std::string& text, const std::string& source, std::string& log);
    void clear();
    std::vector<std::string> moduleNames() const;
    std::string guessTop() const;    // a module no other module instantiates
    bool empty() const;
    // Elaborates `top` into `design` (cleared first).
    bool link(const std::string& top, Design& design, std::string& log, const SynthOptions& opt = {},
              SynthStats* stats = nullptr) const;

private:
    std::vector<std::unique_ptr<vlog::Module>> modules_;
};

// Splits nets with more than maxFanout sinks into buffer trees (clock nets skipped).
size_t bufferHighFanoutNets(Design& d, int maxFanout);

} // namespace circuit
