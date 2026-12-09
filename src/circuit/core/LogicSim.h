// Event-driven gate-level logic simulation with transport-free (inertial) gate
// delays, clock / random / counter stimulus, waveform capture and per-net toggle
// activity (feeds report_power).
#pragma once
#include "Design.h"
#include <cstdint>
#include <string>
#include <vector>

namespace circuit {

class Timer;

struct SimOptions {
    int cycles = 32;
    enum Stimulus { Random, Counter, Zero } stimulus = Random;
    uint32_t seed = 1;
    bool timingDelays = true;      // gate delays from STA (else 10 ps unit delay)
    int maxWaveSignals = 512;      // signals captured (ports first, then flop outputs)
    std::vector<std::string> extraSignals; // additional nets to capture
    // Per-cycle input values for named ports/buses (LSB = bit 0); overrides the stimulus.
    std::vector<std::pair<std::string, std::vector<uint64_t>>> vectors;
};

struct Waveform {
    std::string name;   // net / port bit name
    int net = -1;
    std::vector<std::pair<int64_t, uint8_t>> changes; // (time ps, value)
};

struct SimResult {
    bool valid = false;
    int cycles = 0;
    double period = 0;      // ps
    int64_t endTime = 0;    // ps
    uint64_t events = 0;
    std::vector<Waveform> waves;
    std::vector<uint32_t> toggles; // per net
};

bool simulate(Design& d, const SimOptions& o, SimResult& r, std::string& log, const Timer* timer = nullptr);

// Value of a waveform at time t.
uint8_t waveValueAt(const Waveform& w, int64_t t);

} // namespace circuit
