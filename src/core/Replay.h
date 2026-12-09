// Precompute-and-replay: run the simulation once for a chosen span of simulated
// time, record frames to a compressed replay file, then scrub/step/replay it from
// any camera angle without recomputing.
#pragma once
#include "Simulation.h"
#include <atomic>
#include <memory>
#include <string>
#include <thread>
#include <vector>

namespace ap {

// Everything that never changes during a run (stored once in the file header).
struct ReplayHeader {
    uint32_t version = 1;
    std::string sceneName;
    uint32_t particles = 0;
    int level = 0;
    float spacing = 0;
    float groundY = 0;
    bool groundOn = false;
    Vec3 boundsMin{0, 0, 0}, boundsMax{0, 0, 0};
    std::vector<Material> materials;     // as used by the run (names, colours, properties)
    std::vector<uint16_t> mat;           // per particle
    std::vector<uint16_t> part;          // per particle
    std::vector<float> radius;           // per particle (m)
    std::vector<uint8_t> initialFlags;   // per particle (PF_* at t = 0)
    std::vector<std::string> partNames;
    ShotInfo shot;
    double duration = 0;                 // requested simulated time (s)
    double frameInterval = 0;            // simulated time between frames (s)
    bool hasElectric = false;
};

// One recorded instant. Channels are dequantised on load.
struct ReplayFrame {
    double time = 0;
    std::vector<Vec3> pos;               // m
    std::vector<float> temp;             // K
    std::vector<float> phase;            // 0..1 melted, 1..2 vaporised
    std::vector<float> damage;           // 0..1 fraction of bonds lost (atomic: coordination loss)
    std::vector<float> speed;            // m/s
    std::vector<float> plasticStrain;    // equivalent plastic strain
    std::vector<float> pressure;         // Pa (compression positive), 0 where not available
    std::vector<float> potential;        // V (empty when the run had no electricity)
    std::vector<float> currentDensity;   // A/m^2 (empty when no electricity)
    std::vector<uint8_t> flags;          // PF_* (dead, awake, ...)
    SimStats stats;
};

class ReplayWriter {
public:
    ReplayWriter();
    ~ReplayWriter();
    bool begin(const std::string& path, const Simulation& sim, double duration, double frameInterval,
               std::string& error);
    bool addFrame(const Simulation& sim, std::string& error);   // records the current state
    bool finish(std::string& error);                            // writes the index and closes
    int framesWritten() const;
    uint64_t bytesWritten() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

class ReplayReader {
public:
    ReplayReader();
    ~ReplayReader();
    bool open(const std::string& path, std::string& error);
    void close();
    bool isOpen() const;
    const ReplayHeader& header() const;
    int frameCount() const;
    double frameTime(int index) const;
    const SimStats& frameStats(int index) const;  // cheap: stored in the index
    bool readFrame(int index, ReplayFrame& out, std::string& error); // random access
    const std::string& path() const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Runs a simulation on a worker thread for `duration` of simulated time,
// recording `frames` evenly spaced frames (plus t = 0) into `path`.
class PrecomputeJob {
public:
    struct Params {
        double duration = 1e-4;          // s of simulated time
        int frames = 200;                // frames after t = 0
        std::string path;                // replay file to write
    };
    PrecomputeJob();
    ~PrecomputeJob();                    // cancels and joins
    bool start(std::unique_ptr<Simulation> sim, const Params& params, std::string& error);
    void cancel();
    bool running() const;
    bool finished() const;               // completed or cancelled or failed
    bool succeeded() const;
    float progress() const;              // 0..1 (simulated time / duration)
    double simTime() const;
    double elapsedSeconds() const;       // wall time
    double etaSeconds() const;           // estimated wall time remaining
    int framesWritten() const;
    std::string error() const;
    std::string path() const;
    // After finished(): hands back the simulation in its final state (e.g. to continue live).
    std::unique_ptr<Simulation> takeSimulation();

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

} // namespace ap
