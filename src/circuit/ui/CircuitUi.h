// Internal state shared by the Circuitry ImGui panels.
#pragma once
#include "Flow.h"
#include "imgui.h"
#include <atomic>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace circuit {

struct LayoutView {
    double cx = 0, cy = 0, zoom = 0;    // view centre (um) and scale (px per um); zoom 0 = fit
    double fitW = -1, fitH = -1;        // die size the view was last fitted to
    bool layer[6] = {true, true, true, true, true, true};
    bool cells = true, routes = true, power = true, rows = false, pins = true, viaMarks = true, flightLines = true;
    int heatmap = 0;                    // 0 none, 1 cell density, 2 routing congestion
    bool showCritical = true;
    int highlightNet = -1;
    int selectedInst = -1;
    int hoverInst = -1;
};

struct WaveView {
    double t0 = 0, t1 = 0;              // visible time window (ps)
    int cycles = 32;
    int stimulus = 0;                   // 0 random, 1 counter, 2 zero
    double cursor = -1;
    std::map<std::string, bool> expanded;
};

struct HierNode {
    std::string name;
    std::map<std::string, int> children;
    std::vector<int> insts;
    int total = 0;
};

struct WorkspaceState {
    Flow flow;

    // background execution of flow commands
    std::thread worker;
    std::atomic<bool> busy{false};
    std::atomic<int> generation{0};     // bumped after every command (invalidates caches)
    std::mutex outMutex;
    std::string pendingOut, pendingReport;
    bool pendingToReport = false;
    std::string job;

    // console
    std::vector<std::string> log;
    char cmd[512] = {};
    std::vector<std::string> history;
    int historyPos = -1;
    bool scrollLog = false;

    // flow parameters
    float utilization = 0.5f, density = 0.7f, period = 2.0f;
    int example = 0;
    std::vector<std::string> examples;

    LayoutView view;
    WaveView wave;

    // caches
    int cacheGen = -1;
    std::vector<HierNode> hier;
    std::vector<TimingPath> paths;
    std::vector<int> criticalNets;
    std::vector<char> criticalInst;
    int selectedPath = 0;
    bool highlightPath = true;
    char netFilter[128] = {};
    std::string reportTitle, reportText;
    int selectTab = -1;                 // 0 console, 1 reports, 2 timing, 3 waveforms (one-shot)
    bool lastJobWasSim = false;

    void run(const std::string& script, bool toReport = false);
    void poll();
    void refreshCaches();
    void append(const std::string& text);
    ~WorkspaceState();
};

void drawLayoutCanvas(WorkspaceState& ws, const ImVec2& size);
void drawWaveforms(WorkspaceState& ws, const ImVec2& size);

} // namespace circuit
