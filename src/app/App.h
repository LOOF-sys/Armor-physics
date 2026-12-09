#pragma once
#include "Analysis.h"
#include "Camera.h"
#include "Materials.h"
#include "Renderer.h"
#include "Replay.h"
#include "Scene.h"
#include "Simulation.h"
#include <atomic>
#include <map>
#include <memory>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

namespace circuit { class Workspace; }

using namespace ap; // app-internal header: the whole app works in the physics core's types

enum class AppMode { World, Circuitry };
enum class WorldState { Edit, Building, Live, Precomputing, Replay };
enum class ColorMode {
    MaterialHeat = 0, Temperature, Damage, Velocity, PlasticStrain, Pressure, Phase, Potential, Current, PartId, Awake, Count
};
enum class GizmoOp { Translate, Rotate, Scale };
enum class AfterBuild { Live, Precompute, Preview };

struct DisplaySettings {
    ColorMode colorMode = ColorMode::MaterialHeat;
    float glow = 1.0f;
    float particleScale = 1.0f;
    bool cubes = true;              // draw particles as cubes (solid look) instead of spheres
    bool crossSection = false;
    int crossAxis = 0;              // 0 = X, 1 = Y, 2 = Z
    float crossOffset = 0.f;        // m from the scene centre
    bool crossFlip = false;
    float tempMin = 293.f, tempMax = 3000.f;
    bool showGround = true;
    bool showShotLine = true;
    bool showOutlinesInSim = true;
    bool hideProjectile = false, hideTargets = false;
    bool vsync = true;
};

// Local-space triangle mesh of a part (primitive or imported, clipped to its section).
struct LocalMesh {
    std::vector<Vec3> verts;
    std::vector<uint32_t> idx;
    Vec3 bmin{0, 0, 0}, bmax{0, 0, 0};
    int gpuMesh = -1;
};

// Uniform read access to particles from either the live simulation or a replay frame.
struct ViewData {
    size_t n = 0;
    const Vec3* pos = nullptr;
    const float *temp = nullptr, *phase = nullptr, *damage = nullptr, *speed = nullptr, *plastic = nullptr,
                *pressure = nullptr, *potential = nullptr, *current = nullptr, *radius = nullptr;
    const uint8_t *flags = nullptr, *awake = nullptr;
    const uint16_t *mat = nullptr, *part = nullptr;
    const std::vector<Material>* materials = nullptr;
    float spacing = 0, groundY = 0;
    bool groundOn = false;
    const ShotInfo* shot = nullptr;
};

// Command-line automation (used for verification / demos):
//   ArmorSim.exe --preset 1 --run live --frames 240 --color 1 --screenshot out.png
struct Automation {
    int preset = -1;
    std::string run;           // "", "live", "precompute", "preview"
    int frames = 90;           // frames to run before the screenshot (after any build finishes)
    int colorMode = -1;
    bool circuitry = false;
    bool crossSection = false;
    std::string importObj;     // OBJ to import (e.g. the T34)
    std::string screenshot;    // PNG to write, then quit
    int level = -1000;         // precision override
    double durationUs = 0;     // precompute span override
    int replayFrames = 0;      // precompute frame count override
    int showReplayFrame = -1;  // after a precompute, jump to this replay frame (-1 = last)
    std::string spawn;         // vehicle parts: "maus", "maus/armour", "t34:Turret armour", "t34:UFP_102mm_54deg,Gun_Breech"
    bool spawnStandalone = false; // spawn parts at the view centre instead of in the vehicle frame
    bool showLibrary = false;  // open the vehicle parts library window
    int advanced = -1;         // advanced material models: 1 on, 0 off (legacy), -1 keep the scene's setting
    bool air = false;          // enable the air solver
};

// Finds an asset relative to the working directory or the executable (walking up to the repo root).
std::string resolveAsset(const std::string& rel);

// One spawnable object of a vehicle model (an OBJ object).
struct VehiclePartInfo {
    std::string object;        // OBJ object name
    std::string category;      // Hull armour / Turret armour / Gun / Running gear / Internals / Other
    std::string label;         // friendly name
    std::string material;
    double massKg = 0;
    Vec3 center{0, 0, 0};      // position in the vehicle frame
    Vec3 size{0, 0, 0};        // bounding box
    bool checked = false;      // ticked in the library for "spawn checked"
};

// A vehicle folder under assets/tanks/ (e.g. t34, maus).
struct VehicleInfo {
    std::string id;            // folder name
    std::string name;          // display name (from ARMOR.md)
    std::string summary;
    std::string fullObj, armourObj; // absolute paths ("" if missing)
    std::vector<VehiclePartInfo> parts;
    bool loaded = false;
    std::string error;
    Vec3 origin{0, 0, 0};      // where the vehicle frame's origin sits in the scene
    int groupId = -1;          // group that assembled parts join
};

class App {
public:
    App();
    ~App();
    bool init(HWND hwnd, Renderer* renderer, float dpiScale, std::string& error);
    void setAutomation(const Automation& a);
    bool captureRequested() const { return captureRequested_; }
    // Saves a captured back buffer; returns true when the app should quit (automation finished).
    bool saveCapture(const std::vector<uint8_t>& rgba, uint32_t w, uint32_t h);
    void shutdown();
    void frame(float dt);
    void onDpiChanged(float scale);
    void onFileDropped(const wchar_t* path);
    bool requestQuit();
    bool vsync() const { return disp_.vsync; }

private:
    // ---------------- scene editing (App.cpp) ----------------
    void loadPreset(int index);
    void newScene();
    void markDirty();
    int addPart(const Part& p, bool select = true);
    void addPrimitive(ShapeKind shape);
    void addTemplate(int index);
    void addReactiveTemplate(int index); // Add > Reactive armour: ERA / NERA tiles and arrays as one welded group
    void deleteSelection();
    void duplicateSelection();
    void copySelection();
    void pasteClipboard();
    void groupSelection();
    void ungroupSelection();
    void splitSelection(int count);
    void addSectionToSelection(PartRole role);
    void selectPart(int index, bool additive);
    void selectGroup(int groupId, bool additive);
    void clearSelection();
    bool isSelected(int index) const;
    std::vector<int> selectedIndices() const;
    Vec3 selectionCenter() const;
    void applyMaterialToSelection(const std::string& material);
    void importObj(const std::string& path, const std::string& groupName);
    // vehicle library (AppVehicles.cpp)
    void scanVehicles();
    bool loadVehicle(int v);
    int findVehicle(const std::string& id) const;
    void spawnVehicle(int v, bool armourOnly);
    void spawnVehicleParts(int v, const std::vector<int>& parts, const std::string& what);
    bool spawnFromSpec(const std::string& spec); // automation helper (see Automation::spawn)
    void drawVehicleLibrary();
    void drawVehicleMenu();
    int pickPart(float mx, float my);
    void focusSelection();
    void fitView();
    void updateRenderScale(bool force);

    // ---------------- simulation lifecycle (App.cpp) ----------------
    void startBuild(AfterBuild after, int levelOverride = -1000);
    void pollBuild();
    void startLive();
    void stopSimulation();
    void advanceLive(float frameDt);
    void startPrecompute(std::unique_ptr<Simulation> sim);
    void pollPrecompute();
    bool openReplay(const std::string& path);
    void loadReplayFrame(int index);
    void advanceReplay(float frameDt);
    void demolishAtCursor(float mx, float my, bool heat);
    std::string replayDirectory() const;

    // ---------------- rendering (App.cpp) ----------------
    void render();
    void buildViewData(ViewData& v);
    void fillParticles(const ViewData& v);
    void drawEditorSolids();
    void drawOverlays();
    const LocalMesh& localMesh(const Part& p);
    DirectX::XMFLOAT4X4 partWorldMatrix(const Part& p) const; // unit primitive -> render space
    Vec3 toRender(const Vec3& m) const { return (m - renderOrigin_) * renderScale_; }
    Vec3 fromRender(const Vec3& r) const { return r / renderScale_ + renderOrigin_; }

    // ---------------- UI (AppUI.cpp) ----------------
    void drawUI();
    void drawMenuBar();
    void drawToolbar();
    void drawInspector();
    void drawPartInspector(int index);
    void drawGroupInspector(Group& g);
    void drawProjectileInspector();
    void drawElectricInspector();
    void drawSceneInspector();
    void drawOutliner();
    void drawTimeline();
    void drawStatsWindow();
    void drawMaterialEditor();
    void drawAtomicViewer();
    void drawSettingsWindow();
    void drawHelpWindow();
    void drawGizmo();
    void drawVehicleLibraryWindow() { if (showVehicles_) drawVehicleLibrary(); }
    void drawAirWindow();
    void drawStatusToasts();
    bool inputLength(const char* label, float* meters, float speed = 0.f);
    bool inputLength3(const char* label, Vec3* meters);
    bool materialCombo(const char* label, std::string& name, bool allowVoid = false);
    void toast(const std::string& text, float seconds = 4.f);
    void handleShortcuts();
    void handleViewportInput();

    // ---------------- state ----------------
    HWND hwnd_ = nullptr;
    Renderer* renderer_ = nullptr;
    float dpi_ = 1.f;
    AppMode mode_ = AppMode::World;
    WorldState state_ = WorldState::Edit;
    MaterialDB db_;
    Scene scene_;
    int presetIndex_ = 0;
    std::string scenePath_;
    bool sceneDirty_ = false;
    int sceneRev_ = 0;                    // bumped on every edit (caches key off it)
    int estRev_ = -1, estLevel_ = -999;
    LevelEstimate est_;
    std::vector<int> selection_;          // part indices
    int activeGroup_ = -1;                // group shown in the inspector
    std::vector<Part> clipboard_;
    std::vector<Group> clipboardGroups_;
    GizmoOp gizmoOp_ = GizmoOp::Translate;
    bool gizmoLocal_ = false;
    bool snap_ = true;
    float snapSize_ = 0.01f;              // m
    float snapAngle_ = 15.f;              // deg
    DisplaySettings disp_;
    OrbitCamera cam_;
    float renderScale_ = 1.f;
    Vec3 renderOrigin_{0, 0, 0};
    std::unordered_map<std::string, LocalMesh> meshCache_;

    // simulation
    std::unique_ptr<Simulation> sim_;
    std::thread buildThread_;
    std::atomic<bool> buildDone_{false};
    std::atomic<float> buildProgress_{0.f};
    std::unique_ptr<Simulation> buildResult_;
    std::string buildError_;
    AfterBuild afterBuild_ = AfterBuild::Live;
    bool livePlaying_ = false;
    float liveBudgetMs_ = 30.f;
    double liveStopTime_ = 0.0;           // s, 0 = run until paused
    bool previewParticles_ = false;
    // precompute / replay
    std::unique_ptr<PrecomputeJob> job_;
    double precomputeDuration_ = 300e-6;  // s
    int precomputeFrames_ = 240;
    std::unique_ptr<ReplayReader> replay_;
    ReplayFrame replayFrame_;
    int replayIndex_ = -1;
    float replayCursor_ = 0.f;            // fractional frame
    bool replayPlaying_ = false;
    float replayFps_ = 30.f;
    bool replayLoop_ = true;
    std::vector<std::string> recentReplays_;

    // per-frame scratch
    std::vector<GPUParticle> gpu_;
    std::vector<float> scratchDamage_, scratchSpeed_, scratchPressure_;
    std::vector<LineVertex> lines_;
    std::vector<SolidInstance> solids_;
    float speedScale_ = 1.f;

    // UI windows
    bool showMaterials_ = false, showAtomic_ = false, showSettings_ = false, showStats_ = true, showHelp_ = false;
    int materialSel_ = 0;
    char materialFilter_[64] = "";
    int atomicTarget_ = 0;                // 1 = selected part, 0 = material editor selection
    int atomOffscreen_ = -1;
    OrbitCamera atomCam_;
    int atomCells_ = 2;
    PenetrationEstimate estimate_;
    struct Toast { std::string text; float time; };
    std::vector<Toast> toasts_;
    float demolishRadius_ = 0.05f;        // m
    float heatTemperature_ = 1500.f;
    int toolMode_ = 0;                    // 0 select, 1 demolish, 2 heat (during live runs)
    // vehicle library
    std::vector<VehicleInfo> vehicles_;
    bool vehiclesScanned_ = false;
    bool showVehicles_ = false;
    int vehicleSel_ = 0;
    int vehiclePlace_ = 0;                // 0 = assemble in the vehicle frame, 1 = standalone at the view centre
    bool vehicleSleep_ = true;            // spawned parts are rigid until hit
    bool vehicleJoin_ = true;             // assembled parts join the vehicle's group (bond together)
    char vehicleFilter_[64] = "";
    // air pressure slice window
    bool showAir_ = false;
    bool airSliceAuto_ = true;            // follow the shot height
    float airSliceY_ = 0.5f;              // m
    float airRangeKPa_ = 0.f;             // colour range (0 = auto from the current peak)
    std::unique_ptr<circuit::Workspace> circuit_;
    bool quitConfirmed_ = false;
    Automation auto_;
    bool automating_ = false;
    int autoFrames_ = 0;
    bool captureRequested_ = false;
    std::string capturePath_;
    float viewportX_ = 0, viewportY_ = 0, viewportW_ = 1, viewportH_ = 1;
};
