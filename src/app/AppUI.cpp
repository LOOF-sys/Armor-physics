// ImGui front end for the World mode (editor, run controls, replay timeline,
// material editor, atomic-structure viewer).
#include "App.h"
#include "Lattice.h"
#include "imgui.h"
#include "ImGuizmo.h" // must follow imgui.h
#include <commdlg.h>
#include <cstdio>
#include <filesystem>

using namespace ap;
using namespace DirectX;

namespace {

const char* kColorModes[] = {"Material + heat glow", "Temperature", "Damage (broken bonds)", "Speed",
                             "Plastic strain",       "Pressure",    "Phase (solid/liquid/vapour)", "Electric potential",
                             "Current density",      "Part",        "Awake / sleeping"};
const int kSplitCounts[] = {4, 16, 64, 256, 1024, 4096, 16384, 0};
const char* kTemplates[] = {"Tungsten sheet 1 in x 3 ft x 3 ft", "RHA plate 1 m x 1 m x 100 mm", "Concrete block 1 m",
                            "Steel I-beam 6 m (group)", "Concrete column 3 m (fixed base)", "Brick wall (loose bricks)",
                            "Car (driven vehicle, ~1.5 t)", "Concrete bridge 20 m (group)"};
const char* kReactiveTemplates[] = {"Kontakt-1 element (4S20, single tile)", "Kontakt-1 container (2 x 4S20)",
                                    "Kontakt-1 array (3 x 2 containers)",    "Kontakt-5 module (15 mm lid + 4S22)",
                                    "Kontakt-5 array (3 modules)",           "NERA sandwich (RHA / rubber / RHA)"};

std::string fileDialog(HWND owner, bool save, const wchar_t* filter, const wchar_t* defExt) {
    wchar_t buf[MAX_PATH] = L"";
    OPENFILENAMEW ofn{sizeof(ofn)};
    ofn.hwndOwner = owner;
    ofn.lpstrFilter = filter;
    ofn.lpstrFile = buf;
    ofn.nMaxFile = MAX_PATH;
    ofn.lpstrDefExt = defExt;
    ofn.Flags = OFN_NOCHANGEDIR | (save ? OFN_OVERWRITEPROMPT : OFN_FILEMUSTEXIST);
    const BOOL ok = save ? GetSaveFileNameW(&ofn) : GetOpenFileNameW(&ofn);
    if (!ok) return {};
    const int n = WideCharToMultiByte(CP_UTF8, 0, buf, -1, nullptr, 0, nullptr, nullptr);
    std::string s(n > 0 ? n - 1 : 0, '\0');
    if (n > 0) WideCharToMultiByte(CP_UTF8, 0, buf, -1, s.data(), n, nullptr, nullptr);
    return s;
}

void helpMarker(const char* text) {
    ImGui::SameLine();
    ImGui::TextDisabled("(?)");
    if (ImGui::BeginItemTooltip()) {
        ImGui::PushTextWrapPos(ImGui::GetFontSize() * 32.f);
        ImGui::TextUnformatted(text);
        ImGui::PopTextWrapPos();
        ImGui::EndTooltip();
    }
}

std::string fmtTime(double s) {
    char b[64];
    if (s < 1e-9) std::snprintf(b, sizeof b, "%.3g ps", s * 1e12);
    else if (s < 1e-6) std::snprintf(b, sizeof b, "%.3g ns", s * 1e9);
    else if (s < 1e-3) std::snprintf(b, sizeof b, "%.4g us", s * 1e6);
    else if (s < 1.0) std::snprintf(b, sizeof b, "%.4g ms", s * 1e3);
    else std::snprintf(b, sizeof b, "%.4g s", s);
    return b;
}

std::string fmtEnergy(double j) {
    char b[64];
    const double a = std::fabs(j);
    if (a >= 1e6) std::snprintf(b, sizeof b, "%.3g MJ", j * 1e-6);
    else if (a >= 1e3) std::snprintf(b, sizeof b, "%.3g kJ", j * 1e-3);
    else std::snprintf(b, sizeof b, "%.3g J", j);
    return b;
}

} // namespace

// ---------------------------------------------------------------------------
// Widgets
// ---------------------------------------------------------------------------
bool App::inputLength(const char* label, float* meters, float speed) {
    const double k = unitToMeters(scene_.unit);
    float v = float(*meters / k);
    char fmt[32];
    std::snprintf(fmt, sizeof fmt, "%%.5g %s", unitSuffix(scene_.unit));
    const bool changed = ImGui::DragFloat(label, &v, speed > 0 ? speed : std::max(0.001f, std::fabs(v) * 0.005f), 0, 0, fmt);
    if (changed) *meters = float(v * k);
    return changed;
}

bool App::inputLength3(const char* label, Vec3* meters) {
    const double k = unitToMeters(scene_.unit);
    float v[3] = {float(meters->x / k), float(meters->y / k), float(meters->z / k)};
    char fmt[32];
    std::snprintf(fmt, sizeof fmt, "%%.5g %s", unitSuffix(scene_.unit));
    const float sp = std::max(0.001f, (std::fabs(v[0]) + std::fabs(v[1]) + std::fabs(v[2])) * 0.002f);
    const bool changed = ImGui::DragFloat3(label, v, sp, 0, 0, fmt);
    if (changed) *meters = Vec3(float(v[0] * k), float(v[1] * k), float(v[2] * k));
    return changed;
}

bool App::materialCombo(const char* label, std::string& name, bool) {
    bool changed = false;
    if (ImGui::BeginCombo(label, name.c_str(), ImGuiComboFlags_HeightLarge)) {
        std::string lastCat;
        for (int i = 0; i < db_.size(); ++i) {
            const Material& m = db_[i];
            if (m.category != lastCat) { ImGui::SeparatorText(m.category.c_str()); lastCat = m.category; }
            ImGui::PushID(i);
            ImGui::ColorButton("##c", ImVec4(m.color[0], m.color[1], m.color[2], 1), ImGuiColorEditFlags_NoTooltip, ImVec2(12, 12));
            ImGui::SameLine();
            if (ImGui::Selectable(m.name.c_str(), m.name == name)) { name = m.name; changed = true; }
            ImGui::PopID();
        }
        ImGui::EndCombo();
    }
    return changed;
}

// ---------------------------------------------------------------------------
// Top-level layout
// ---------------------------------------------------------------------------
void App::drawUI() {
    ImGuizmo::BeginFrame();
    drawMenuBar();
    drawToolbar();
    drawInspector();
    drawOutliner();
    drawTimeline();
    if (showStats_) drawStatsWindow();
    if (showMaterials_) drawMaterialEditor();
    if (showAtomic_) drawAtomicViewer();
    if (showSettings_) drawSettingsWindow();
    if (showHelp_) drawHelpWindow();
    drawVehicleLibraryWindow();
    if (showAir_) drawAirWindow();
    drawGizmo();
    drawStatusToasts();
}

void App::drawMenuBar() {
    if (!ImGui::BeginMainMenuBar()) return;
    if (ImGui::BeginMenu("File")) {
        if (ImGui::MenuItem("New scene")) newScene();
        if (ImGui::BeginMenu("Load preset")) {
            const auto names = scenePresetNames();
            for (int i = 0; i < (int)names.size(); ++i)
                if (ImGui::MenuItem(names[i].c_str(), nullptr, i == presetIndex_)) loadPreset(i);
            ImGui::EndMenu();
        }
        if (ImGui::MenuItem("Open scene...", "Ctrl+O")) {
            const std::string p = fileDialog(hwnd_, false, L"ArmorSim scene (*.armor)\0*.armor\0All files\0*.*\0", L"armor");
            if (!p.empty()) onFileDropped(std::filesystem::path(p).wstring().c_str());
        }
        if (ImGui::MenuItem("Save scene", "Ctrl+S")) {
            std::string p = scenePath_;
            if (p.empty()) p = fileDialog(hwnd_, true, L"ArmorSim scene (*.armor)\0*.armor\0", L"armor");
            if (!p.empty()) {
                std::string err;
                if (saveScene(p, scene_, db_, err)) { scenePath_ = p; sceneDirty_ = false; toast("Saved " + p); }
                else toast(err);
            }
        }
        if (ImGui::MenuItem("Save scene as...")) {
            const std::string p = fileDialog(hwnd_, true, L"ArmorSim scene (*.armor)\0*.armor\0", L"armor");
            if (!p.empty()) {
                std::string err;
                if (saveScene(p, scene_, db_, err)) { scenePath_ = p; sceneDirty_ = false; toast("Saved " + p); }
                else toast(err);
            }
        }
        ImGui::Separator();
        if (ImGui::MenuItem("Import OBJ model...")) {
            const std::string p = fileDialog(hwnd_, false, L"Wavefront OBJ (*.obj)\0*.obj\0", L"obj");
            if (!p.empty()) importObj(p, std::filesystem::path(p).stem().string());
        }
        if (ImGui::MenuItem("Open replay...")) {
            const std::string p = fileDialog(hwnd_, false, L"ArmorSim replay (*.armorreplay)\0*.armorreplay\0", L"armorreplay");
            if (!p.empty()) openReplay(p);
        }
        if (!recentReplays_.empty() && ImGui::BeginMenu("Recent replays")) {
            for (const std::string& r : recentReplays_)
                if (ImGui::MenuItem(r.c_str())) openReplay(r);
            ImGui::EndMenu();
        }
        ImGui::Separator();
        if (ImGui::MenuItem("Exit")) PostMessageW(hwnd_, WM_CLOSE, 0, 0);
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Edit")) {
        const bool editing = state_ == WorldState::Edit;
        if (ImGui::MenuItem("Copy", "Ctrl+C", false, editing && !selection_.empty())) copySelection();
        if (ImGui::MenuItem("Paste", "Ctrl+V", false, editing && !clipboard_.empty())) pasteClipboard();
        if (ImGui::MenuItem("Duplicate", "Ctrl+D", false, editing && !selection_.empty())) duplicateSelection();
        if (ImGui::MenuItem("Delete", "Del", false, editing && !selection_.empty())) deleteSelection();
        ImGui::Separator();
        if (ImGui::MenuItem("Group selection", "Ctrl+G", false, editing && !selection_.empty())) groupSelection();
        if (ImGui::MenuItem("Ungroup", "Ctrl+Shift+G", false, editing && !selection_.empty())) ungroupSelection();
        if (ImGui::BeginMenu("Split into sections", editing && !selection_.empty())) {
            for (int c : kSplitCounts) {
                const std::string l = c ? std::to_string(c) + " sections" : "All units (loose)";
                if (ImGui::MenuItem(l.c_str())) splitSelection(c);
            }
            ImGui::EndMenu();
        }
        ImGui::Separator();
        if (ImGui::MenuItem("Add material section inside", nullptr, false, editing && !selection_.empty())) addSectionToSelection(PartRole::Section);
        if (ImGui::MenuItem("Add void (cut-out) inside", nullptr, false, editing && !selection_.empty())) addSectionToSelection(PartRole::Void);
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Add", state_ == WorldState::Edit)) {
        ImGui::SeparatorText("Shapes");
        for (int s = 0; s < (int)ShapeKind::Mesh; ++s)
            if (ImGui::MenuItem(shapeName((ShapeKind)s))) addPrimitive((ShapeKind)s);
        ImGui::SeparatorText("Objects");
        for (int t = 0; t < IM_ARRAYSIZE(kTemplates); ++t)
            if (ImGui::MenuItem(kTemplates[t])) addTemplate(t);
        ImGui::SeparatorText("Reactive armour");
        for (int t = 0; t < IM_ARRAYSIZE(kReactiveTemplates); ++t) {
            if (ImGui::MenuItem(kReactiveTemplates[t])) addReactiveTemplate(t);
            ImGui::SetItemTooltip("Spawned upright at the view centre as one welded group (outer face toward -Z).\n"
                                  "Each explosive layer is a reactive charge: it initiates on its own when the shock\n"
                                  "it receives passes the Walker-Wasley threshold, then drives its plates apart\n"
                                  "(Gurney sandwich, sweeping at the detonation velocity).");
        }
        ImGui::SeparatorText("Tanks (whole or individual parts)");
        drawVehicleMenu();
        ImGui::SeparatorText("Electrical");
        if (ImGui::MenuItem("Voltage source")) { ElectricComponent c; c.name = "Voltage source"; scene_.electrics.push_back(c); scene_.electric.enabled = true; markDirty(); }
        if (ImGui::MenuItem("Capacitor bank")) { ElectricComponent c; c.name = "Capacitor bank"; c.kind = ElectricKind::CapacitorBank; scene_.electrics.push_back(c); scene_.electric.enabled = true; markDirty(); }
        if (ImGui::MenuItem("Current source")) { ElectricComponent c; c.name = "Current source"; c.kind = ElectricKind::CurrentSource; scene_.electrics.push_back(c); scene_.electric.enabled = true; markDirty(); }
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("View")) {
        ImGui::MenuItem("Statistics", nullptr, &showStats_);
        ImGui::MenuItem("Materials", nullptr, &showMaterials_);
        ImGui::MenuItem("Atomic structure", nullptr, &showAtomic_);
        ImGui::MenuItem("Simulation settings", nullptr, &showSettings_);
        ImGui::MenuItem("Vehicle parts library", nullptr, &showVehicles_);
        ImGui::MenuItem("Air pressure slice", nullptr, &showAir_);
        ImGui::Separator();
        ImGui::MenuItem("Particles as cubes", nullptr, &disp_.cubes);
        ImGui::MenuItem("Ground grid", nullptr, &disp_.showGround);
        ImGui::MenuItem("Shot line", nullptr, &disp_.showShotLine);
        ImGui::MenuItem("Cross-section", "C", &disp_.crossSection);
        ImGui::MenuItem("VSync", nullptr, &disp_.vsync);
        if (ImGui::MenuItem("Frame all", "F")) fitView();
        ImGui::EndMenu();
    }
    if (ImGui::BeginMenu("Help")) {
        ImGui::MenuItem("Controls and physics notes", "F1", &showHelp_);
        ImGui::EndMenu();
    }
    // Mode switch on the right
    const ImGuiStyle& st = ImGui::GetStyle();
    const float w = ImGui::CalcTextSize("World").x + ImGui::CalcTextSize("Circuitry").x +
                    2.f * (ImGui::GetFrameHeight() + st.ItemInnerSpacing.x) + st.ItemSpacing.x * 2.f + st.WindowPadding.x * 2.f;
    ImGui::SameLine(ImGui::GetWindowWidth() - w);
    if (ImGui::RadioButton("World", mode_ == AppMode::World)) mode_ = AppMode::World;
    ImGui::SameLine();
    if (ImGui::RadioButton("Circuitry", mode_ == AppMode::Circuitry)) mode_ = AppMode::Circuitry;
    ImGui::EndMainMenuBar();
}

void App::drawToolbar() {
    const ImGuiViewport* vp = ImGui::GetMainViewport();
    const float h = 2.f * ImGui::GetFrameHeightWithSpacing() + ImGui::GetStyle().WindowPadding.y * 2;
    ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x, vp->WorkPos.y));
    ImGui::SetNextWindowSize(ImVec2(vp->WorkSize.x, h));
    ImGui::Begin("##toolbar", nullptr,
                 ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings |
                     ImGuiWindowFlags_NoBringToFrontOnFocus);
    const bool editing = state_ == WorldState::Edit;

    // Row 1: precision and run controls
    ImGui::SetNextItemWidth(420 * dpi_);
    int& level = scene_.settings.level;
    if (ImGui::BeginCombo("##precision", Simulation::levelName(level).c_str(), ImGuiComboFlags_HeightLarge)) {
        for (int L = kSubAtomicLevel; L <= kMaxLevel; ++L) {
            const LevelEstimate e = Simulation::estimate(scene_, db_, L);
            char label[256];
            std::snprintf(label, sizeof label, "%s  -  %.3g particles", Simulation::levelName(L).c_str(), e.particles);
            const bool tooBig = e.particles > 6e7;
            if (tooBig) ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(0.6f, 0.4f, 0.4f, 1));
            if (ImGui::Selectable(label, L == level)) level = L;
            if (tooBig) ImGui::PopStyleColor();
        }
        ImGui::EndCombo();
    }
    ImGui::SameLine();
    if (ImGui::Button("Auto")) level = Simulation::autoLevel(scene_, db_, scene_.settings.particleBudget);
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("Finest precision that fits the particle budget (%.0f)", scene_.settings.particleBudget);
    ImGui::SameLine();
    if (estRev_ != sceneRev_ || estLevel_ != level || (int)scene_.parts.size() == 0) {
        est_ = Simulation::estimate(scene_, db_, level);
        estRev_ = sceneRev_;
        estLevel_ = level;
    }
    ImGui::TextDisabled("~%.3g particles, %.0f MB", est_.particles, est_.memoryMB);
    ImGui::SameLine();
    ImGui::TextDisabled("|");
    ImGui::SameLine();

    // Run controls
    if (state_ == WorldState::Building) {
        ImGui::ProgressBar(buildProgress_.load(), ImVec2(160 * dpi_, 0), "Building particles...");
    } else if (state_ == WorldState::Precomputing && job_) {
        char ov[128];
        std::snprintf(ov, sizeof ov, "%s / %s  ETA %.0fs", fmtTime(job_->simTime()).c_str(),
                      fmtTime(precomputeDuration_).c_str(), job_->etaSeconds());
        ImGui::ProgressBar(job_->progress(), ImVec2(300 * dpi_, 0), ov);
        ImGui::SameLine();
        if (ImGui::Button("Cancel")) job_->cancel();
    } else {
        ImGui::SetNextItemWidth(90 * dpi_);
        float us = float(precomputeDuration_ * 1e6);
        if (ImGui::DragFloat("##dur", &us, std::max(0.1f, us * 0.01f), 0.001f, 1e9f, "%.4g us"))
            precomputeDuration_ = std::max(1e-12, double(us) * 1e-6);
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Simulated time to precompute");
        ImGui::SameLine();
        ImGui::SetNextItemWidth(70 * dpi_);
        ImGui::DragInt("##frames", &precomputeFrames_, 1, 10, 5000, "%d frames");
        ImGui::SameLine();
        if (ImGui::Button("Precompute & replay")) { stopSimulation(); startBuild(AfterBuild::Precompute); }
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("Computes the chosen span of time once in the background and stores a replay you can scrub.");
        ImGui::SameLine();
        if (ImGui::Button(state_ == WorldState::Live ? "Restart live" : "Run live")) { stopSimulation(); startLive(); }
        ImGui::SameLine();
        if (!editing && ImGui::Button("Back to editor")) stopSimulation();
        else if (editing) {
            if (ImGui::Checkbox("Particle preview", &previewParticles_)) {
                if (previewParticles_) startBuild(AfterBuild::Preview);
                else sim_.reset();
            }
        }
    }
    // Row 2: editing, units and display
    if (ImGui::RadioButton("Move", gizmoOp_ == GizmoOp::Translate)) gizmoOp_ = GizmoOp::Translate;
    ImGui::SameLine();
    if (ImGui::RadioButton("Rotate", gizmoOp_ == GizmoOp::Rotate)) gizmoOp_ = GizmoOp::Rotate;
    ImGui::SameLine();
    if (ImGui::RadioButton("Scale", gizmoOp_ == GizmoOp::Scale)) gizmoOp_ = GizmoOp::Scale;
    ImGui::SameLine();
    ImGui::Checkbox("Snap", &snap_);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(90 * dpi_);
    inputLength("##snap", &snapSize_);
    ImGui::SameLine();
    ImGui::SetNextItemWidth(70 * dpi_);
    int unit = (int)scene_.unit;
    static const char* units[] = {"m", "cm", "mm", "um", "nm", "A", "in", "ft"};
    if (ImGui::Combo("##unit", &unit, units, IM_ARRAYSIZE(units))) scene_.unit = (LengthUnit)unit;
    ImGui::SameLine();
    ImGui::SetNextItemWidth(190 * dpi_);
    int cm = (int)disp_.colorMode;
    if (ImGui::Combo("##color", &cm, kColorModes, IM_ARRAYSIZE(kColorModes))) disp_.colorMode = (ColorMode)cm;
    if (state_ == WorldState::Live) {
        ImGui::SameLine();
        ImGui::TextDisabled("| Tool:");
        ImGui::SameLine();
        ImGui::RadioButton("Look", &toolMode_, 0);
        ImGui::SameLine();
        ImGui::RadioButton("Demolish", &toolMode_, 1);
        ImGui::SameLine();
        ImGui::RadioButton("Heat", &toolMode_, 2);
        if (toolMode_) {
            ImGui::SameLine();
            ImGui::SetNextItemWidth(80 * dpi_);
            inputLength("##toolr", &demolishRadius_);
            if (toolMode_ == 2) {
                ImGui::SameLine();
                ImGui::SetNextItemWidth(80 * dpi_);
                ImGui::DragFloat("##heatT", &heatTemperature_, 10.f, 300.f, 20000.f, "%.0f K");
            }
        }
    }
    viewportY_ = vp->WorkPos.y + h;
    ImGui::End();
}

// ---------------------------------------------------------------------------
// Inspector (left)
// ---------------------------------------------------------------------------
void App::drawInspector() {
    const ImGuiViewport* vp = ImGui::GetMainViewport();
    const float w = 380 * dpi_;
    const float timelineH = (state_ == WorldState::Replay || state_ == WorldState::Live) ? 150 * dpi_ : 0.f;
    ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x, viewportY_));
    ImGui::SetNextWindowSize(ImVec2(w, vp->WorkSize.y - (viewportY_ - vp->WorkPos.y) - timelineH));
    ImGui::Begin("Inspector", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse);
    if (ImGui::BeginTabBar("##insp")) {
        if (ImGui::BeginTabItem("Object")) {
            if (activeGroup_ >= 0)
                if (Group* g = scene_.findGroup(activeGroup_)) {
                    drawGroupInspector(*g);
                    ImGui::Separator();
                }
            if (selection_.size() == 1) drawPartInspector(selection_[0]);
            else if (selection_.size() > 1) {
                ImGui::Text("%zu parts selected", selection_.size());
                std::string mat = scene_.parts[selection_[0]].material;
                if (materialCombo("Material (all)", mat)) applyMaterialToSelection(mat);
                bool sleep = scene_.parts[selection_[0]].sleepUntilHit;
                if (ImGui::Checkbox("Rigid until hit (all)", &sleep)) { for (int i : selection_) scene_.parts[i].sleepUntilHit = sleep; markDirty(); }
                if (ImGui::Button("Group", ImVec2(-1, 0))) groupSelection();
            } else {
                ImGui::TextWrapped("Click an object in the viewport or the outliner. Add objects from the Add menu.");
            }
            ImGui::EndTabItem();
        }
        if (ImGui::BeginTabItem("Projectile")) { drawProjectileInspector(); ImGui::EndTabItem(); }
        if (ImGui::BeginTabItem("Electric")) { drawElectricInspector(); ImGui::EndTabItem(); }
        if (ImGui::BeginTabItem("Scene")) { drawSceneInspector(); ImGui::EndTabItem(); }
        ImGui::EndTabBar();
    }
    viewportX_ = vp->WorkPos.x + w;
    ImGui::End();
}

void App::drawGroupInspector(Group& g) {
    ImGui::SeparatorText("Group");
    char name[128];
    std::snprintf(name, sizeof name, "%s", g.name.c_str());
    if (ImGui::InputText("Name##g", name, sizeof name)) { g.name = name; markDirty(); }
    // "##g" suffixes keep these IDs distinct from the part inspector drawn below in the same window.
    if (ImGui::Checkbox("Welded (one bonded object)##g", &g.welded)) markDirty();
    helpMarker("Welded members bond to each other where they touch and behave as one solid. Unwelded members are separate bodies that only collide.");
    if (ImGui::Checkbox("Group rigid until hit##g", &g.sleepUntilHit)) markDirty();
    helpMarker("The solver skips the whole group (it acts as rigid and immovable) until something touches it or a strong stress wave reaches it.");
    if (ImGui::Checkbox("Vehicle drive##g", &g.driven)) markDirty();
    if (g.driven) {
        float v[3] = {g.driveVelocity.x, g.driveVelocity.y, g.driveVelocity.z};
        if (ImGui::DragFloat3("Target velocity##g", v, 0.1f, -500, 500, "%.1f m/s")) { g.driveVelocity = {v[0], 0, v[2]}; markDirty(); }
        if (ImGui::SliderFloat("Tyre friction##g", &g.tractionCoefficient, 0.05f, 1.5f)) markDirty();
    }
    if (ImGui::Button("Select members##g")) selectGroup(g.id, false);
    ImGui::SameLine();
    if (ImGui::Button("Ungroup##g")) ungroupSelection();
}

void App::drawPartInspector(int index) {
    Part& p = scene_.parts[index];
    ImGui::SeparatorText("Part");
    char name[128];
    std::snprintf(name, sizeof name, "%s", p.name.c_str());
    if (ImGui::InputText("Name", name, sizeof name)) { p.name = name; markDirty(); }
    int role = (int)p.role;
    if (ImGui::Combo("Role", &role, "Solid\0Section (material region)\0Void (cut-out)\0")) { p.role = (PartRole)role; markDirty(); }
    if (p.role != PartRole::Void && materialCombo("Material", p.material)) markDirty();
    if (p.shape != ShapeKind::Mesh) {
        int shape = (int)p.shape;
        if (ImGui::Combo("Shape", &shape, "Box\0Cylinder\0Sphere\0Tube\0Cone\0Wedge\0")) { p.shape = (ShapeKind)shape; markDirty(); }
    } else {
        ImGui::TextDisabled("Mesh: %s", p.meshObject.c_str());
    }
    ImGui::SeparatorText("Transform");
    if (inputLength3("Position", &p.position)) markDirty();
    float rot[3] = {p.rotationDeg.x, p.rotationDeg.y, p.rotationDeg.z};
    if (ImGui::DragFloat3("Rotation (pitch,yaw,roll)", rot, 0.5f, -360, 360, "%.1f deg")) { p.rotationDeg = {rot[0], rot[1], rot[2]}; markDirty(); }
    switch (p.shape) {
    case ShapeKind::Box:
    case ShapeKind::Wedge: if (inputLength3("Size", &p.size)) markDirty(); break;
    case ShapeKind::Sphere: if (inputLength("Diameter", &p.size.x)) markDirty(); break;
    case ShapeKind::Cylinder:
    case ShapeKind::Cone:
        if (inputLength("Diameter", &p.size.x)) markDirty();
        if (inputLength("Length", &p.size.z)) markDirty();
        break;
    case ShapeKind::Tube:
        if (inputLength("Outer diameter", &p.size.x)) markDirty();
        if (inputLength("Inner diameter", &p.size.y)) markDirty();
        if (inputLength("Length", &p.size.z)) markDirty();
        break;
    case ShapeKind::Mesh: {
        float s[3] = {p.size.x, p.size.y, p.size.z};
        if (ImGui::DragFloat3("Scale", s, 0.01f, 0.001f, 1000.f)) { p.size = {s[0], s[1], s[2]}; markDirty(); }
        break;
    }
    default: break;
    }
    if (p.clipped) ImGui::TextDisabled("Section of a split object");
    ImGui::SeparatorText("Physics");
    int anchor = (int)p.anchor;
    if (ImGui::Combo("Support", &anchor, "Free\0Clamp edges\0Fix base\0Rigid (immovable)\0")) { p.anchor = (AnchorKind)anchor; markDirty(); }
    if (ImGui::Checkbox("Rigid until hit", &p.sleepUntilHit)) markDirty();
    helpMarker("Skipped by the solver until something collides with it (or a strong stress wave arrives). Use it for big structures in projectile tests.");
    if (p.groupId < 0 && ImGui::Checkbox("Weld to touching parts", &p.welded)) markDirty();
    if (ImGui::Checkbox("Loose units (granular)", &p.loose)) markDirty();
    if (ImGui::DragFloat("Initial temperature", &p.initialTemp, 1.f, 1.f, 20000.f, "%.1f K")) markDirty();
    float vel[3] = {p.initialVelocity.x, p.initialVelocity.y, p.initialVelocity.z};
    if (ImGui::DragFloat3("Initial velocity", vel, 0.5f, -1e5f, 1e5f, "%.1f m/s")) { p.initialVelocity = {vel[0], vel[1], vel[2]}; markDirty(); }
    ImGui::SeparatorText("Atomic arrangement");
    int lat = (int)p.lattice;
    if (ImGui::Combo("Lattice", &lat, "Auto (material crystal / SC)\0Simple cubic\0Body-centred cubic\0Face-centred cubic\0Hexagonal close-packed\0Diamond cubic\0Custom\0")) {
        p.lattice = (LatticeKind)lat;
        markDirty();
    }
    if (p.lattice == LatticeKind::Custom) {
        char basis[512];
        std::snprintf(basis, sizeof basis, "%s", p.customBasis.c_str());
        if (ImGui::InputTextMultiline("Basis (fractional x y z; ...)", basis, sizeof basis, ImVec2(-1, 60 * dpi_))) { p.customBasis = basis; markDirty(); }
        float cell[3] = {p.customCell.x, p.customCell.y, p.customCell.z};
        if (ImGui::DragFloat3("Cell ratios", cell, 0.01f, 0.1f, 10.f)) { p.customCell = {cell[0], cell[1], cell[2]}; markDirty(); }
    }
    if (ImGui::Button("View atomic structure")) { showAtomic_ = true; atomicTarget_ = 1; }
    ImGui::SameLine();
    if (ImGui::Button("Split...")) ImGui::OpenPopup("split");
    if (ImGui::BeginPopup("split")) {
        for (int c : kSplitCounts) {
            const std::string l = c ? std::to_string(c) + " sections" : "All units (loose)";
            if (ImGui::MenuItem(l.c_str())) splitSelection(c);
        }
        ImGui::EndPopup();
    }
    // Per-particle consequences of the current precision level
    const int mi = db_.find(p.material);
    if (mi >= 0) {
        const Material& m = db_[mi];
        const int L = scene_.settings.level;
        ImGui::SeparatorText("At this precision");
        if (L > 0) {
            const double h = Simulation::levelSpacing(L);
            const double V = h * h * h;
            ImGui::Text("Particle: %s cube, %.3g kg", formatLength(h).c_str(), m.density * V);
            ImGui::Text("Stands in for ~%.3g atoms", V / m.atomVolume());
            ImGui::Text("Wave speed %.0f m/s (same at every level)", m.longitudinalWaveSpeed());
            ImGui::Text("Volume %s, mass %.4g kg", formatLength(std::cbrt(shapeVolume(p))).c_str(), shapeVolume(p) * m.density);
        } else {
            ImGui::Text("Individual atoms, Morse potential fitted to the bulk properties");
        }
    }
}

void App::drawProjectileInspector() {
    ProjectileDef& d = scene_.projectile;
    if (ImGui::Checkbox("Fire a projectile", &scene_.hasProjectile)) markDirty();
    if (!scene_.hasProjectile) return;
    if (ImGui::BeginCombo("Preset", d.name.c_str(), ImGuiComboFlags_HeightLarge)) {
        const auto names = projectilePresetNames();
        for (int i = 0; i < (int)names.size(); ++i) {
            if (ImGui::Selectable(names[i].c_str(), names[i] == d.name)) {
                const Vec3 aim = d.aimOffset;
                const float az = d.azimuthDeg, el = d.elevationDeg;
                d = makeProjectilePreset(i);
                d.aimOffset = aim; d.azimuthDeg = az; d.elevationDeg = el;
                markDirty();
            }
        }
        ImGui::EndCombo();
    }
    if (!d.source.empty()) ImGui::TextWrapped("Source: %s", d.source.c_str());
    int kind = (int)d.kind;
    if (ImGui::Combo("Type", &kind, "Long rod (APFSDS)\0APCBC full-calibre\0Cored shot (APCR / AP bullet)\0HE shell\0Sphere\0Cylinder\0Shaped-charge jet\0")) { d.kind = (ProjectileKind)kind; markDirty(); }
    if (materialCombo(d.kind == ProjectileKind::HEShell ? "Casing" : "Penetrator", d.material)) markDirty();
    if (d.kind == ProjectileKind::LongRod || d.kind == ProjectileKind::APCBC || d.kind == ProjectileKind::CoredShot)
        if (materialCombo(d.kind == ProjectileKind::LongRod ? "Fin material" : d.kind == ProjectileKind::APCBC ? "AP cap material" : "Carrier body material", d.secondaryMaterial)) markDirty();
    if (d.kind == ProjectileKind::HEShell && materialCombo("Explosive filler", d.fillerMaterial)) markDirty();
    if (inputLength("Diameter", &d.diameter)) markDirty();
    if (d.kind != ProjectileKind::Sphere && inputLength("Length", &d.length)) markDirty();
    if (d.kind == ProjectileKind::LongRod || d.kind == ProjectileKind::APCBC || d.kind == ProjectileKind::CoredShot || d.kind == ProjectileKind::HEShell)
        if (inputLength("Nose length", &d.noseLength)) markDirty();
    if (d.kind == ProjectileKind::LongRod) {
        if (ImGui::SliderInt("Fin count", &d.finCount, 0, 8)) markDirty();
        if (inputLength("Fin span", &d.finSpan)) markDirty();
        if (inputLength("Fin chord", &d.finChord)) markDirty();
        if (inputLength("Fin thickness", &d.finThickness)) markDirty();
    }
    if (d.kind == ProjectileKind::CoredShot) {
        if (inputLength("Core diameter", &d.coreDiameter)) markDirty();
        if (inputLength("Core length", &d.coreLength)) markDirty();
    }
    if (d.kind == ProjectileKind::APCBC && inputLength("Cap length", &d.capLength)) markDirty();
    if (d.kind == ProjectileKind::HEShell) {
        if (inputLength("Wall thickness", &d.wallThickness)) markDirty();
        float ms = d.fuseDelay * 1e3f;
        if (ImGui::DragFloat("Fuse delay", &ms, 0.01f, 0.f, 100.f, "%.3f ms")) { d.fuseDelay = ms * 1e-3f; markDirty(); }
    }
    ImGui::SeparatorText("Flight");
    if (ImGui::DragFloat(d.kind == ProjectileKind::ShapedChargeJet ? "Tip velocity" : "Velocity", &d.velocity, 1.f, 1.f, 1e5f, "%.0f m/s")) markDirty();
    if (d.kind == ProjectileKind::ShapedChargeJet && ImGui::DragFloat("Tail velocity", &d.tailVelocity, 1.f, 1.f, 1e5f, "%.0f m/s")) markDirty();
    float massKg = d.referenceMass;
    if (ImGui::DragFloat("Reference mass", &massKg, 0.01f, 0.f, 1e4f, massKg > 0 ? "%.3f kg" : "from geometry")) { d.referenceMass = massKg; markDirty(); }
    if (ImGui::DragFloat("Azimuth", &d.azimuthDeg, 0.25f, -180, 180, "%.1f deg")) markDirty();
    if (ImGui::DragFloat("Elevation", &d.elevationDeg, 0.25f, -89, 89, "%.1f deg")) markDirty();
    if (ImGui::DragFloat("Yaw (angle of attack)", &d.yawDeg, 0.1f, -30, 30, "%.1f deg")) markDirty();
    float aim[2] = {d.aimOffset.x, d.aimOffset.y};
    const double k = unitToMeters(scene_.unit);
    float aimU[2] = {float(aim[0] / k), float(aim[1] / k)};
    char fmt[32];
    std::snprintf(fmt, sizeof fmt, "%%.4g %s", unitSuffix(scene_.unit));
    if (ImGui::DragFloat2("Aim offset (right, up)", aimU, 0.1f, 0, 0, fmt)) { d.aimOffset = {float(aimU[0] * k), float(aimU[1] * k), 0}; markDirty(); }
    ImGui::TextDisabled("Ctrl+click in the viewport to aim");
    if (estimate_.valid) {
        ImGui::SeparatorText("Analytic cross-check");
        ImGui::Text("Tate-Alekseevskii: %s", formatLength(estimate_.depth).c_str());
        ImGui::Text("Hydrodynamic limit: %s", formatLength(estimate_.hydrodynamic).c_str());
        ImGui::TextDisabled("Rt %.2f GPa, Yp %.2f GPa%s", estimate_.targetResistance * 1e-9, estimate_.penetratorStrength * 1e-9, estimate_.rigid ? " (rigid)" : "");
    }
}

void App::drawElectricInspector() {
    ElectricSettings& e = scene_.electric;
    if (ImGui::Checkbox("Simulate electricity", &e.enabled)) markDirty();
    if (ImGui::Checkbox("Dielectric breakdown (arcs)", &e.arcs)) markDirty();
    if (ImGui::Checkbox("Magnetic (Lorentz) forces", &e.magneticForces)) markDirty();
    float B[3] = {e.externalField.x, e.externalField.y, e.externalField.z};
    if (ImGui::DragFloat3("External B field", B, 0.01f, -100, 100, "%.3f T")) { e.externalField = {B[0], B[1], B[2]}; markDirty(); }
    int remove = -1;
    for (int i = 0; i < (int)scene_.electrics.size(); ++i) {
        ElectricComponent& c = scene_.electrics[i];
        ImGui::PushID(i);
        if (ImGui::CollapsingHeader((c.name + "###comp").c_str(), ImGuiTreeNodeFlags_DefaultOpen)) {
            char name[128];
            std::snprintf(name, sizeof name, "%s", c.name.c_str());
            if (ImGui::InputText("Name", name, sizeof name)) c.name = name;
            ImGui::Checkbox("Enabled", &c.enabled);
            int kind = (int)c.kind;
            if (ImGui::Combo("Kind", &kind, "Voltage source (DC)\0Current source (DC)\0Capacitor bank\0")) c.kind = (ElectricKind)kind;
            if (c.kind == ElectricKind::CurrentSource) ImGui::DragFloat("Current", &c.current, 10.f, -1e7f, 1e7f, "%.4g A");
            else ImGui::DragFloat(c.kind == ElectricKind::CapacitorBank ? "Charge voltage" : "Voltage", &c.voltage, 1.f, -1e7f, 1e7f, "%.4g V");
            if (c.kind == ElectricKind::CapacitorBank) {
                float uF = c.capacitance * 1e6f;
                if (ImGui::DragFloat("Capacitance", &uF, 1.f, 0.001f, 1e9f, "%.4g uF")) c.capacitance = uF * 1e-6f;
                ImGui::Text("Stored energy: %s", fmtEnergy(0.5 * c.capacitance * c.voltage * c.voltage).c_str());
            }
            float mOhm = c.internalResistance * 1e3f;
            if (ImGui::DragFloat("Internal resistance", &mOhm, 0.01f, 0.f, 1e6f, "%.4g mOhm")) c.internalResistance = mOhm * 1e-3f;
            float uH = c.inductance * 1e6f;
            if (ImGui::DragFloat("Series inductance", &uH, 0.01f, 0.f, 1e6f, "%.4g uH")) c.inductance = uH * 1e-6f;
            inputLength3("+ terminal centre", &c.posA);
            inputLength3("+ terminal size", &c.sizeA);
            inputLength3("- terminal centre", &c.posB);
            inputLength3("- terminal size", &c.sizeB);
            float on = c.switchOnTime * 1e6f, off = std::min(c.switchOffTime, 1e3f) * 1e6f;
            if (ImGui::DragFloat("Switch on", &on, 0.1f, 0, 1e9f, "%.3g us")) c.switchOnTime = on * 1e-6f;
            if (ImGui::DragFloat("Switch off", &off, 0.1f, 0, 1e9f, "%.3g us")) c.switchOffTime = off * 1e-6f;
            if (!selection_.empty() && ImGui::Button("Terminals on selected part's ends")) {
                const Part& p = scene_.parts[selection_[0]];
                const Mat3 R = partRotation(p);
                Vec3 lo, hi;
                shapeLocalBounds(p, lo, hi);
                const Vec3 ext = hi - lo;
                int ax = (ext.x >= ext.y && ext.x >= ext.z) ? 0 : (ext.y >= ext.z ? 1 : 2);
                Vec3 a = (lo + hi) * 0.5f, b = a;
                a[ax] = lo[ax]; b[ax] = hi[ax];
                c.posA = p.position + R * a;
                c.posB = p.position + R * b;
                const Vec3 sz = vabs(R * ext) * 1.2f;
                Vec3 t = sz;
                const Vec3 axw = vabs(R * Vec3(ax == 0 ? 1.f : 0.f, ax == 1 ? 1.f : 0.f, ax == 2 ? 1.f : 0.f));
                for (int q = 0; q < 3; ++q) if (axw[q] > 0.5f) t[q] = std::max(ext[ax] * 0.1f, 2e-3f / renderScale_);
                c.sizeA = c.sizeB = t;
                markDirty();
            }
            if (sim_ && sim_->electric() && i < (int)sim_->electric()->components().size()) {
                const ElectricComponentState& s = sim_->electric()->components()[i];
                ImGui::Text("%s  %.4g V  %.4g A  %.4g W", s.on ? "ON " : "off", s.voltage, s.current, s.power);
                ImGui::Text("Network %.4g ohm, delivered %s", s.resistance, fmtEnergy(s.energy).c_str());
            }
            if (ImGui::Button("Remove")) remove = i;
        }
        ImGui::PopID();
    }
    if (remove >= 0) { scene_.electrics.erase(scene_.electrics.begin() + remove); markDirty(); }
    if (ImGui::Button("+ Voltage source")) { ElectricComponent c; c.name = "Voltage source"; scene_.electrics.push_back(c); e.enabled = true; }
    ImGui::SameLine();
    if (ImGui::Button("+ Capacitor bank")) { ElectricComponent c; c.name = "Capacitor bank"; c.kind = ElectricKind::CapacitorBank; scene_.electrics.push_back(c); e.enabled = true; }
}

void App::drawSceneInspector() {
    char name[128];
    std::snprintf(name, sizeof name, "%s", scene_.name.c_str());
    if (ImGui::InputText("Scene name", name, sizeof name)) scene_.name = name;
    SimSettings& s = scene_.settings;
    ImGui::SeparatorText("Precision");
    float budget = float(s.particleBudget);
    if (ImGui::DragFloat("Particle budget", &budget, 1000.f, 1000.f, 5e7f, "%.0f")) s.particleBudget = budget;
    ImGui::TextWrapped("Each level doubles the particle spacing (8x fewer particles). Coarse particles carry the "
                       "mass, stiffness, strength, heat capacity and conductivity of all the atoms they replace, so "
                       "behaviour converges as precision increases.");
    ImGui::SeparatorText("World");
    ImGui::Checkbox("Gravity", &s.gravity);
    ImGui::Checkbox("Ground plane", &s.groundPlane);
    ImGui::Checkbox("Ground under lowest part", &scene_.autoGround);
    if (!scene_.autoGround) inputLength("Ground height", &scene_.groundY);
    ImGui::DragFloat("Ambient temperature", &s.ambientTemp, 1.f, 1.f, 5000.f, "%.1f K");
    ImGui::Checkbox("Settle under gravity first", &s.settleFirst);
    helpMarker("Runs a damped pre-load so structures start in static equilibrium (useful for bridges/towers before a test).");
    ImGui::SeparatorText("Air");
    ImGui::Checkbox("Simulate air (blast waves, drag)", &scene_.air.enabled);
    helpMarker("A compressible-gas solver on a grid around the scene, coupled both ways to the particles: "
               "projectiles and fragments feel drag, HE detonations release their energy as expanding "
               "detonation products (JWL) instead of an instant Gurney kick, and blast waves load structures. "
               "Continuum precision levels only. View > Air pressure slice shows the pressure field while running live.");
    if (scene_.air.enabled) {
        float kpa = scene_.air.pressure * 1e-3f;
        if (ImGui::DragFloat("Ambient pressure", &kpa, 0.5f, 0.f, 1e5f, "%.2f kPa")) scene_.air.pressure = kpa * 1e3f;
        ImGui::DragFloat("Air temperature", &scene_.air.temperature, 1.f, 1.f, 5000.f, "%.1f K");
        inputLength("Air cell size (0 = auto)", &scene_.air.cellSize);
        inputLength("Air padding around scene", &scene_.air.padding);
    }
    ImGui::SeparatorText("Auto-optimizer");
    ImGui::Checkbox("Coarsen quiet regions", &s.autoOptimize);
    helpMarker("Regions carrying only tiny forces are treated as rigid blocks of particles: small loads pass through them as "
               "whole-block motion, and blocks dissolve back into individual particles as soon as their strain grows. "
               "Large speed-up for bridges and buildings under local loads.");
    if (s.autoOptimize) {
        ImGui::DragFloat("Unlock strain", &s.optimizeStrain, 1e-5f, 1e-6f, 1e-2f, "%.1e");
        ImGui::SliderInt("Block size (particles/edge)", &s.optimizeBlock, 2, 8);
    }
    ImGui::SeparatorText("Focus region");
    ImGui::Checkbox("Crop to region", &scene_.cropEnabled);
    if (scene_.cropEnabled) {
        inputLength3("Crop centre", &scene_.cropCenter);
        inputLength3("Crop size", &scene_.cropSize);
        ImGui::Checkbox("Clamp at crop boundary", &scene_.clampCropBoundary);
        if (ImGui::Button("Crop around aim point")) {
            const Mat3 F = shotFrame(scene_.projectile);
            Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
            for (const Part& p : scene_.parts) { const Vec3 he = vabs(partRotation(p) * shapeHalfExtents(p)); lo = vmin(lo, p.position - he); hi = vmax(hi, p.position + he); }
            scene_.cropCenter = (lo + hi) * 0.5f + F.column(0) * scene_.projectile.aimOffset.x + F.column(1) * scene_.projectile.aimOffset.y;
            const float r = std::max(scene_.projectile.diameter * 12.f, 0.3f);
            scene_.cropSize = {r, r, std::max(r, hi.z - lo.z + 0.1f)};
        }
    }
}

// ---------------------------------------------------------------------------
// Outliner (right)
// ---------------------------------------------------------------------------
void App::drawOutliner() {
    const ImGuiViewport* vp = ImGui::GetMainViewport();
    const float w = 300 * dpi_;
    const float timelineH = (state_ == WorldState::Replay || state_ == WorldState::Live) ? 150 * dpi_ : 0.f;
    ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x + vp->WorkSize.x - w, viewportY_));
    ImGui::SetNextWindowSize(ImVec2(w, vp->WorkSize.y - (viewportY_ - vp->WorkPos.y) - timelineH));
    ImGui::Begin("Outliner", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse);
    const bool editing = state_ == WorldState::Edit;
    ImGui::BeginDisabled(!editing);
    if (ImGui::Button("Group")) groupSelection();
    ImGui::SameLine();
    if (ImGui::Button("Ungroup")) ungroupSelection();
    ImGui::SameLine();
    if (ImGui::Button("Split")) ImGui::OpenPopup("splitO");
    if (ImGui::BeginPopup("splitO")) {
        for (int c : kSplitCounts) {
            const std::string l = c ? std::to_string(c) + " sections" : "All units (loose)";
            if (ImGui::MenuItem(l.c_str())) splitSelection(c);
        }
        ImGui::EndPopup();
    }
    ImGui::SameLine();
    if (ImGui::Button("Delete")) deleteSelection();
    ImGui::EndDisabled();
    ImGui::Separator();
    ImGui::BeginChild("##tree");
    auto partRow = [&](int i) {
        const Part& p = scene_.parts[i];
        ImGui::PushID(i);
        const char* icon = p.role == PartRole::Void ? "[void] " : p.role == PartRole::Section ? "[sect] " : "";
        char label[256];
        std::snprintf(label, sizeof label, "%s%s%s", icon, p.name.c_str(), p.sleepUntilHit ? "  (rigid)" : "");
        if (ImGui::Selectable(label, isSelected(i))) selectPart(i, ImGui::GetIO().KeyCtrl);
        if (ImGui::BeginPopupContextItem()) {
            if (!isSelected(i)) selectPart(i, false);
            if (ImGui::MenuItem("Focus")) focusSelection();
            if (ImGui::MenuItem("Duplicate")) duplicateSelection();
            if (ImGui::MenuItem("Group")) groupSelection();
            if (ImGui::BeginMenu("Split")) {
                for (int c : kSplitCounts) {
                    const std::string l = c ? std::to_string(c) + " sections" : "All units (loose)";
                    if (ImGui::MenuItem(l.c_str())) splitSelection(c);
                }
                ImGui::EndMenu();
            }
            if (ImGui::MenuItem("Delete")) deleteSelection();
            ImGui::EndPopup();
        }
        ImGui::PopID();
    };
    for (Group& g : scene_.groups) {
        ImGui::PushID(g.id + 1000000);
        int members = 0;
        for (const Part& p : scene_.parts) members += p.groupId == g.id;
        char label[256];
        std::snprintf(label, sizeof label, "%s (%d)%s%s", g.name.c_str(), members, g.sleepUntilHit ? " rigid" : "",
                      g.driven ? " vehicle" : "");
        ImGuiTreeNodeFlags fl = ImGuiTreeNodeFlags_OpenOnArrow | ImGuiTreeNodeFlags_SpanAvailWidth;
        if (activeGroup_ == g.id) fl |= ImGuiTreeNodeFlags_Selected;
        ImGui::SetNextItemOpen(g.expanded && members < 200, ImGuiCond_Once);
        const bool open = ImGui::TreeNodeEx(label, fl);
        if (ImGui::IsItemClicked() && !ImGui::IsItemToggledOpen()) selectGroup(g.id, ImGui::GetIO().KeyCtrl);
        if (open) {
            ImGuiListClipper clip;
            std::vector<int> idx;
            for (int i = 0; i < (int)scene_.parts.size(); ++i) if (scene_.parts[i].groupId == g.id) idx.push_back(i);
            clip.Begin((int)idx.size());
            while (clip.Step())
                for (int r = clip.DisplayStart; r < clip.DisplayEnd; ++r) partRow(idx[r]);
            ImGui::TreePop();
        }
        ImGui::PopID();
    }
    std::vector<int> loose;
    for (int i = 0; i < (int)scene_.parts.size(); ++i)
        if (scene_.parts[i].groupId < 0 || !scene_.findGroup(scene_.parts[i].groupId)) loose.push_back(i);
    ImGuiListClipper clip;
    clip.Begin((int)loose.size());
    while (clip.Step())
        for (int r = clip.DisplayStart; r < clip.DisplayEnd; ++r) partRow(loose[r]);
    if (scene_.hasProjectile) {
        ImGui::Separator();
        ImGui::TextDisabled("Projectile: %s", scene_.projectile.name.c_str());
    }
    ImGui::EndChild();
    ImGui::End();
    viewportW_ = vp->WorkSize.x - w - (viewportX_ - vp->WorkPos.x);
}

// ---------------------------------------------------------------------------
// Timeline (bottom) for live runs and replays
// ---------------------------------------------------------------------------
void App::drawTimeline() {
    if (state_ != WorldState::Replay && state_ != WorldState::Live) return;
    const ImGuiViewport* vp = ImGui::GetMainViewport();
    const float h = 150 * dpi_;
    ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x, vp->WorkPos.y + vp->WorkSize.y - h));
    ImGui::SetNextWindowSize(ImVec2(vp->WorkSize.x, h));
    ImGui::Begin("Timeline", nullptr, ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse);
    std::vector<float> depth, vel, temp;
    if (state_ == WorldState::Replay && replay_) {
        const int n = replay_->frameCount();
        if (ImGui::Button(replayPlaying_ ? "Pause" : "Play")) replayPlaying_ = !replayPlaying_;
        ImGui::SameLine();
        if (ImGui::ArrowButton("##prev", ImGuiDir_Left)) { replayPlaying_ = false; replayCursor_ = float(std::max(0, replayIndex_ - 1)); loadReplayFrame((int)replayCursor_); }
        ImGui::SameLine();
        if (ImGui::ArrowButton("##next", ImGuiDir_Right)) { replayPlaying_ = false; replayCursor_ = float(std::min(n - 1, replayIndex_ + 1)); loadReplayFrame((int)replayCursor_); }
        ImGui::SameLine();
        ImGui::SetNextItemWidth(ImGui::GetContentRegionAvail().x - 420 * dpi_);
        int f = std::max(0, replayIndex_);
        if (ImGui::SliderInt("##frame", &f, 0, std::max(0, n - 1), "frame %d")) { replayCursor_ = float(f); loadReplayFrame(f); }
        ImGui::SameLine();
        ImGui::Text("t = %s", fmtTime(replayIndex_ >= 0 ? replay_->frameTime(replayIndex_) : 0).c_str());
        ImGui::SameLine();
        ImGui::SetNextItemWidth(100 * dpi_);
        ImGui::DragFloat("##fps", &replayFps_, 0.5f, 0.5f, 240.f, "%.1f frames/s");
        ImGui::SameLine();
        ImGui::Checkbox("Loop", &replayLoop_);
        for (int i = 0; i < n; ++i) {
            const SimStats& s = replay_->frameStats(i);
            depth.push_back(s.penetration * 1e3f);
            vel.push_back(s.projectileVelocity);
            temp.push_back(s.maxTemp);
        }
    } else if (sim_) {
        if (ImGui::Button(livePlaying_ ? "Pause" : "Play")) livePlaying_ = !livePlaying_;
        ImGui::SameLine();
        if (ImGui::Button("Step")) { sim_->step(); sim_->computeStats(); sim_->recordHistory(); }
        ImGui::SameLine();
        ImGui::Text("t = %s   dt = %s   %.2f ms/step", fmtTime(sim_->time()).c_str(), fmtTime(sim_->stats().dt).c_str(), sim_->stats().stepMs);
        ImGui::SameLine();
        ImGui::SetNextItemWidth(120 * dpi_);
        float stopUs = float(liveStopTime_ * 1e6);
        if (ImGui::DragFloat("Stop at", &stopUs, 1.f, 0.f, 1e9f, stopUs > 0 ? "%.4g us" : "never")) liveStopTime_ = stopUs * 1e-6;
        ImGui::SameLine();
        ImGui::SetNextItemWidth(100 * dpi_);
        ImGui::DragFloat("Compute ms/frame", &liveBudgetMs_, 1.f, 5.f, 2000.f, "%.0f");
        ImGui::SameLine();
        bool thermal = sim_->thermalFastForward();
        if (ImGui::Checkbox("Heat fast-forward", &thermal)) sim_->setThermalFastForward(thermal);
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("Freezes motion and steps only heat conduction / cooling with large time steps (seconds to minutes).");
        ImGui::SameLine();
        if (ImGui::Button("Wake all")) sim_->wakeAll();
        for (const HistoryPoint& p : sim_->history()) {
            depth.push_back(p.depthMm);
            vel.push_back(p.projVel);
            temp.push_back(p.maxTemp);
        }
    }
    const float pw = (ImGui::GetContentRegionAvail().x - 20) / 3.f, ph = ImGui::GetContentRegionAvail().y - 4;
    if (!depth.empty()) {
        ImGui::PlotLines("##d", depth.data(), (int)depth.size(), 0, "penetration (mm)", 0, FLT_MAX, ImVec2(pw, ph));
        ImGui::SameLine();
        ImGui::PlotLines("##v", vel.data(), (int)vel.size(), 0, "projectile speed (m/s)", 0, FLT_MAX, ImVec2(pw, ph));
        ImGui::SameLine();
        ImGui::PlotLines("##t", temp.data(), (int)temp.size(), 0, "max temperature (K)", 0, FLT_MAX, ImVec2(pw, ph));
    }
    ImGui::End();
}

void App::drawStatsWindow() {
    const SimStats* st = nullptr;
    if (state_ == WorldState::Replay && replay_ && replayIndex_ >= 0) st = &replay_->frameStats(replayIndex_);
    else if (sim_ && (state_ == WorldState::Live || previewParticles_)) st = &sim_->stats();
    const ImGuiViewport* vp = ImGui::GetMainViewport();
    ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x + vp->WorkSize.x - 300 * dpi_ - 10, viewportY_ + 10), ImGuiCond_Always, ImVec2(1, 0));
    ImGui::SetNextWindowBgAlpha(0.75f);
    ImGui::Begin("Stats", &showStats_, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoFocusOnAppearing);
    ImGui::Text("%.0f fps", ImGui::GetIO().Framerate);
    const char* states[] = {"Editing", "Building", "Live run", "Precomputing", "Replay"};
    ImGui::Text("Mode: %s", states[(int)state_]);
    if (!st) {
        ImGui::TextDisabled("Run or precompute to see results");
        ImGui::End();
        return;
    }
    ImGui::Text("Time %s  (%llu steps)", fmtTime(st->time).c_str(), (unsigned long long)st->steps);
    ImGui::Text("Particles %zu  awake %zu  removed %zu", st->particles, st->awake, st->dead);
    ImGui::Text("Bonds broken %zu / %zu", st->brokenBonds, st->bonds);
    ImGui::Text("Max temperature %.0f K (projectile %.0f, target %.0f)", st->maxTemp, st->maxTempProjectile, st->maxTempTarget);
    ImGui::Text("Molten/vapour particles %zu", st->molten);
    if (st->projectileParticles) {
        ImGui::Separator();
        ImGui::Text("Penetration %s%s", formatLength(st->penetration).c_str(), st->perforated ? "  PERFORATED" : "");
        ImGui::Text("Projectile %.0f m/s, %.0f%% intact", st->projectileVelocity, st->projectileMassFraction * 100.f);
        ImGui::Text("Behind-armour debris %zu", st->behindArmorDebris);
        if (st->detonated) ImGui::TextColored(ImVec4(1, 0.6f, 0.2f, 1), "Filler detonated");
        if (st->reactiveCharges)
            ImGui::TextColored(st->chargesInitiated ? ImVec4(1, 0.6f, 0.2f, 1) : ImVec4(0.7f, 0.8f, 0.7f, 1),
                               "Reactive armour: %zu of %zu charges initiated", st->chargesInitiated, st->reactiveCharges);
        const ShotInfo* sh = state_ == WorldState::Replay && replay_ ? &replay_->header().shot : sim_ ? &sim_->shot() : nullptr;
        if (sh && sh->hit) ImGui::Text("Line-of-sight thickness %s", formatLength(sh->losThickness).c_str());
    }
    if (st->settling) ImGui::TextColored(ImVec4(0.6f, 0.9f, 1, 1), "Settling under gravity...");
    if (ImGui::TreeNode("Energy budget")) {
        ImGui::Text("Initial kinetic  %s", fmtEnergy(st->initialEnergy).c_str());
        ImGui::Text("Kinetic now      %s", fmtEnergy(st->kineticEnergy).c_str());
        ImGui::Text("Elastic stored   %s", fmtEnergy(st->elasticEnergy).c_str());
        ImGui::Text("Heat             %s", fmtEnergy(st->heatEnergy).c_str());
        ImGui::TextDisabled("  plastic work %s, viscosity %s,", fmtEnergy(st->plasticHeat).c_str(), fmtEnergy(st->viscousHeat).c_str());
        ImGui::TextDisabled("  contact %s, friction %s", fmtEnergy(st->contactHeat).c_str(), fmtEnergy(st->frictionHeat).c_str());
        ImGui::TreePop();
    }
    ImGui::End();
}

// ---------------------------------------------------------------------------
// Material editor & atomic structure
// ---------------------------------------------------------------------------
void App::drawMaterialEditor() {
    ImGui::SetNextWindowSize(ImVec2(620 * dpi_, 640 * dpi_), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Materials", &showMaterials_)) { ImGui::End(); return; }
    ImGui::BeginChild("##list", ImVec2(200 * dpi_, 0), ImGuiChildFlags_Borders | ImGuiChildFlags_ResizeX);
    ImGui::InputTextWithHint("##filter", "filter", materialFilter_, sizeof materialFilter_);
    for (int i = 0; i < db_.size(); ++i) {
        const Material& m = db_[i];
        if (materialFilter_[0] && m.name.find(materialFilter_) == std::string::npos) continue;
        ImGui::PushID(i);
        ImGui::ColorButton("##c", ImVec4(m.color[0], m.color[1], m.color[2], 1), ImGuiColorEditFlags_NoTooltip, ImVec2(12, 12));
        ImGui::SameLine();
        if (ImGui::Selectable((m.name + (m.builtin ? "" : " *")).c_str(), materialSel_ == i)) materialSel_ = i;
        ImGui::PopID();
    }
    ImGui::EndChild();
    ImGui::SameLine();
    ImGui::BeginChild("##props");
    if (materialSel_ >= 0 && materialSel_ < db_.size()) {
        Material& m = db_.at(materialSel_);
        ImGui::Text("%s", m.name.c_str());
        ImGui::TextDisabled("%s%s", m.category.c_str(), m.builtin ? " (built-in)" : " (custom)");
        if (!m.notes.empty()) ImGui::TextWrapped("%s", m.notes.c_str());
        if (ImGui::Button("Duplicate as custom")) {
            Material c = m;
            c.builtin = false;
            c.name = m.name + " (custom)";
            materialSel_ = db_.add(c);
        }
        ImGui::SameLine();
        if (m.builtin && ImGui::Button("Reset to defaults")) m = db_.defaultFor(m.name);
        if (!m.builtin) {
            ImGui::SameLine();
            if (ImGui::Button("Delete")) { db_.remove(materialSel_); materialSel_ = 0; ImGui::EndChild(); ImGui::End(); return; }
            char name[128];
            std::snprintf(name, sizeof name, "%s", m.name.c_str());
            if (ImGui::InputText("Name", name, sizeof name, ImGuiInputTextFlags_EnterReturnsTrue)) m.name = name;
        }
        ImGui::ColorEdit3("Colour", m.color);
        ImGui::Checkbox("Brittle", &m.brittle);
        ImGui::SameLine();
        ImGui::Checkbox("Granular", &m.granular);
        if (ImGui::BeginTable("##fields", 2, ImGuiTableFlags_RowBg | ImGuiTableFlags_SizingStretchProp)) {
            for (const MaterialField& f : materialFields()) {
                ImGui::TableNextRow();
                ImGui::TableNextColumn();
                ImGui::TextUnformatted(f.label);
                ImGui::TableNextColumn();
                float v = (m.*(f.ptr)) * f.displayScale;
                char fmt[48];
                std::snprintf(fmt, sizeof fmt, "%s %s", f.format, f.unit);
                ImGui::SetNextItemWidth(-1);
                ImGui::PushID(f.key);
                if (ImGui::DragFloat("##v", &v, std::max(1e-6f, std::fabs(v) * 0.005f), 0, 0, fmt)) m.*(f.ptr) = v / f.displayScale;
                ImGui::PopID();
            }
            ImGui::EndTable();
        }
        ImGui::SeparatorText("Derived");
        ImGui::Text("Young's modulus %.1f GPa, Poisson %.3f", m.youngsModulus() * 1e-9, m.poissonRatio());
        ImGui::Text("Longitudinal wave speed %.0f m/s", m.longitudinalWaveSpeed());
        if (ImGui::Button("Atomic structure / derive from atoms...")) { showAtomic_ = true; atomicTarget_ = 0; }
    }
    ImGui::EndChild();
    ImGui::End();
}

void App::drawAtomicViewer() {
    ImGui::SetNextWindowSize(ImVec2(560 * dpi_, 760 * dpi_), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Atomic structure", &showAtomic_)) { ImGui::End(); return; }
    ImGui::RadioButton("Material", &atomicTarget_, 0);
    ImGui::SameLine();
    ImGui::RadioButton("Selected part", &atomicTarget_, 1);
    std::string matName = materialSel_ < db_.size() ? db_[materialSel_].name : "RHA Steel";
    Part* part = nullptr;
    if (atomicTarget_ == 1 && !selection_.empty()) {
        part = &scene_.parts[selection_[0]];
        matName = part->material;
    } else if (atomicTarget_ == 0) {
        if (materialCombo("##mat", matName)) materialSel_ = std::max(0, db_.find(matName));
    }
    const int mi = db_.find(matName);
    if (mi < 0) { ImGui::End(); return; }
    Material& m = db_.at(mi);
    ImGui::Text("%s", m.name.c_str());

    // Lattice controls (material crystal, or the part's arrangement override)
    int lat = part ? (int)part->lattice : (int)m.crystal;
    const char* names = "Auto\0Simple cubic\0Body-centred cubic\0Face-centred cubic\0Hexagonal close-packed\0Diamond cubic\0Custom\0";
    if (ImGui::Combo(part ? "Part arrangement" : "Crystal", &lat, names)) {
        if (part) { part->lattice = (LatticeKind)lat; markDirty(); }
        else m.crystal = (LatticeKind)lat;
    }
    LatticeKind lk = part ? part->lattice : m.crystal;
    std::string* basis = part ? &part->customBasis : &m.crystalBasis;
    Vec3* cell = part ? &part->customCell : &m.crystalCell;
    if (part && lk == LatticeKind::Auto) { lk = m.crystal; basis = &m.crystalBasis; cell = &m.crystalCell; }
    if (lk == LatticeKind::Custom) {
        char buf[1024];
        std::snprintf(buf, sizeof buf, "%s", basis->c_str());
        if (ImGui::InputTextMultiline("Basis sites", buf, sizeof buf, ImVec2(-1, 70 * dpi_))) { *basis = buf; markDirty(); }
        float c[3] = {cell->x, cell->y, cell->z};
        if (ImGui::DragFloat3("Cell edge ratios", c, 0.01f, 0.1f, 10.f)) { *cell = {c[0], c[1], c[2]}; markDirty(); }
        if (ImGui::SmallButton("+ site at centre")) { *basis += (basis->empty() ? "" : "; ") + std::string("0.5 0.5 0.5"); markDirty(); }
    }
    const LatticeDef def = makeLattice(lk == LatticeKind::Auto ? m.crystal : lk, *basis, *cell);
    ImGui::SliderInt("Cells shown", &atomCells_, 1, 5);

    // Viewport image with orbit drag
    const float side = std::min(ImGui::GetContentRegionAvail().x, 420 * dpi_);
    if (atomOffscreen_ >= 0) {
        renderer_->resizeOffscreen(atomOffscreen_, (uint32_t)side, (uint32_t)side);
        ImGui::Image((ImTextureID)renderer_->offscreenSRV(atomOffscreen_), ImVec2(side, side));
        if (ImGui::IsItemHovered()) {
            const ImGuiIO& io = ImGui::GetIO();
            if (ImGui::IsMouseDragging(ImGuiMouseButton_Left)) atomCam_.orbit(io.MouseDelta.x * 0.01f, io.MouseDelta.y * 0.01f);
            if (io.MouseWheel != 0) atomCam_.zoom(io.MouseWheel > 0 ? 0.9f : 1.1f);
        }
    }
    if (!def.valid) { ImGui::TextColored(ImVec4(1, 0.4f, 0.4f, 1), "Invalid lattice: %s", def.error.c_str()); ImGui::End(); return; }
    const double rnn = atomicSpacing(m, def);
    ImGui::Text("Nearest neighbour %s, %.2f neighbours, %.1f bonds in horizon", formatLength(rnn).c_str(), def.coordination, def.bondsWithinHorizon);
    ImGui::Text("Atoms per m^3: %.4g", 1.0 / (def.volumePerSite * rnn * rnn * rnn));

    ImGui::SeparatorText("Interatomic potential (Morse)");
    ImGui::Checkbox("Custom potential", &m.useCustomPotential);
    if (m.useCustomPotential) {
        ImGui::DragFloat("Well depth D", &m.morseDepthEV, 0.001f, 0.001f, 20.f, "%.4f eV");
        ImGui::DragFloat("Width a", &m.morseAlphaPerA, 0.001f, 0.1f, 10.f, "%.4f 1/A");
        ImGui::DragFloat("Equilibrium r0", &m.morseR0A, 0.001f, 0.5f, 10.f, "%.4f A");
    }
    const MorseParams mp = fitMorse(m, def);
    if (mp.ok) ImGui::TextDisabled("D = %.4f eV, a = %.4f 1/A, r0 = %.4f A, cutoff %.3f A", mp.D / kElectronVolt, mp.a * 1e-10, mp.r0 * 1e10, mp.rc * 1e10);

    ImGui::SeparatorText("Upscaling: atoms -> bulk (Cauchy-Born)");
    ImGui::TextWrapped("Derives the continuum properties that coarse particles carry from this atomic structure, so an "
                       "upscaled block of material behaves like all of its atoms acting together.");
    const HomogenizedProps hp = homogenize(m, def);
    if (hp.ok) {
        ImGui::Text("Density %.0f kg/m3   Cohesive energy %.3f eV/atom", hp.density, hp.cohesiveEV);
        ImGui::Text("C11 %.1f  C12 %.1f  C44 %.1f GPa", hp.C[0][0] * 1e-9, hp.C[0][1] * 1e-9, hp.C[3][3] * 1e-9);
        ImGui::Text("Bulk %.1f GPa  Shear %.1f GPa  Young %.1f GPa  Poisson %.3f", hp.bulk * 1e-9, hp.shear * 1e-9, hp.youngs * 1e-9, hp.poisson);
        ImGui::Text("K' %.2f   Ideal tensile strength %.1f GPa at %.1f%% strain", hp.kPrime, hp.idealTensile * 1e-9, hp.idealStrain * 100);
        ImGui::Text("Heat capacity %.0f J/kgK  Debye %.0f K  Melt est. %.0f K", hp.specificHeat, hp.debyeTemp, hp.meltEstimate);
        ImGui::Text("Thermal expansion %.2f e-6/K", hp.thermalExpansion * 1e6);
        if (!hp.note.empty()) ImGui::TextDisabled("%s", hp.note.c_str());
        if (ImGui::Button("Apply derived properties to the material")) {
            if (m.builtin) {
                Material c = m;
                c.builtin = false;
                c.name = m.name + " (from atoms)";
                applyHomogenized(c, hp);
                materialSel_ = db_.add(c);
                toast("Created custom material '" + c.name + "' from its atomic structure");
            } else {
                applyHomogenized(m, hp);
                toast("Updated '" + m.name + "' from its atomic structure");
            }
        }
        ImGui::TextDisabled("Yield and fracture stay as set: real crystals fail far below their ideal strength (defects).");
    } else {
        ImGui::TextDisabled("%s", hp.note.c_str());
    }
    ImGui::End();
}

void App::drawSettingsWindow() {
    ImGui::SetNextWindowSize(ImVec2(420 * dpi_, 520 * dpi_), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Simulation settings", &showSettings_)) { ImGui::End(); return; }
    SimSettings& s = sim_ && state_ == WorldState::Live ? sim_->settings() : scene_.settings;
    ImGui::TextDisabled(sim_ && state_ == WorldState::Live ? "Editing the running simulation" : "Applies to the next run");
    ImGui::SeparatorText("Numerics");
    ImGui::SliderFloat("Courant number", &s.courant, 0.05f, 0.4f);
    ImGui::SliderFloat("Max travel per step", &s.maxStepTravel, 0.02f, 0.2f);
    ImGui::SliderFloat("Bond damping", &s.bondDamping, 0.f, 0.3f);
    ImGui::SliderFloat("Contact damping", &s.contactDamping, 0.f, 0.5f);
    ImGui::SliderFloat("Shock viscosity", &s.shockViscosity, 0.f, 1.f);
    ImGui::SliderFloat("Contact stiffness", &s.contactStiffness, 0.1f, 3.f);
    ImGui::SliderFloat("Taylor-Quinney (plastic work to heat)", &s.taylorQuinney, 0.f, 1.f);
    ImGui::SeparatorText("Material models");
    ImGui::Checkbox("Advanced material models", &s.advancedMaterials);
    helpMarker("Johnson-Cook ductile damage (fracture strain depends on stress triaxiality, strain rate and "
               "temperature) for metals, Johnson-Holmquist JH-2 for ceramics and glass (intact / comminuted "
               "strength surfaces), RHT for concrete, Mie-Grueneisen equations of state built from shock "
               "Hugoniot data, and finite-strain volume in the EOS. Parameters are in the material editor. "
               "Off = the original failure-strain model with a Murnaghan EOS.");
    ImGui::SeparatorText("Heat");
    ImGui::Checkbox("Heat conduction", &s.heatConduction);
    ImGui::Checkbox("Radiation / convection cooling", &s.surfaceCooling);
    ImGui::DragFloat("Convection coefficient", &s.convectionCoeff, 0.5f, 0, 1000, "%.1f W/m2K");
    ImGui::SeparatorText("Sleeping");
    ImGui::DragFloat("Wake speed", &s.wakeSpeed, 0.1f, 0.01f, 100.f, "%.2f m/s");
    ImGui::Checkbox("Allow re-sleep", &s.allowResleep);
    int threads = s.threads;
    if (ImGui::SliderInt("Threads (0 = all)", &threads, 0, 64)) s.threads = threads;
    ImGui::SeparatorText("Display");
    ImGui::SliderFloat("Glow", &disp_.glow, 0.f, 4.f);
    ImGui::SliderFloat("Particle size", &disp_.particleScale, 0.3f, 2.f);
    ImGui::DragFloatRange2("Temperature range", &disp_.tempMin, &disp_.tempMax, 5.f, 1.f, 50000.f, "%.0f K");
    ImGui::Checkbox("Cross-section", &disp_.crossSection);
    if (disp_.crossSection) {
        ImGui::Combo("Axis", &disp_.crossAxis, "X\0Y\0Z\0");
        inputLength("Offset", &disp_.crossOffset);
        ImGui::Checkbox("Flip side", &disp_.crossFlip);
    }
    ImGui::Checkbox("Hide projectile", &disp_.hideProjectile);
    ImGui::Checkbox("Hide targets", &disp_.hideTargets);
    ImGui::End();
}

void App::drawHelpWindow() {
    ImGui::SetNextWindowSize(ImVec2(560 * dpi_, 600 * dpi_), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Help", &showHelp_)) { ImGui::End(); return; }
    ImGui::SeparatorText("Camera");
    ImGui::BulletText("Right-drag: orbit   Middle-drag: pan   Wheel: zoom   F: frame selection");
    ImGui::SeparatorText("Editing");
    ImGui::BulletText("Click: select   Ctrl+click: add to selection   W/E/R: move/rotate/scale gizmo");
    ImGui::BulletText("Ctrl+C / Ctrl+V / Ctrl+D: copy / paste / duplicate   Del: delete");
    ImGui::BulletText("Ctrl+G: group (members bond as one object)   Ctrl+Shift+G: ungroup");
    ImGui::BulletText("Split: 4 ... 16384 sections, or all units loose. Sections keep bonding while grouped & welded.");
    ImGui::BulletText("Ctrl+click on a target: aim the projectile there");
    ImGui::SeparatorText("Running");
    ImGui::BulletText("Precompute & replay: simulates the chosen time once, then scrub it freely (Space: play/pause, Left/Right: step).");
    ImGui::BulletText("Run live: steps interactively; Demolish/Heat tools act on the running structure.");
    ImGui::BulletText("C: cross-section   1-9: colour modes");
    ImGui::SeparatorText("Physics");
    ImGui::TextWrapped(
        "Coarse levels use state-based peridynamics: every particle carries the mass, elastic moduli (Murnaghan EOS), "
        "Johnson-Cook strength, failure strain, heat capacity, conductivity and phase changes of the material it replaces. "
        "Level 0 is molecular dynamics with fitted Morse potentials; level -1 resolves electrons with the electron force "
        "field. Results converge with precision but are not a certified engineering code: thin features need several "
        "particles across them, and projectile results should be read alongside the analytic Tate estimate shown in the "
        "Projectile tab.");
    ImGui::End();
}

void App::drawStatusToasts() {
    const ImGuiViewport* vp = ImGui::GetMainViewport();
    float y = vp->WorkPos.y + vp->WorkSize.y - 170 * dpi_;
    int k = 0;
    for (auto it = toasts_.rbegin(); it != toasts_.rend() && k < 5; ++it, ++k) {
        ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x + vp->WorkSize.x * 0.5f, y), ImGuiCond_Always, ImVec2(0.5f, 1.f));
        ImGui::SetNextWindowBgAlpha(std::min(1.f, it->time) * 0.85f);
        char id[32];
        std::snprintf(id, sizeof id, "##toast%d", k);
        ImGui::Begin(id, nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoInputs |
                                      ImGuiWindowFlags_NoFocusOnAppearing | ImGuiWindowFlags_NoNav);
        ImGui::PushTextWrapPos(ImGui::GetFontSize() * 40.f);
        ImGui::TextUnformatted(it->text.c_str());
        ImGui::PopTextWrapPos();
        y -= ImGui::GetWindowHeight() + 4;
        ImGui::End();
    }
}

// ---------------------------------------------------------------------------
// Gizmo, shortcuts and viewport input
// ---------------------------------------------------------------------------
void App::drawGizmo() {
    if (state_ != WorldState::Edit || selection_.empty()) return;
    const ImGuiIO& io = ImGui::GetIO();
    ImGuizmo::SetOrthographic(false);
    ImGuizmo::SetDrawlist(ImGui::GetBackgroundDrawList());
    ImGuizmo::SetRect(0, 0, io.DisplaySize.x, io.DisplaySize.y);
    XMFLOAT4X4 view, proj;
    XMStoreFloat4x4(&view, cam_.view());
    XMStoreFloat4x4(&proj, cam_.proj(io.DisplaySize.x / std::max(1.f, io.DisplaySize.y)));
    const bool single = selection_.size() == 1;
    const Part& first = scene_.parts[selection_[0]];
    const Mat3 R = single ? partRotation(first) : Mat3{};
    const Vec3 pivot = single ? first.position : selectionCenter();
    const Vec3 tp = toRender(pivot);
    XMFLOAT4X4 m;
    XMStoreFloat4x4(&m, XMMATRIX(R.m[0][0], R.m[1][0], R.m[2][0], 0, R.m[0][1], R.m[1][1], R.m[2][1], 0, R.m[0][2], R.m[1][2],
                                 R.m[2][2], 0, tp.x, tp.y, tp.z, 1));
    XMFLOAT4X4 delta;
    const ImGuizmo::OPERATION op = gizmoOp_ == GizmoOp::Translate ? ImGuizmo::TRANSLATE
                                   : gizmoOp_ == GizmoOp::Rotate  ? ImGuizmo::ROTATE
                                                                  : ImGuizmo::SCALE;
    float snapV[3];
    if (op == ImGuizmo::TRANSLATE) snapV[0] = snapV[1] = snapV[2] = snapSize_ * renderScale_;
    else if (op == ImGuizmo::ROTATE) snapV[0] = snapV[1] = snapV[2] = snapAngle_;
    else snapV[0] = snapV[1] = snapV[2] = 0.1f;
    const bool locked = std::any_of(selection_.begin(), selection_.end(), [&](int i) { return scene_.parts[i].locked; });
    if (locked) return;
    if (!ImGuizmo::Manipulate(&view._11, &proj._11, op, gizmoLocal_ ? ImGuizmo::LOCAL : ImGuizmo::WORLD, &m._11, &delta._11,
                              snap_ ? snapV : nullptr))
        return;
    if (op == ImGuizmo::TRANSLATE) {
        const Vec3 np(m._41, m._42, m._43);
        const Vec3 d = (np - tp) / renderScale_;
        for (int i : selection_) scene_.parts[i].position += d;
    } else if (op == ImGuizmo::ROTATE) {
        Vec3 c0 = normalize(Vec3(m._11, m._12, m._13)), c1 = normalize(Vec3(m._21, m._22, m._23)), c2 = normalize(Vec3(m._31, m._32, m._33));
        const Mat3 Rn = Mat3::fromColumns(c0, c1, c2);
        const Mat3 dR = Rn * R.transposed();
        for (int i : selection_) {
            Part& p = scene_.parts[i];
            p.position = pivot + dR * (p.position - pivot);
            p.rotationDeg = (dR * partRotation(p)).toEulerDeg();
        }
    } else {
        const Vec3 s(length(Vec3(delta._11, delta._12, delta._13)), length(Vec3(delta._21, delta._22, delta._23)),
                     length(Vec3(delta._31, delta._32, delta._33)));
        for (int i : selection_) {
            Part& p = scene_.parts[i];
            switch (p.shape) {
            case ShapeKind::Cylinder: case ShapeKind::Tube: case ShapeKind::Cone: {
                const float r = 0.5f * (s.x + s.y);
                p.size.x *= r; p.size.y *= r; p.size.z *= s.z;
                break;
            }
            case ShapeKind::Sphere: { const float r = (s.x + s.y + s.z) / 3.f; p.size *= r; break; }
            default: p.size = vmul(p.size, s); break;
            }
            if (!single) p.position = pivot + vmul(p.position - pivot, s);
        }
    }
    markDirty();
}

void App::handleShortcuts() {
    ImGuiIO& io = ImGui::GetIO();
    if (io.WantTextInput) return;
    const bool ctrl = io.KeyCtrl, shift = io.KeyShift;
    const bool editing = state_ == WorldState::Edit;
    if (ImGui::IsKeyPressed(ImGuiKey_F1)) showHelp_ = !showHelp_;
    if (ImGui::IsKeyPressed(ImGuiKey_F)) focusSelection();
    if (ImGui::IsKeyPressed(ImGuiKey_C) && !ctrl) disp_.crossSection = !disp_.crossSection;
    for (int k = 0; k < 9; ++k)
        if (ImGui::IsKeyPressed((ImGuiKey)(ImGuiKey_1 + k)) && !ctrl && k < (int)ColorMode::Count) disp_.colorMode = (ColorMode)k;
    if (state_ == WorldState::Replay && replay_) {
        if (ImGui::IsKeyPressed(ImGuiKey_Space)) replayPlaying_ = !replayPlaying_;
        if (ImGui::IsKeyPressed(ImGuiKey_RightArrow)) { replayPlaying_ = false; replayCursor_ = float(std::min(replay_->frameCount() - 1, replayIndex_ + 1)); loadReplayFrame((int)replayCursor_); }
        if (ImGui::IsKeyPressed(ImGuiKey_LeftArrow)) { replayPlaying_ = false; replayCursor_ = float(std::max(0, replayIndex_ - 1)); loadReplayFrame((int)replayCursor_); }
    }
    if (state_ == WorldState::Live && ImGui::IsKeyPressed(ImGuiKey_Space)) livePlaying_ = !livePlaying_;
    if (ctrl && ImGui::IsKeyPressed(ImGuiKey_S)) {
        std::string p = scenePath_;
        if (p.empty()) p = fileDialog(hwnd_, true, L"ArmorSim scene (*.armor)\0*.armor\0", L"armor");
        std::string err;
        if (!p.empty() && saveScene(p, scene_, db_, err)) { scenePath_ = p; sceneDirty_ = false; toast("Saved " + p); }
    }
    if (!editing) return;
    if (ImGui::IsKeyPressed(ImGuiKey_W) && !ctrl) gizmoOp_ = GizmoOp::Translate;
    if (ImGui::IsKeyPressed(ImGuiKey_E) && !ctrl) gizmoOp_ = GizmoOp::Rotate;
    if (ImGui::IsKeyPressed(ImGuiKey_R) && !ctrl) gizmoOp_ = GizmoOp::Scale;
    if (ctrl && ImGui::IsKeyPressed(ImGuiKey_C)) copySelection();
    if (ctrl && ImGui::IsKeyPressed(ImGuiKey_V)) pasteClipboard();
    if (ctrl && ImGui::IsKeyPressed(ImGuiKey_D)) duplicateSelection();
    if (ctrl && ImGui::IsKeyPressed(ImGuiKey_G)) { if (shift) ungroupSelection(); else groupSelection(); }
    if (ImGui::IsKeyPressed(ImGuiKey_Delete)) deleteSelection();
    if (ImGui::IsKeyPressed(ImGuiKey_Escape)) clearSelection();
}

void App::handleViewportInput() {
    ImGuiIO& io = ImGui::GetIO();
    if (io.WantCaptureMouse || ImGuizmo::IsOver() || ImGuizmo::IsUsing()) return;
    if (ImGui::IsMouseDragging(ImGuiMouseButton_Right)) cam_.orbit(io.MouseDelta.x * 0.006f, io.MouseDelta.y * 0.006f);
    if (ImGui::IsMouseDragging(ImGuiMouseButton_Middle))
        cam_.pan(io.MouseDelta.x / std::max(1.f, io.DisplaySize.y), io.MouseDelta.y / std::max(1.f, io.DisplaySize.y));
    if (io.MouseWheel != 0) cam_.zoom(io.MouseWheel > 0 ? 0.88f : 1.0f / 0.88f);
    if (!ImGui::IsMouseClicked(ImGuiMouseButton_Left)) return;
    const float mx = io.MousePos.x, my = io.MousePos.y;
    if (state_ == WorldState::Live && toolMode_ != 0) { demolishAtCursor(mx, my, toolMode_ == 2); return; }
    if (state_ != WorldState::Edit) return;
    const int hit = pickPart(mx, my);
    if (io.KeyCtrl && scene_.hasProjectile && hit >= 0 && !io.KeyShift) {
        // Ctrl+click: aim at the clicked surface point.
        XMFLOAT3 o, d;
        cam_.ray(mx, my, io.DisplaySize.x, io.DisplaySize.y, o, d);
        const Vec3 ro = fromRender({o.x, o.y, o.z}), rd = normalize(Vec3(d.x, d.y, d.z));
        Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
        for (const Part& p : scene_.parts) { const Vec3 he = vabs(partRotation(p) * shapeHalfExtents(p)); lo = vmin(lo, p.position - he); hi = vmax(hi, p.position + he); }
        const Vec3 center = (lo + hi) * 0.5f;
        const Mat3 F = shotFrame(scene_.projectile);
        // intersect the pick ray with the plane through the target centre normal to the shot
        const Vec3 n = F.column(2);
        const float denom = dot(rd, n);
        if (std::fabs(denom) > 1e-6f) {
            const float t = dot(center - ro, n) / denom;
            const Vec3 x = ro + rd * t - center;
            scene_.projectile.aimOffset = {dot(x, F.column(0)), dot(x, F.column(1)), 0};
            markDirty();
            toast("Aim point set");
        }
        return;
    }
    if (hit >= 0) {
        const Part& p = scene_.parts[hit];
        if (p.groupId >= 0 && !io.KeyAlt) {
            // Click selects the whole group; Alt+click selects just the part.
            if (!io.KeyCtrl) clearSelection();
            selectGroup(p.groupId, true);
        } else {
            selectPart(hit, io.KeyCtrl);
        }
    } else if (!io.KeyCtrl) {
        clearSelection();
    }
}

// ---------------------------------------------------------------------------
// Air pressure slice (live runs with Scene > Air enabled)
// ---------------------------------------------------------------------------
void App::drawAirWindow() {
    {
        const ImGuiViewport* vp = ImGui::GetMainViewport();
        ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x + vp->WorkSize.x * 0.26f, vp->WorkPos.y + 3.f * ImGui::GetFrameHeightWithSpacing() + 8.f),
                                ImGuiCond_FirstUseEver);
    }
    ImGui::SetNextWindowSize(ImVec2(460 * dpi_, 520 * dpi_), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Air pressure", &showAir_)) { ImGui::End(); return; }
    const AirSolver* air = (sim_ && state_ == WorldState::Live) ? sim_->air() : nullptr;
    if (!air || !air->active()) {
        ImGui::TextWrapped("%s", !scene_.air.enabled
                                     ? "Air is off. Enable it under Scene > Air, then Run live."
                                     : "The pressure field is shown while a live run with air is active "
                                       "(replays store particles only).");
        ImGui::End();
        return;
    }
    ImGui::Checkbox("Follow shot height", &airSliceAuto_);
    if (airSliceAuto_ && sim_->shot().valid) airSliceY_ = sim_->shot().aim.y;
    ImGui::SameLine();
    ImGui::SetNextItemWidth(140 * dpi_);
    if (inputLength("Slice height", &airSliceY_)) airSliceAuto_ = false;
    ImGui::SameLine();
    ImGui::SetNextItemWidth(110 * dpi_);
    ImGui::DragFloat("##range", &airRangeKPa_, 1.f, 0.f, 1e7f, airRangeKPa_ > 0 ? "+/-%.0f kPa" : "auto range");
    const AirSolver::Slice sl = air->slice(airSliceY_);
    const float p0 = scene_.air.pressure;
    float peak = 0.f;
    for (float p : sl.pressure) if (p >= 0.f) peak = std::max(peak, std::fabs(p - p0));
    const float range = airRangeKPa_ > 0 ? airRangeKPa_ * 1e3f : std::max(peak, 1.f);
    ImGui::Text("Peak overpressure %.1f kPa | gas energy %.3g kJ | slice max %.1f kPa", air->peakOverpressure() * 1e-3f,
                air->gasEnergy() * 1e-3, peak * 1e-3f);
    if (sl.nx <= 0 || sl.nz <= 0 || (int)sl.pressure.size() < sl.nx * sl.nz) {
        ImGui::TextDisabled("Slice height is outside the air grid.");
        ImGui::End();
        return;
    }
    // Heat map: blue = below ambient, white = ambient, red = above; signed log scale from 0.1 kPa to
    // the range so a 100 MPa fireball and a 10 kPa blast front are both visible. Solids are grey.
    const float logRange = std::log1p(range / 100.f);
    const ImVec2 avail = ImGui::GetContentRegionAvail();
    const float scale = std::min(avail.x / sl.nx, (avail.y - 24 * dpi_) / sl.nz);
    const ImVec2 o = ImGui::GetCursorScreenPos();
    ImDrawList* dl = ImGui::GetWindowDrawList();
    for (int k = 0; k < sl.nz; ++k)
        for (int i = 0; i < sl.nx; ++i) {
            const float pc = sl.pressure[size_t(k) * sl.nx + i];
            float r, g, b;
            if (pc < 0.f) { r = g = b = 0.35f; } // solid / ground
            else {
                const float dp = pc - p0;
                const float t = std::copysign(std::min(1.f, std::log1p(std::fabs(dp) / 100.f) / logRange), dp);
                if (t < 0) { r = 1.f + 0.8f * t; g = 1.f + 0.6f * t; b = 1.f; }
                else { r = 1.f; g = 1.f - 0.75f * t; b = 1.f - 0.85f * t; }
            }
            // z grows downwards on screen so the view matches the top-down camera
            const ImVec2 a(o.x + i * scale, o.y + k * scale);
            dl->AddRectFilled(a, ImVec2(a.x + scale + 0.5f, a.y + scale + 0.5f), ImGui::GetColorU32(ImVec4(r, g, b, 1.f)));
        }
    ImGui::InvisibleButton("##slice", ImVec2(sl.nx * scale, sl.nz * scale));
    if (ImGui::IsItemHovered()) {
        const ImVec2 m = ImGui::GetMousePos();
        const int i = std::clamp(int((m.x - o.x) / scale), 0, sl.nx - 1), k = std::clamp(int((m.y - o.y) / scale), 0, sl.nz - 1);
        ImGui::SetTooltip("x %.3f m, z %.3f m\n%.1f kPa (overpressure %+.1f kPa)", sl.origin.x + (i + 0.5f) * sl.cell,
                          sl.origin.z + (k + 0.5f) * sl.cell, sl.pressure[size_t(k) * sl.nx + i] * 1e-3f,
                          (sl.pressure[size_t(k) * sl.nx + i] - p0) * 1e-3f);
    }
    ImGui::TextDisabled("Top-down slice, %d x %d cells of %.3g mm. Red: above ambient, blue: below, grey: solid (log scale).",
                        sl.nx, sl.nz, sl.cell * 1e3f);
    ImGui::End();
}
