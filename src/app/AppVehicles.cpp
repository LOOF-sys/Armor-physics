// Vehicle parts library: every folder under assets/tanks/ with an OBJ model becomes a
// spawnable vehicle. Each OBJ object (armour plate, turret casting, gun, road wheel,
// engine...) can be spawned on its own, by category, or as the whole vehicle.
//
// Folder layout (see assets/tanks/t34):
//   <name>_full.obj        every component
//   <name>_armor_only.obj  optional; armour shell only
//   parts.csv              optional; object,category,label (otherwise guessed from names)
//   ARMOR.md               optional; first heading gives the display name
#include "App.h"
#include "Mesh.h"
#include "imgui.h"
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>

namespace fs = std::filesystem;

namespace {

const char* kCategories[] = {"Hull armour", "Turret armour", "Gun", "Running gear", "Internals", "Other"};
constexpr int kCategoryCount = 6;

int categoryIndex(const std::string& c) {
    for (int i = 0; i < kCategoryCount; ++i)
        if (c == kCategories[i]) return i;
    return kCategoryCount - 1;
}

std::string lower(std::string s) {
    for (char& c : s) c = (char)std::tolower((unsigned char)c);
    return s;
}

bool startsWith(const std::string& s, const char* p) { return s.rfind(p, 0) == 0; }
bool contains(const std::string& s, const char* p) { return s.find(p) != std::string::npos; }

// Category from the object name when parts.csv doesn't say.
std::string guessCategory(const std::string& object) {
    const std::string n = lower(object);
    if (startsWith(n, "gun") || contains(n, "barrel") || contains(n, "breech") || contains(n, "recoil") ||
        contains(n, "coax") || contains(n, "muzzle"))
        return "Gun";
    if (startsWith(n, "turret") || contains(n, "mantlet") || contains(n, "cupola") || contains(n, "gunshield"))
        return "Turret armour";
    if (contains(n, "track") || contains(n, "roadwheel") || contains(n, "road_wheel") || contains(n, "roller") ||
        contains(n, "idler") || contains(n, "sprocket") || contains(n, "finaldrive") || contains(n, "fender") ||
        contains(n, "bogie") || contains(n, "wheel") || contains(n, "suspension"))
        return "Running gear";
    if (contains(n, "engine") || contains(n, "transmission") || contains(n, "fuel") || contains(n, "firewall") ||
        contains(n, "generator") || contains(n, "motor") || contains(n, "radiator") || contains(n, "fan") ||
        contains(n, "ammo") || contains(n, "battery") || contains(n, "gearbox"))
        return "Internals";
    return "Hull armour";
}

// "UFP_102mm_54deg" -> "UFP 102 mm @ 54 deg", "HullSideUpperFront_L_76mm" -> "Hull Side Upper Front (left) 76 mm"
std::string prettyLabel(const std::string& object) {
    std::string out;
    std::stringstream ss(object);
    std::string tok;
    while (std::getline(ss, tok, '_')) {
        if (tok.empty()) continue;
        std::string t;
        for (size_t i = 0; i < tok.size(); ++i) { // split CamelCase (but keep acronyms like UFP together)
            const bool up = std::isupper((unsigned char)tok[i]) != 0;
            if (i > 0 && up && std::islower((unsigned char)tok[i - 1])) t += ' ';
            t += tok[i];
        }
        if (t == "L") t = "(left)";
        else if (t == "R") t = "(right)";
        else if (t.size() >= 2 && (t[0] == 'L' || t[0] == 'R') && std::all_of(t.begin() + 1, t.end(), [](char c) { return std::isdigit((unsigned char)c); }))
            t = std::string(t[0] == 'L' ? "left " : "right ") + t.substr(1); // RoadWheel_L3 -> left 3
        const size_t mm = t.find("mm");
        if (mm != std::string::npos && mm > 0 && std::isdigit((unsigned char)t[mm - 1]))
            t = t.substr(0, mm) + " mm" + t.substr(mm + 2);
        if (t.size() > 3 && t.compare(t.size() - 3, 3, "deg") == 0 && std::isdigit((unsigned char)t[t.size() - 4]))
            t = "@ " + t.substr(0, t.size() - 3) + " deg";
        if (!out.empty()) out += ' ';
        out += t;
    }
    return out.empty() ? object : out;
}

// Minimal CSV splitter (quoted fields, "" escapes).
std::vector<std::string> csvSplit(const std::string& line) {
    std::vector<std::string> f;
    std::string cur;
    bool q = false;
    for (size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (q) {
            if (c == '"' && i + 1 < line.size() && line[i + 1] == '"') { cur += '"'; ++i; }
            else if (c == '"') q = false;
            else cur += c;
        } else if (c == '"') q = true;
        else if (c == ',') { f.push_back(cur); cur.clear(); }
        else cur += c;
    }
    f.push_back(cur);
    for (std::string& s : f) {
        while (!s.empty() && (s.back() == '\r' || s.back() == ' ')) s.pop_back();
        while (!s.empty() && s.front() == ' ') s.erase(s.begin());
    }
    return f;
}

std::string fmtMass(double kg) {
    char b[48];
    if (kg >= 1000) std::snprintf(b, sizeof b, "%.2f t", kg * 1e-3);
    else std::snprintf(b, sizeof b, "%.0f kg", kg);
    return b;
}

bool isArmourCategory(const std::string& c) { return c == "Hull armour" || c == "Turret armour"; }

} // namespace

// ---------------------------------------------------------------------------
// Scanning and loading
// ---------------------------------------------------------------------------
void App::scanVehicles() {
    vehiclesScanned_ = true;
    std::vector<VehicleInfo> found;
    std::error_code ec;
    const fs::path root = resolveAsset("assets/tanks");
    if (!fs::is_directory(root, ec)) { vehicles_.clear(); return; }
    for (const auto& dir : fs::directory_iterator(root, ec)) {
        if (!dir.is_directory(ec)) continue;
        VehicleInfo v;
        v.id = dir.path().filename().string();
        v.name = v.id;
        for (const auto& f : fs::directory_iterator(dir.path(), ec)) {
            if (f.path().extension() != ".obj") continue;
            const std::string stem = lower(f.path().stem().string());
            if (contains(stem, "armor_only") || contains(stem, "armour_only")) v.armourObj = f.path().string();
            else if (contains(stem, "_full") || v.fullObj.empty()) v.fullObj = f.path().string();
        }
        if (v.fullObj.empty() && v.armourObj.empty()) continue;
        // Display name and summary from ARMOR.md
        std::ifstream md(dir.path() / "ARMOR.md");
        std::string line;
        bool haveTitle = false;
        while (std::getline(md, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (!haveTitle && startsWith(line, "# ")) {
                std::string t = line.substr(2);
                const size_t colon = t.find(':');
                if (colon != std::string::npos) t = t.substr(0, colon);
                v.name = t;
                haveTitle = true;
            } else if (haveTitle && !line.empty() && line[0] != '#' && line[0] != '|') {
                v.summary = line;
                break;
            }
        }
        // Keep the state of vehicles that were already loaded (origin, group, ticks).
        for (const VehicleInfo& old : vehicles_)
            if (old.id == v.id) { v.origin = old.origin; v.groupId = old.groupId; }
        found.push_back(std::move(v));
    }
    std::sort(found.begin(), found.end(), [](const VehicleInfo& a, const VehicleInfo& b) { return a.name < b.name; });
    vehicles_ = std::move(found);
    vehicleSel_ = std::clamp(vehicleSel_, 0, std::max(0, (int)vehicles_.size() - 1));
}

int App::findVehicle(const std::string& id) const {
    const std::string l = lower(id);
    for (int i = 0; i < (int)vehicles_.size(); ++i)
        if (lower(vehicles_[i].id) == l || lower(vehicles_[i].name) == l) return i;
    for (int i = 0; i < (int)vehicles_.size(); ++i)
        if (contains(lower(vehicles_[i].name), l.c_str())) return i;
    return -1;
}

bool App::loadVehicle(int vi) {
    if (vi < 0 || vi >= (int)vehicles_.size()) return false;
    VehicleInfo& v = vehicles_[vi];
    if (v.loaded) return v.error.empty();
    v.loaded = true;
    const std::string path = !v.fullObj.empty() ? v.fullObj : v.armourObj;
    auto f = loadObjCached(path);
    if (!f->error.empty()) { v.error = f->error; return false; }

    // parts.csv: object,category,label
    std::map<std::string, std::pair<std::string, std::string>> meta;
    std::ifstream csv(fs::path(path).parent_path() / "parts.csv");
    std::string line;
    bool first = true;
    while (std::getline(csv, line)) {
        if (first && line.size() >= 3 && (unsigned char)line[0] == 0xEF) line = line.substr(3); // UTF-8 BOM
        const std::vector<std::string> c = csvSplit(line);
        if (first) { first = false; if (!c.empty() && lower(c[0]) == "object") continue; }
        if (c.size() >= 2 && !c[0].empty()) meta[c[0]] = {c[1], c.size() >= 3 ? c[2] : std::string()};
    }

    v.parts.clear();
    for (const MeshObject& o : f->objects) {
        VehiclePartInfo p;
        p.object = o.name;
        auto it = meta.find(o.name);
        p.category = it != meta.end() && !it->second.first.empty() ? it->second.first : guessCategory(o.name);
        p.category = kCategories[categoryIndex(p.category)];
        p.label = it != meta.end() && !it->second.second.empty() ? it->second.second : prettyLabel(o.name);
        p.material = db_.find(o.material) >= 0 ? o.material : "RHA Steel";
        const int mi = db_.find(p.material);
        p.massKg = o.mesh.volume * (mi >= 0 ? db_[mi].density : 7850.0);
        p.center = o.center;
        p.size = o.mesh.bmax - o.mesh.bmin;
        v.parts.push_back(std::move(p));
    }
    // Category order, file order within a category (the importer gives later objects priority).
    std::stable_sort(v.parts.begin(), v.parts.end(), [](const VehiclePartInfo& a, const VehiclePartInfo& b) {
        return categoryIndex(a.category) < categoryIndex(b.category);
    });
    return true;
}

// ---------------------------------------------------------------------------
// Spawning
// ---------------------------------------------------------------------------
void App::spawnVehicle(int vi, bool armourOnly) {
    if (!loadVehicle(vi)) { toast("Could not load vehicle: " + (vi >= 0 && vi < (int)vehicles_.size() ? vehicles_[vi].error : std::string("?"))); return; }
    const VehicleInfo& v = vehicles_[vi];
    std::vector<int> idx;
    for (int i = 0; i < (int)v.parts.size(); ++i)
        if (!armourOnly || isArmourCategory(v.parts[i].category)) idx.push_back(i);
    spawnVehicleParts(vi, idx, armourOnly ? "armour" : "full vehicle");
}

void App::spawnVehicleParts(int vi, const std::vector<int>& idx, const std::string& what) {
    if (state_ != WorldState::Edit) stopSimulation();
    if (!loadVehicle(vi) || idx.empty()) return;
    VehicleInfo& v = vehicles_[vi];
    const std::string path = !v.fullObj.empty() ? v.fullObj : v.armourObj;
    const bool wasEmpty = scene_.parts.empty();
    const bool standalone = vehiclePlace_ == 1;

    Vec3 offset = v.origin;
    if (standalone) {
        // Put the bottom centre of the spawned set at the (snapped) view centre on the ground.
        Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
        for (int i : idx) {
            lo = vmin(lo, v.parts[i].center - v.parts[i].size * 0.5f);
            hi = vmax(hi, v.parts[i].center + v.parts[i].size * 0.5f);
        }
        Vec3 at = fromRender({cam_.target.x, 0.f, cam_.target.z});
        if (snap_) { at.x = std::round(at.x / snapSize_) * snapSize_; at.z = std::round(at.z / snapSize_) * snapSize_; }
        const float ground = scene_.autoGround ? 0.f : scene_.groundY;
        offset = Vec3(at.x - 0.5f * (lo.x + hi.x), ground - lo.y, at.z - 0.5f * (lo.z + hi.z));
    }

    int gid = -1;
    if (!standalone && vehicleJoin_ && scene_.findGroup(v.groupId)) gid = v.groupId;
    else if (idx.size() > 1 || !standalone) {
        Group g;
        g.id = scene_.nextGroupId++;
        g.name = standalone ? v.name + " - " + what : v.name;
        g.welded = true;
        g.sleepUntilHit = vehicleSleep_;
        scene_.groups.push_back(g);
        gid = g.id;
        if (!standalone) v.groupId = gid;
    }

    clearSelection();
    double mass = 0;
    for (int i : idx) {
        const VehiclePartInfo& vp = v.parts[i];
        Part p;
        p.name = vp.label;
        p.shape = ShapeKind::Mesh;
        p.meshPath = path;
        p.meshObject = vp.object;
        p.material = vp.material;
        p.position = vp.center + offset;
        p.size = {1, 1, 1};
        p.groupId = gid;
        p.sleepUntilHit = vehicleSleep_;
        selection_.push_back(addPart(p, false));
        mass += vp.massKg;
    }
    activeGroup_ = gid;
    if (wasEmpty) { updateRenderScale(true); fitView(); }
    else updateRenderScale(false);
    markDirty();
    toast("Spawned " + v.name + ": " + what + " (" + std::to_string(idx.size()) + " part" + (idx.size() == 1 ? "" : "s") +
          ", " + fmtMass(mass) + ")" + (standalone ? " at the view centre" : ""));
}

// "maus" | "maus/armour" | "t34:Turret armour" | "t34:UFP_102mm_54deg,Gun_Breech"
bool App::spawnFromSpec(const std::string& spec) {
    if (!vehiclesScanned_) scanVehicles();
    std::string id = spec, rest;
    const size_t colon = spec.find(':');
    if (colon != std::string::npos) { id = spec.substr(0, colon); rest = spec.substr(colon + 1); }
    bool armour = false;
    if (id.size() > 7 && lower(id.substr(id.size() - 7)) == "/armour") { armour = true; id = id.substr(0, id.size() - 7); }
    const int vi = findVehicle(id);
    if (vi < 0 || !loadVehicle(vi)) { toast("No vehicle '" + id + "' under assets/tanks"); return false; }
    vehicleSel_ = vi;
    if (rest.empty()) { spawnVehicle(vi, armour); return true; }
    const VehicleInfo& v = vehicles_[vi];
    std::vector<int> idx;
    for (int i = 0; i < (int)v.parts.size(); ++i) // category by name or prefix ("turret" -> "Turret armour")
        if (startsWith(lower(v.parts[i].category), lower(rest).c_str())) idx.push_back(i);
    if (idx.empty()) {
        std::stringstream ss(rest);
        std::string name;
        while (std::getline(ss, name, ','))
            for (int i = 0; i < (int)v.parts.size(); ++i)
                if (v.parts[i].object == name) idx.push_back(i);
    }
    if (idx.empty()) { toast("Nothing in " + v.name + " matches '" + rest + "'"); return false; }
    spawnVehicleParts(vi, idx, rest);
    return true;
}

// ---------------------------------------------------------------------------
// UI
// ---------------------------------------------------------------------------
void App::drawVehicleMenu() {
    if (!vehiclesScanned_) scanVehicles();
    for (int i = 0; i < (int)vehicles_.size(); ++i) {
        ImGui::PushID(i);
        if (ImGui::BeginMenu(vehicles_[i].name.c_str())) {
            if (ImGui::MenuItem("Full vehicle")) spawnVehicle(i, false);
            if (ImGui::MenuItem("Armour only")) spawnVehicle(i, true);
            if (ImGui::MenuItem("Individual parts...")) { vehicleSel_ = i; showVehicles_ = true; }
            ImGui::EndMenu();
        }
        ImGui::PopID();
    }
    if (vehicles_.empty()) ImGui::TextDisabled("No models under assets/tanks/");
    if (ImGui::MenuItem("Vehicle parts library...")) showVehicles_ = true;
}

void App::drawVehicleLibrary() {
    if (!vehiclesScanned_) scanVehicles();
    {
        const ImGuiViewport* vp = ImGui::GetMainViewport();
        ImGui::SetNextWindowPos(ImVec2(vp->WorkPos.x + vp->WorkSize.x * 0.30f, vp->WorkPos.y + 3.f * ImGui::GetFrameHeightWithSpacing() + 8.f),
                                ImGuiCond_FirstUseEver);
    }
    ImGui::SetNextWindowSize(ImVec2(560 * dpi_, 640 * dpi_), ImGuiCond_FirstUseEver);
    if (!ImGui::Begin("Vehicle parts library", &showVehicles_)) { ImGui::End(); return; }
    const bool editing = state_ == WorldState::Edit;

    if (vehicles_.empty()) {
        ImGui::TextWrapped("No vehicle models found. Each folder under assets/tanks/ with an OBJ becomes a vehicle.");
        if (ImGui::Button("Rescan")) scanVehicles();
        ImGui::End();
        return;
    }
    vehicleSel_ = std::clamp(vehicleSel_, 0, (int)vehicles_.size() - 1);
    ImGui::SetNextItemWidth(-90 * dpi_);
    if (ImGui::BeginCombo("##vehicle", vehicles_[vehicleSel_].name.c_str())) {
        for (int i = 0; i < (int)vehicles_.size(); ++i)
            if (ImGui::Selectable(vehicles_[i].name.c_str(), i == vehicleSel_)) vehicleSel_ = i;
        ImGui::EndCombo();
    }
    ImGui::SameLine();
    if (ImGui::Button("Rescan")) { for (VehicleInfo& v : vehicles_) v.loaded = false; scanVehicles(); }
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("Re-read assets/tanks/ (picks up new or rebuilt models)");

    const int vi = vehicleSel_;
    if (!loadVehicle(vi)) {
        ImGui::TextColored(ImVec4(1, 0.4f, 0.4f, 1), "Load failed: %s", vehicles_[vi].error.c_str());
        ImGui::End();
        return;
    }
    VehicleInfo& v = vehicles_[vi];
    if (!v.summary.empty()) {
        ImGui::PushStyleColor(ImGuiCol_Text, ImGui::GetStyleColorVec4(ImGuiCol_TextDisabled));
        ImGui::TextWrapped("%s", v.summary.c_str());
        ImGui::PopStyleColor();
    }
    double total = 0, armour = 0;
    for (const VehiclePartInfo& p : v.parts) { total += p.massKg; if (isArmourCategory(p.category)) armour += p.massKg; }
    ImGui::Text("%d parts, %s (armour %s)", (int)v.parts.size(), fmtMass(total).c_str(), fmtMass(armour).c_str());

    ImGui::BeginDisabled(!editing);
    if (ImGui::Button("Spawn full vehicle")) spawnVehicle(vi, false);
    ImGui::SameLine();
    if (ImGui::Button("Spawn armour only")) spawnVehicle(vi, true);

    // Rounds this vehicle fires (projectile presets tagged with its name)
    {
        const auto names = projectilePresetNames();
        // "(t34" also matches folder variants such as t34_wt
        std::string tag = "(" + lower(v.id.substr(0, v.id.find('_')));
        bool any = false;
        for (int i = 0; i < (int)names.size(); ++i) {
            if (!contains(lower(names[i]), tag.c_str())) continue;
            if (!any) { ImGui::SameLine(); ImGui::TextDisabled("|"); ImGui::SameLine(); }
            if (!any && ImGui::Button("Its rounds...")) ImGui::OpenPopup("rounds");
            any = true;
        }
        if (ImGui::BeginPopup("rounds")) {
            for (int i = 0; i < (int)names.size(); ++i)
                if (contains(lower(names[i]), tag.c_str()) && ImGui::MenuItem(names[i].c_str())) {
                    scene_.projectile = makeProjectilePreset(i);
                    scene_.hasProjectile = true;
                    markDirty();
                    toast("Projectile: " + names[i]);
                }
            ImGui::EndPopup();
        }
    }

    ImGui::SeparatorText("Placement");
    ImGui::RadioButton("Assemble in the vehicle frame", &vehiclePlace_, 0);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Each part keeps its place on the vehicle, so spawning the hull, then the turret,\n"
                          "then the gun rebuilds the tank piece by piece.");
    ImGui::SameLine();
    ImGui::RadioButton("Standalone at view centre", &vehiclePlace_, 1);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Drops the part(s) on the ground at the centre of the view, e.g. a single\n"
                          "mantlet or glacis plate to shoot at.");
    if (vehiclePlace_ == 0) {
        inputLength3("Vehicle origin", &v.origin);
        ImGui::SameLine();
        if (ImGui::SmallButton("View centre")) {
            Vec3 at = fromRender({cam_.target.x, 0.f, cam_.target.z});
            if (snap_) { at.x = std::round(at.x / snapSize_) * snapSize_; at.z = std::round(at.z / snapSize_) * snapSize_; }
            v.origin = Vec3(at.x, 0.f, at.z);
        }
        ImGui::Checkbox("Join the vehicle's group (touching parts bond together)", &vehicleJoin_);
    }
    ImGui::Checkbox("Rigid until hit", &vehicleSleep_);
    ImGui::SameLine();
    ImGui::TextDisabled("(?)");
    if (ImGui::BeginItemTooltip()) {
        ImGui::TextUnformatted("Spawned parts skip computation until something touches them (fast for big tanks).");
        ImGui::EndTooltip();
    }

    ImGui::SeparatorText("Parts");
    ImGui::SetNextItemWidth(200 * dpi_);
    ImGui::InputTextWithHint("##filter", "Filter (e.g. turret, 200, wheel)", vehicleFilter_, sizeof vehicleFilter_);
    int ticked = 0;
    for (const VehiclePartInfo& p : v.parts) ticked += p.checked;
    ImGui::SameLine();
    ImGui::BeginDisabled(ticked == 0);
    char lbl[64];
    std::snprintf(lbl, sizeof lbl, "Spawn ticked (%d)", ticked);
    if (ImGui::Button(lbl)) {
        std::vector<int> idx;
        for (int i = 0; i < (int)v.parts.size(); ++i) if (v.parts[i].checked) idx.push_back(i);
        spawnVehicleParts(vi, idx, std::to_string(idx.size()) + " ticked parts");
    }
    ImGui::SameLine();
    if (ImGui::Button("Clear ticks")) for (VehiclePartInfo& p : v.parts) p.checked = false;
    ImGui::EndDisabled();

    const std::string filter = lower(vehicleFilter_);
    auto matches = [&](const VehiclePartInfo& p) {
        return filter.empty() || contains(lower(p.label), filter.c_str()) || contains(lower(p.object), filter.c_str()) ||
               contains(lower(p.material), filter.c_str());
    };

    ImGui::BeginChild("##parts", ImVec2(0, 0), ImGuiChildFlags_Borders);
    for (int c = 0; c < kCategoryCount; ++c) {
        std::vector<int> idx;
        double m = 0;
        for (int i = 0; i < (int)v.parts.size(); ++i)
            if (v.parts[i].category == kCategories[c] && matches(v.parts[i])) { idx.push_back(i); m += v.parts[i].massKg; }
        if (idx.empty()) continue;
        ImGui::PushID(c);
        char head[128];
        std::snprintf(head, sizeof head, "%s  (%d, %s)###cat", kCategories[c], (int)idx.size(), fmtMass(m).c_str());
        const bool open = ImGui::TreeNodeEx(head, ImGuiTreeNodeFlags_DefaultOpen | ImGuiTreeNodeFlags_AllowOverlap);
        ImGui::SameLine(ImGui::GetContentRegionMax().x - 150 * dpi_);
        if (ImGui::SmallButton("Tick all")) {
            bool all = true;
            for (int i : idx) all = all && v.parts[i].checked;
            for (int i : idx) v.parts[i].checked = !all;
        }
        ImGui::SameLine();
        if (ImGui::SmallButton("Spawn all")) spawnVehicleParts(vi, idx, kCategories[c]);
        if (open) {
            if (ImGui::BeginTable("##t", 4, ImGuiTableFlags_RowBg | ImGuiTableFlags_SizingStretchProp)) {
                ImGui::TableSetupColumn("##tick", ImGuiTableColumnFlags_WidthFixed);
                ImGui::TableSetupColumn("Part", ImGuiTableColumnFlags_WidthStretch, 3.f);
                ImGui::TableSetupColumn("Material", ImGuiTableColumnFlags_WidthStretch, 1.6f);
                ImGui::TableSetupColumn("##spawn", ImGuiTableColumnFlags_WidthFixed);
                for (int i : idx) {
                    VehiclePartInfo& p = v.parts[i];
                    ImGui::PushID(i);
                    ImGui::TableNextRow();
                    ImGui::TableNextColumn();
                    ImGui::Checkbox("##k", &p.checked);
                    ImGui::TableNextColumn();
                    ImGui::AlignTextToFramePadding();
                    ImGui::TextUnformatted(p.label.c_str());
                    if (ImGui::IsItemHovered())
                        ImGui::SetTooltip("%s\n%s, %s\nbounding box %.0f x %.0f x %.0f mm\nat (%.3f, %.3f, %.3f) m in the vehicle frame",
                                          p.object.c_str(), p.material.c_str(), fmtMass(p.massKg).c_str(), p.size.x * 1e3,
                                          p.size.y * 1e3, p.size.z * 1e3, p.center.x, p.center.y, p.center.z);
                    ImGui::TableNextColumn();
                    ImGui::TextDisabled("%s, %s", p.material.c_str(), fmtMass(p.massKg).c_str());
                    ImGui::TableNextColumn();
                    if (ImGui::SmallButton("Spawn")) spawnVehicleParts(vi, {i}, p.label);
                    ImGui::PopID();
                }
                ImGui::EndTable();
            }
            ImGui::TreePop();
        }
        ImGui::PopID();
    }
    ImGui::EndChild();
    ImGui::EndDisabled();
    ImGui::End();
}
