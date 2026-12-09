#pragma once
#include "Materials.h"
#include "MathUtil.h"
#include "SimSettings.h"
#include <string>
#include <vector>

namespace ap {

// ---------------------------------------------------------------------------
// Units
// ---------------------------------------------------------------------------
enum class LengthUnit : int { Meter, Centimeter, Millimeter, Micrometer, Nanometer, Angstrom, Inch, Foot, Count };
double unitToMeters(LengthUnit u);
const char* unitSuffix(LengthUnit u);
std::string formatLength(double meters);   // auto-scaled human readable ("12.5 mm", "3.2 nm")

// ---------------------------------------------------------------------------
// Parts
// ---------------------------------------------------------------------------
// Local shape conventions (size = full extents):
//  Box      size = (x, y, z)
//  Cylinder size.x = diameter, size.z = length (axis +Z)
//  Sphere   size.x = diameter
//  Tube     size.x = outer diameter, size.y = inner diameter, size.z = length
//  Cone     size.x = base diameter, size.z = length (apex at +Z)
//  Wedge    size = (x, y, z); height rises from 0 at -Z to full at +Z
//  Mesh     size = scale factors applied to the imported mesh
enum class ShapeKind : int { Box = 0, Cylinder, Sphere, Tube, Cone, Wedge, Mesh, Count };
const char* shapeName(ShapeKind k);

enum class AnchorKind : int { None = 0, Edges, Base, Rigid, Count };
const char* anchorName(AnchorKind k);

enum class PartRole : int {
    Solid = 0,  // adds material
    Section,    // re-assigns material / lattice of earlier solids inside its volume (clipped to them)
    Void,       // removes material of earlier solids inside its volume
    Count
};
const char* roleName(PartRole r);

struct Part {
    std::string name = "Part";
    PartRole role = PartRole::Solid;
    ShapeKind shape = ShapeKind::Box;
    std::string material = "RHA Steel";
    Vec3 position{0, 0, 0};          // m, world centre
    Vec3 size{0.3f, 0.3f, 0.1f};     // m (see conventions above)
    Vec3 rotationDeg{0, 0, 0};       // pitch (X), yaw (Y), roll (Z)
    LatticeKind lattice = LatticeKind::Auto;
    std::string customBasis = "0 0 0; 0.5 0.5 0.5";
    Vec3 customCell{1, 1, 1};
    AnchorKind anchor = AnchorKind::None;
    bool welded = true;              // bonds to touching welded parts
    bool loose = false;              // unbonded particles (powder, pre-formed jet)
    float initialTemp = kRoomTemp;   // K
    Vec3 initialVelocity{0, 0, 0};   // m/s
    std::string meshPath, meshObject;
    bool visible = true;             // editor only
    bool locked = false;             // editor only
    int groupId = -1;                // owning group (-1 = none)
    bool sleepUntilHit = false;      // rigid and skipped by the solver until something touches it
    // Section of the shape: only material inside this local-space box is built.
    // Splitting an object produces sections that tile the original seamlessly.
    bool clipped = false;
    Vec3 clipMin{-1e9f, -1e9f, -1e9f}, clipMax{1e9f, 1e9f, 1e9f};
};

// A group composes several parts into one object: members bond to each other
// (when welded) and not to other objects, move together in the editor, and
// share the "rigid until hit" and vehicle-drive settings.
struct Group {
    int id = 0;
    std::string name = "Group";
    bool welded = true;              // members bonded together as one solid
    bool sleepUntilHit = false;
    bool driven = false;             // vehicle: traction toward driveVelocity, limited by tyre friction
    Vec3 driveVelocity{0, 0, 0};     // m/s
    float tractionCoefficient = 0.8f;
    bool expanded = true;            // outliner UI
};

Vec3 shapeHalfExtents(const Part& p);             // local AABB half extents (ignores clipping)
void shapeLocalBounds(const Part& p, Vec3& lo, Vec3& hi); // local AABB after clipping
bool insideShape(const Part& p, const Vec3& local, float eps = 0.f); // includes the clip box
// Splits a part into about `count` sections by recursive bisection of its local
// bounds along the longest axis; sections with no material are dropped (so a
// sphere yields fewer than a box). Each section is a copy of the part with a clip box.
std::vector<Part> splitPart(const Part& p, int count);
double shapeVolume(const Part& p);                // m^3
Mat3 partRotation(const Part& p);

// ---------------------------------------------------------------------------
// Projectiles (built in a local frame: +Z forward, nose at +length/2)
// ---------------------------------------------------------------------------
enum class ProjectileKind : int {
    LongRod = 0,   // APFSDS penetrator: rod + nose + tail fins (sabot already discarded)
    APCBC,         // full-calibre shot: body + pointed nose + AP cap
    CoredShot,     // APCR / AP bullet: hard core inside a lighter full-calibre body
    HEShell,       // steel casing with explosive filler, impact fuse
    Sphere,
    Cylinder,
    ShapedChargeJet, // pre-formed stretching jet, loose particles with velocity gradient
    Count
};
const char* projectileKindName(ProjectileKind k);

struct ProjectileDef {
    std::string name = "Custom";
    std::string source;              // where the numbers came from
    ProjectileKind kind = ProjectileKind::LongRod;
    std::string material = "Tungsten Heavy Alloy";  // penetrator / core / casing
    std::string secondaryMaterial = "RHA Steel";    // fins / AP cap / carrier body
    std::string fillerMaterial = "TNT (explosive)"; // HE filler
    float diameter = 0.025f;         // m (outer)
    float length = 0.68f;            // m (overall)
    float noseLength = 0.06f;        // m
    float coreDiameter = 0.06f;      // CoredShot
    float coreLength = 0.2f;
    float capLength = 0.03f;         // APCBC cap (tip region of the nose)
    float wallThickness = 0.015f;    // HE casing wall
    int finCount = 6;
    float finSpan = 0.065f;          // tip-to-tip
    float finChord = 0.08f;
    float finThickness = 0.003f;
    float velocity = 1670.f;         // m/s (jet: tip velocity)
    float tailVelocity = 2000.f;     // jet tail velocity
    float referenceMass = 0.f;       // kg; > 0 scales inert particle masses to match
    float fuseDelay = 0.f;           // s after first contact (HE)
    float azimuthDeg = 0.f, elevationDeg = 0.f; // flight direction (0,0 = +Z)
    float yawDeg = 0.f;              // body misalignment (angle of attack)
    Vec3 aimOffset{0, 0, 0};         // m in the plane normal to flight (x = right, y = up)
    float initialTemp = kRoomTemp;
};

std::vector<Part> projectileParts(const ProjectileDef& d); // in the projectile frame
Vec3 shotDirection(const ProjectileDef& d);
Mat3 shotFrame(const ProjectileDef& d);                    // columns: right, up, dir

// ---------------------------------------------------------------------------
// Electrical components. Each has two terminal boxes (world space); particles
// inside a terminal are tied to that terminal's node of the circuit.
// ---------------------------------------------------------------------------
enum class ElectricKind : int { VoltageSource = 0, CurrentSource, CapacitorBank, Count };
const char* electricKindName(ElectricKind k);

struct ElectricComponent {
    std::string name = "Source";
    ElectricKind kind = ElectricKind::VoltageSource;
    bool enabled = true;
    Vec3 posA{-0.1f, 0, 0}, sizeA{0.02f, 0.02f, 0.02f}; // + terminal
    Vec3 posB{0.1f, 0, 0}, sizeB{0.02f, 0.02f, 0.02f};  // - terminal
    float voltage = 1000.f;          // V (source EMF, or capacitor initial voltage)
    float current = 1000.f;          // A (current source)
    float capacitance = 0.01f;       // F
    float internalResistance = 0.001f; // ohm
    float inductance = 0.f;          // H, series inductance of the external circuit (limits dI/dt)
    float switchOnTime = 0.f;        // s
    float switchOffTime = 1e9f;      // s
};

struct ElectricSettings {
    bool enabled = false;
    bool arcs = true;                // dielectric breakdown across gaps (3 MV/m in air)
    bool magneticForces = true;      // J x B (Lorentz) body forces
    float airBreakdownField = 3e6f;  // V/m
    Vec3 externalField{0, 0, 0};     // T, uniform applied magnetic field
};

struct AirSettings {
    bool enabled = false;
    float pressure = 101325.f;       // Pa, ambient
    float temperature = 293.15f;     // K, ambient
    float cellSize = 0.f;            // m (0 = automatic, ~2x the particle spacing)
    float padding = 0.5f;            // m of air around the scene bounds (scaled down for small scenes)
};

// ---------------------------------------------------------------------------
// Scene
// ---------------------------------------------------------------------------
struct Scene {
    std::string name = "Untitled";
    std::vector<Part> parts;
    std::vector<Group> groups;
    int nextGroupId = 1;
    const Group* findGroup(int id) const {
        for (const Group& g : groups) if (g.id == id) return &g;
        return nullptr;
    }
    Group* findGroup(int id) {
        for (Group& g : groups) if (g.id == id) return &g;
        return nullptr;
    }
    bool hasProjectile = true;
    ProjectileDef projectile;
    std::vector<ElectricComponent> electrics;
    ElectricSettings electric;
    AirSettings air;
    bool autoGround = true;          // ground plane just under the lowest part
    float groundY = 0.f;
    bool cropEnabled = false;        // only build particles inside this box (focus region)
    Vec3 cropCenter{0, 0, 0}, cropSize{1, 1, 1};
    bool clampCropBoundary = true;   // fix particles on the crop boundary (cut-out stays supported)
    SimSettings settings;
    LengthUnit unit = LengthUnit::Millimeter;
};

// ---------------------------------------------------------------------------
// Reactive armour building blocks (dimensions, sources and assumptions: README,
// "Reactive armour (ERA and NERA)"). Parts are returned in the assembly's local
// frame: plates in the local XY plane, long side along local Y, the outer (threat)
// face toward local -Z and the hull side toward +Z. Part::groupId holds the index of
// the sub-assembly (0 = first element, ...) that should become one welded group.
// ---------------------------------------------------------------------------
enum class ReactiveArmourKind : int {
    Kontakt1Element = 0, // 4S20: 2.3 mm steel / 5.4 mm plastic RDX / 2.3 mm steel, 252 x 130 mm
    Kontakt1Box,         // steel container (3 mm walls) holding two 4S20 elements
    Kontakt5Module,      // 15 mm high-hardness steel lid on a 4S22 element, in a 4 mm steel box
    NeraSandwich,        // 5 mm RHA / 6 mm rubber / 5 mm RHA, 250 x 150 mm (non-energetic)
    Count
};
const char* reactiveArmourName(ReactiveArmourKind k);
std::vector<Part> reactiveArmourParts(ReactiveArmourKind k);
// nx x ny copies of an assembly in its local XY plane with `gap` between them (sub-assembly indices renumbered).
std::vector<Part> reactiveArmourArray(ReactiveArmourKind k, int nx, int ny, float gap);
// Places local parts at `center` with the assembly rotation `rotationDeg`. separateGroups: one welded group per
// sub-assembly (elements and box are separate bodies); otherwise one welded group named `name` for all of them.
// Returns the indices of the new parts in scene.parts.
std::vector<int> placeReactiveArmour(Scene& scene, const std::vector<Part>& local, const Vec3& center,
                                     const Vec3& rotationDeg, bool separateGroups, const std::string& name);

// Presets
std::vector<std::string> scenePresetNames();
Scene makeScenePreset(int index);
std::vector<std::string> projectilePresetNames();
ProjectileDef makeProjectilePreset(int index);

// File I/O (also stores custom materials)
bool saveScene(const std::string& path, const Scene& scene, const MaterialDB& db, std::string& error);
bool loadScene(const std::string& path, Scene& scene, MaterialDB& db, std::string& error);

} // namespace ap
