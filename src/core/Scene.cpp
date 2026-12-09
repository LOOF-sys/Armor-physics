#include "Scene.h"
#include "Lattice.h"
#include "Mesh.h"
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

namespace ap {

// ---------------------------------------------------------------------------
// Units
// ---------------------------------------------------------------------------
double unitToMeters(LengthUnit u) {
    switch (u) {
    case LengthUnit::Meter: return 1.0;
    case LengthUnit::Centimeter: return 1e-2;
    case LengthUnit::Millimeter: return 1e-3;
    case LengthUnit::Micrometer: return 1e-6;
    case LengthUnit::Nanometer: return 1e-9;
    case LengthUnit::Angstrom: return 1e-10;
    case LengthUnit::Inch: return 0.0254;
    case LengthUnit::Foot: return 0.3048;
    default: return 1.0;
    }
}

const char* unitSuffix(LengthUnit u) {
    switch (u) {
    case LengthUnit::Meter: return "m";
    case LengthUnit::Centimeter: return "cm";
    case LengthUnit::Millimeter: return "mm";
    case LengthUnit::Micrometer: return "um";
    case LengthUnit::Nanometer: return "nm";
    case LengthUnit::Angstrom: return "A";
    case LengthUnit::Inch: return "in";
    case LengthUnit::Foot: return "ft";
    default: return "?";
    }
}

std::string formatLength(double m) {
    char buf[64];
    const double a = std::fabs(m);
    if (a >= 1.0) std::snprintf(buf, sizeof buf, "%.3g m", m);
    else if (a >= 1e-3) std::snprintf(buf, sizeof buf, "%.3g mm", m * 1e3);
    else if (a >= 1e-6) std::snprintf(buf, sizeof buf, "%.3g um", m * 1e6);
    else if (a >= 1e-9) std::snprintf(buf, sizeof buf, "%.3g nm", m * 1e9);
    else std::snprintf(buf, sizeof buf, "%.3g A", m * 1e10);
    return buf;
}

// ---------------------------------------------------------------------------
// Shapes
// ---------------------------------------------------------------------------
const char* shapeName(ShapeKind k) {
    static const char* n[] = {"Box", "Cylinder", "Sphere", "Tube", "Cone", "Wedge", "Mesh"};
    return (int)k >= 0 && k < ShapeKind::Count ? n[(int)k] : "?";
}
const char* anchorName(AnchorKind k) {
    static const char* n[] = {"Free", "Clamp edges", "Fix base", "Rigid (immovable)"};
    return (int)k >= 0 && k < AnchorKind::Count ? n[(int)k] : "?";
}
const char* roleName(PartRole r) {
    static const char* n[] = {"Solid", "Section (material region)", "Void (cut-out)"};
    return (int)r >= 0 && r < PartRole::Count ? n[(int)r] : "?";
}

Mat3 partRotation(const Part& p) { return Mat3::fromEulerDeg(p.rotationDeg); }

Vec3 shapeHalfExtents(const Part& p) {
    const Vec3& s = p.size;
    switch (p.shape) {
    case ShapeKind::Box:
    case ShapeKind::Wedge: return s * 0.5f;
    case ShapeKind::Cylinder:
    case ShapeKind::Tube:
    case ShapeKind::Cone: return {s.x * 0.5f, s.x * 0.5f, s.z * 0.5f};
    case ShapeKind::Sphere: return {s.x * 0.5f, s.x * 0.5f, s.x * 0.5f};
    case ShapeKind::Mesh: {
        auto f = loadObjCached(p.meshPath);
        if (const MeshObject* o = findMeshObject(*f, p.meshObject)) {
            const Vec3 he = vmax(vabs(o->mesh.bmin), vabs(o->mesh.bmax));
            return vabs(vmul(he, s));
        }
        return {0, 0, 0};
    }
    default: return s * 0.5f;
    }
}

void shapeLocalBounds(const Part& p, Vec3& lo, Vec3& hi) {
    const Vec3 he = shapeHalfExtents(p);
    lo = -he;
    hi = he;
    if (p.shape == ShapeKind::Mesh) {
        auto f = loadObjCached(p.meshPath);
        if (const MeshObject* o = findMeshObject(*f, p.meshObject)) {
            const Vec3 a = vmul(o->mesh.bmin, p.size), b = vmul(o->mesh.bmax, p.size);
            lo = vmin(a, b);
            hi = vmax(a, b);
        }
    }
    if (p.clipped) {
        lo = vmax(lo, p.clipMin);
        hi = vmin(hi, p.clipMax);
    }
}

std::vector<Part> splitPart(const Part& p, int count) {
    struct Box { Vec3 lo, hi; };
    Vec3 lo, hi;
    shapeLocalBounds(p, lo, hi);
    count = std::clamp(count, 1, 1 << 16);
    // Max-heap on the longest edge: always bisect the biggest section, oldest first,
    // so power-of-two counts give equal sections.
    struct Item { float len; int order; Box b; };
    auto cmp = [](const Item& a, const Item& b) { return a.len != b.len ? a.len < b.len : a.order > b.order; };
    auto longest = [](const Box& b) { const Vec3 e = b.hi - b.lo; return std::max({e.x, e.y, e.z}); };
    std::vector<Item> heap{{longest({lo, hi}), 0, {lo, hi}}};
    int order = 1;
    while ((int)heap.size() < count) {
        std::pop_heap(heap.begin(), heap.end(), cmp);
        const Box b = heap.back().b;
        heap.pop_back();
        const Vec3 e = b.hi - b.lo;
        const int axis = (e.x >= e.y && e.x >= e.z) ? 0 : (e.y >= e.z ? 1 : 2);
        const float mid = 0.5f * (b.lo[axis] + b.hi[axis]);
        Box a = b, c = b;
        a.hi[axis] = mid;
        c.lo[axis] = mid;
        heap.push_back({longest(a), order++, a});
        std::push_heap(heap.begin(), heap.end(), cmp);
        heap.push_back({longest(c), order++, c});
        std::push_heap(heap.begin(), heap.end(), cmp);
    }
    std::vector<Box> boxes;
    std::sort(heap.begin(), heap.end(), [](const Item& a, const Item& b) { return a.order < b.order; });
    for (const Item& it : heap) boxes.push_back(it.b);
    std::vector<Part> out;
    int idx = 0;
    for (const Box& b : boxes) {
        Part q = p;
        q.clipped = true;
        q.clipMin = b.lo;
        q.clipMax = b.hi;
        bool any = false;
        if (p.shape == ShapeKind::Mesh) any = true; // mesh sections are kept; empty ones simply build no particles
        const int S = 6;
        for (int k = 0; k < S && !any; ++k)
            for (int j = 0; j < S && !any; ++j)
                for (int i = 0; i < S && !any; ++i) {
                    const Vec3 t((i + 0.5f) / S, (j + 0.5f) / S, (k + 0.5f) / S);
                    const Vec3 x = b.lo + vmul(b.hi - b.lo, t);
                    if (insideShape(q, x)) any = true;
                }
        if (!any) continue;
        q.name = p.name + " #" + std::to_string(++idx);
        out.push_back(q);
    }
    return out;
}

bool insideShape(const Part& p, const Vec3& q, float eps) {
    const Vec3& s = p.size;
    if (p.clipped && (q.x < p.clipMin.x - eps || q.y < p.clipMin.y - eps || q.z < p.clipMin.z - eps ||
                      q.x > p.clipMax.x + eps || q.y > p.clipMax.y + eps || q.z > p.clipMax.z + eps))
        return false;
    switch (p.shape) {
    case ShapeKind::Box:
        return std::fabs(q.x) <= s.x * 0.5f + eps && std::fabs(q.y) <= s.y * 0.5f + eps && std::fabs(q.z) <= s.z * 0.5f + eps;
    case ShapeKind::Wedge:
        return std::fabs(q.x) <= s.x * 0.5f + eps && std::fabs(q.y) <= s.y * 0.5f + eps && std::fabs(q.z) <= s.z * 0.5f + eps &&
               (q.y + s.y * 0.5f) / std::max(1e-12f, s.y) <= (q.z + s.z * 0.5f) / std::max(1e-12f, s.z) + eps / std::max(1e-12f, s.z);
    case ShapeKind::Cylinder: {
        const float r = s.x * 0.5f + eps;
        return q.x * q.x + q.y * q.y <= r * r && std::fabs(q.z) <= s.z * 0.5f + eps;
    }
    case ShapeKind::Tube: {
        const float ro = s.x * 0.5f + eps, ri = std::max(0.f, s.y * 0.5f - eps);
        const float r2 = q.x * q.x + q.y * q.y;
        return r2 <= ro * ro && r2 >= ri * ri && std::fabs(q.z) <= s.z * 0.5f + eps;
    }
    case ShapeKind::Sphere: {
        const float r = s.x * 0.5f + eps;
        return dot(q, q) <= r * r;
    }
    case ShapeKind::Cone: {
        if (std::fabs(q.z) > s.z * 0.5f + eps) return false;
        const float t = clampf((s.z * 0.5f - q.z) / std::max(1e-12f, s.z), 0.f, 1.f); // 1 at base, 0 at apex
        const float r = s.x * 0.5f * t + eps;
        return q.x * q.x + q.y * q.y <= r * r;
    }
    default: return false; // meshes are filled by the scanline voxelizer
    }
}

double shapeVolume(const Part& p) {
    if (p.clipped) {
        Vec3 lo, hi;
        shapeLocalBounds(p, lo, hi);
        const Vec3 e = hi - lo;
        if (e.x <= 0 || e.y <= 0 || e.z <= 0) return 0;
        const double boxVol = double(e.x) * e.y * e.z;
        if (p.shape == ShapeKind::Mesh) {
            Part whole = p;
            whole.clipped = false;
            Vec3 wl, wh;
            shapeLocalBounds(whole, wl, wh);
            const Vec3 we = wh - wl;
            const double wv = double(we.x) * we.y * we.z;
            return wv > 0 ? shapeVolume(whole) * boxVol / wv : 0;
        }
        const int S = 20;
        int inside = 0;
        for (int k = 0; k < S; ++k)
            for (int j = 0; j < S; ++j)
                for (int i = 0; i < S; ++i)
                    if (insideShape(p, lo + vmul(e, Vec3((i + 0.5f) / S, (j + 0.5f) / S, (k + 0.5f) / S)))) ++inside;
        return boxVol * inside / double(S * S * S);
    }
    const double sx = p.size.x, sy = p.size.y, sz = p.size.z;
    switch (p.shape) {
    case ShapeKind::Box: return sx * sy * sz;
    case ShapeKind::Wedge: return 0.5 * sx * sy * sz;
    case ShapeKind::Cylinder: return kPi * 0.25 * sx * sx * sz;
    case ShapeKind::Tube: return kPi * 0.25 * (sx * sx - sy * sy) * sz;
    case ShapeKind::Sphere: return kPi / 6.0 * sx * sx * sx;
    case ShapeKind::Cone: return kPi / 12.0 * sx * sx * sz;
    case ShapeKind::Mesh: {
        auto f = loadObjCached(p.meshPath);
        if (const MeshObject* o = findMeshObject(*f, p.meshObject)) return o->mesh.volume * std::fabs(sx * sy * sz);
        return 0;
    }
    default: return 0;
    }
}

// ---------------------------------------------------------------------------
// Projectiles
// ---------------------------------------------------------------------------
const char* projectileKindName(ProjectileKind k) {
    static const char* n[] = {"Long rod (APFSDS)", "APCBC full-calibre shot", "Cored shot (APCR / AP bullet)",
                              "HE shell", "Sphere", "Cylinder (flat nose)", "Shaped-charge jet"};
    return (int)k >= 0 && k < ProjectileKind::Count ? n[(int)k] : "?";
}

Vec3 shotDirection(const ProjectileDef& d) {
    const float az = degToRad(d.azimuthDeg), el = degToRad(d.elevationDeg);
    return normalize({std::sin(az) * std::cos(el), std::sin(el), std::cos(az) * std::cos(el)});
}

Mat3 shotFrame(const ProjectileDef& d) { return frameFromForward(shotDirection(d)); }

namespace {
Part cyl(const std::string& name, const std::string& mat, float d, float len, float zc) {
    Part p; p.name = name; p.shape = ShapeKind::Cylinder; p.material = mat;
    p.size = {d, d, len}; p.position = {0, 0, zc};
    return p;
}
Part cone(const std::string& name, const std::string& mat, float d, float len, float zc) {
    Part p; p.name = name; p.shape = ShapeKind::Cone; p.material = mat;
    p.size = {d, d, len}; p.position = {0, 0, zc};
    return p;
}
} // namespace

std::vector<Part> projectileParts(const ProjectileDef& d) {
    std::vector<Part> parts;
    const float L = std::max(1e-12f, d.length), D = std::max(1e-12f, d.diameter);
    const float nose = clampf(d.noseLength, 0.f, L * 0.9f);
    const float bodyLen = L - nose;
    const float zTail = -L * 0.5f;
    switch (d.kind) {
    case ProjectileKind::LongRod: {
        parts.push_back(cyl("Rod", d.material, D, bodyLen, zTail + bodyLen * 0.5f));
        if (nose > 0) parts.push_back(cone("Nose", d.material, D, nose, L * 0.5f - nose * 0.5f));
        const float rIn = D * 0.4f, rOut = std::max(d.finSpan * 0.5f, D * 0.5f);
        for (int f = 0; f < d.finCount && rOut > rIn; ++f) {
            Part fin; fin.name = "Fin " + std::to_string(f + 1); fin.shape = ShapeKind::Box;
            fin.material = d.secondaryMaterial;
            const float span = rOut - rIn;
            fin.size = {std::max(1e-12f, d.finThickness), span, std::min(d.finChord, bodyLen)};
            const float ang = 360.f * f / d.finCount;
            const Mat3 R = Mat3::rotZ(degToRad(ang));
            fin.position = R * Vec3(0, rIn + span * 0.5f, zTail + fin.size.z * 0.5f);
            fin.rotationDeg = {0, 0, ang};
            parts.push_back(fin);
        }
        break;
    }
    case ProjectileKind::APCBC: {
        parts.push_back(cyl("Body", d.material, D, bodyLen, zTail + bodyLen * 0.5f));
        if (nose > 0) {
            parts.push_back(cone("Nose", d.material, D, nose, L * 0.5f - nose * 0.5f));
            const float cap = clampf(d.capLength, 0.f, nose);
            if (cap > 0) // AP cap: the tip of the nose cone in a tougher steel
                parts.push_back(cone("AP cap", d.secondaryMaterial, D * cap / nose, cap, L * 0.5f - cap * 0.5f));
        }
        break;
    }
    case ProjectileKind::CoredShot: {
        parts.push_back(cyl("Body", d.secondaryMaterial, D, bodyLen, zTail + bodyLen * 0.5f));
        if (nose > 0) parts.push_back(cone("Nose", d.secondaryMaterial, D, nose, L * 0.5f - nose * 0.5f));
        const float cd = std::min(d.coreDiameter, D * 0.95f);
        const float cl = std::min(d.coreLength, L * 0.95f);
        const float coreNose = std::min(cd, cl * 0.4f);
        const float coreFront = L * 0.5f - nose * 0.35f;  // core tip sits inside the nose
        const float coreBody = cl - coreNose;
        parts.push_back(cyl("Core", d.material, cd, coreBody, coreFront - coreNose - coreBody * 0.5f));
        parts.push_back(cone("Core tip", d.material, cd, coreNose, coreFront - coreNose * 0.5f));
        break;
    }
    case ProjectileKind::HEShell: {
        parts.push_back(cyl("Casing", d.material, D, bodyLen, zTail + bodyLen * 0.5f));
        if (nose > 0) parts.push_back(cone("Ogive", d.material, D, nose, L * 0.5f - nose * 0.5f));
        const float w = clampf(d.wallThickness, 0.f, D * 0.45f);
        const float fd = D - 2.f * w, fl = bodyLen + nose * 0.4f - 2.f * w;
        if (fd > 0 && fl > 0) {
            Part f = cyl("Filler", d.fillerMaterial, fd, fl, zTail + w + fl * 0.5f);
            parts.push_back(f);
        }
        break;
    }
    case ProjectileKind::Sphere: {
        Part p; p.name = "Sphere"; p.shape = ShapeKind::Sphere; p.material = d.material; p.size = {D, D, D};
        parts.push_back(p);
        break;
    }
    case ProjectileKind::Cylinder:
        parts.push_back(cyl("Cylinder", d.material, D, L, 0));
        break;
    case ProjectileKind::ShapedChargeJet: {
        Part p = cyl("Jet", d.material, D, L, 0);
        p.loose = true;
        parts.push_back(p);
        break;
    }
    default: break;
    }
    for (Part& p : parts) { p.initialTemp = d.initialTemp; p.welded = true; }
    return parts;
}

// ---------------------------------------------------------------------------
// Reactive armour building blocks. Dimensions (README, "Reactive armour"):
//  - 4S20 (Kontakt-1): 252 x 130 mm, 260 g plastic RDX (85 % hexogen) 5.4 mm thick between 2.3 mm steel
//    sheets, 10 mm overall (Wikipedia "Kontakt-1", citing btvt.info / Tankograd). Two per steel container
//    of ~314 x 148 mm with 3 mm walls (Tankograd); block 5.3-5.7 kg.
//  - 4S22 (Kontakt-5): 280 g explosive (TNT eq. 330 g) on the same 252 x 130 mm footprint -> 5.8 mm at
//    1.47 g/cc; under a 15 mm high-hardness steel lid ("15-16 mm" plates: national-armour.blogspot.com;
//    Wikipedia: "significantly thicker steel upper side"). The 2.3 mm envelope and 4 mm box are estimates.
//  - NERA: illustrative 5 / 6 / 5 mm RHA / rubber / RHA bulging sandwich [estimate].
// ---------------------------------------------------------------------------
const char* reactiveArmourName(ReactiveArmourKind k) {
    static const char* n[] = {"Kontakt-1 element (4S20)", "Kontakt-1 container (2 x 4S20)",
                              "Kontakt-5 module (15 mm lid + 4S22)", "NERA sandwich (RHA / rubber / RHA)"};
    return (int)k >= 0 && k < ReactiveArmourKind::Count ? n[(int)k] : "?";
}

namespace {
constexpr const char* kEraExplosive = "ERA explosive (plastic RDX, PVV-5A-class)";
Part eraPlate(const std::string& name, const char* mat, Vec3 size, float z, int sub, Vec3 xy = {0, 0, 0}) {
    Part p; p.name = name; p.material = mat; p.size = size; p.position = {xy.x, xy.y, z};
    p.anchor = AnchorKind::None; p.welded = true; p.groupId = sub;
    return p;
}
// A 4S20 / 4S22-style element: steel / explosive / steel, centred on z0.
void eraElement(std::vector<Part>& out, const std::string& label, float charge, float z0, int sub) {
    const float t = 0.0023f, W = 0.130f, L = 0.252f;
    out.push_back(eraPlate(label + ": front plate 2.3 mm", "Mild Steel", {W, L, t}, z0 - 0.5f * charge - 0.5f * t, sub));
    char nm[64];
    std::snprintf(nm, sizeof nm, ": explosive %.1f mm", charge * 1e3f);
    out.push_back(eraPlate(label + nm, kEraExplosive, {W, L, charge}, z0, sub));
    out.push_back(eraPlate(label + ": rear plate 2.3 mm", "Mild Steel", {W, L, t}, z0 + 0.5f * charge + 0.5f * t, sub));
}
// Open box: lid at zLid (thickness tl), base at zBase (thickness tb), four side walls of thickness w between them.
void eraBox(std::vector<Part>& out, const std::string& label, float X, float Y, float zLidOuter, float tl, float zBaseOuter,
            float tb, float w, int sub, const char* lidMat, bool lid) {
    if (lid) out.push_back(eraPlate(label + ": lid", lidMat, {X, Y, tl}, zLidOuter + 0.5f * tl, sub));
    out.push_back(eraPlate(label + ": base", "Mild Steel", {X, Y, tb}, zBaseOuter - 0.5f * tb, sub));
    const float z0 = zLidOuter + tl, z1 = zBaseOuter - tb, h = z1 - z0, zc = 0.5f * (z0 + z1);
    out.push_back(eraPlate(label + ": side wall", "Mild Steel", {w, Y, h}, zc, sub, {-0.5f * X + 0.5f * w, 0, 0}));
    out.push_back(eraPlate(label + ": side wall", "Mild Steel", {w, Y, h}, zc, sub, {0.5f * X - 0.5f * w, 0, 0}));
    out.push_back(eraPlate(label + ": end wall", "Mild Steel", {X - 2 * w, w, h}, zc, sub, {0, -0.5f * Y + 0.5f * w, 0}));
    out.push_back(eraPlate(label + ": end wall", "Mild Steel", {X - 2 * w, w, h}, zc, sub, {0, 0.5f * Y - 0.5f * w, 0}));
}
} // namespace

std::vector<Part> reactiveArmourParts(ReactiveArmourKind k) {
    std::vector<Part> v;
    switch (k) {
    case ReactiveArmourKind::Kontakt1Element:
        eraElement(v, "4S20 element", 0.0054f, 0.f, 0);
        break;
    case ReactiveArmourKind::Kontakt1Box: {
        // 34 mm deep: lid 3 | gap 2 | element 10 | gap 4 | element 10 | gap 2 | base 3. The real elements sit
        // ~9 deg apart (national-armour.blogspot.com); modelled parallel.
        eraBox(v, "Kontakt-1 container", 0.148f, 0.314f, -0.017f, 0.003f, 0.017f, 0.003f, 0.003f, 0, "Mild Steel", true);
        eraElement(v, "4S20 element A", 0.0054f, -0.007f, 1);
        eraElement(v, "4S20 element B", 0.0054f, 0.007f, 2);
        break;
    }
    case ReactiveArmourKind::Kontakt5Module: {
        // lid 15 | 4S22 (2.3 + 5.8 + 2.3) | gap 2 | base 4 = 31.4 mm. The heavy lid rests on the element and is
        // welded to it (one flyer); the box (base + walls) is a separate body.
        const float z0 = -0.0157f;
        Part lid = eraPlate("Kontakt-5 module: heavy lid 15 mm HHS", "High-Hardness Steel", {0.150f, 0.280f, 0.015f},
                            z0 + 0.0075f, 0);
        v.push_back(lid);
        eraElement(v, "4S22 element", 0.0058f, z0 + 0.015f + 0.0023f + 0.0029f, 0);
        eraBox(v, "Kontakt-5 box", 0.150f, 0.280f, z0 + 0.015f, 0.f, 0.0157f, 0.004f, 0.004f, 1, "Mild Steel", false);
        break;
    }
    case ReactiveArmourKind::NeraSandwich:
        v.push_back(eraPlate("NERA sandwich: front plate 5 mm RHA", "RHA Steel", {0.150f, 0.250f, 0.005f}, -0.0055f, 0));
        v.push_back(eraPlate("NERA sandwich: rubber 6 mm", "Rubber (NERA interlayer)", {0.150f, 0.250f, 0.006f}, 0.f, 0));
        v.push_back(eraPlate("NERA sandwich: rear plate 5 mm RHA", "RHA Steel", {0.150f, 0.250f, 0.005f}, 0.0055f, 0));
        break;
    default: break;
    }
    return v;
}

std::vector<Part> reactiveArmourArray(ReactiveArmourKind k, int nx, int ny, float gap) {
    const std::vector<Part> unit = reactiveArmourParts(k);
    Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
    int subs = 1;
    for (const Part& p : unit) {
        lo = vmin(lo, p.position - p.size * 0.5f);
        hi = vmax(hi, p.position + p.size * 0.5f);
        subs = std::max(subs, p.groupId + 1);
    }
    const float px = hi.x - lo.x + gap, py = hi.y - lo.y + gap;
    std::vector<Part> v;
    for (int j = 0; j < std::max(1, ny); ++j)
        for (int i = 0; i < std::max(1, nx); ++i) {
            const int u = j * std::max(1, nx) + i;
            for (Part p : unit) {
                p.position.x += (i - 0.5f * (nx - 1)) * px;
                p.position.y += (j - 0.5f * (ny - 1)) * py;
                p.groupId += u * subs;
                p.name = "[" + std::to_string(u + 1) + "] " + p.name;
                v.push_back(p);
            }
        }
    return v;
}

std::vector<int> placeReactiveArmour(Scene& scene, const std::vector<Part>& local, const Vec3& center,
                                     const Vec3& rotationDeg, bool separateGroups, const std::string& name) {
    const Mat3 R = Mat3::fromEulerDeg(rotationDeg);
    std::map<int, int> groupOf;
    std::vector<int> added;
    for (Part p : local) {
        const int sub = separateGroups ? p.groupId : 0;
        auto it = groupOf.find(sub);
        if (it == groupOf.end()) {
            Group g;
            g.id = scene.nextGroupId++;
            if (separateGroups) {
                const size_t c = p.name.find(": ");
                g.name = c != std::string::npos ? p.name.substr(0, c) : name;
            } else {
                g.name = name;
            }
            g.welded = true;
            scene.groups.push_back(g);
            it = groupOf.emplace(sub, g.id).first;
        }
        p.groupId = it->second;
        p.position = center + R * p.position;
        p.rotationDeg = rotationDeg;
        scene.parts.push_back(p);
        added.push_back((int)scene.parts.size() - 1);
    }
    return added;
}

// ---------------------------------------------------------------------------
// Presets
// ---------------------------------------------------------------------------
namespace {

struct ProjPreset { const char* name; ProjectileDef (*make)(); };

ProjectileDef rod(const char* name, const char* mat, const char* fin, float d, float L, float v, int fins,
                  float span, float chord, float thick, const char* src) {
    ProjectileDef p; p.name = name; p.kind = ProjectileKind::LongRod; p.material = mat; p.secondaryMaterial = fin;
    p.diameter = d; p.length = L; p.noseLength = 2.5f * d; p.velocity = v; p.finCount = fins; p.finSpan = span;
    p.finChord = chord; p.finThickness = thick; p.source = src;
    return p;
}

const ProjPreset kProjectiles[] = {
    {"120 mm APFSDS - tungsten (DM53-class)", [] {
         return rod("120 mm APFSDS - tungsten (DM53-class)", "Tungsten Heavy Alloy", "RHA Steel", 0.025f, 0.68f, 1670.f,
                    6, 0.065f, 0.08f, 0.003f, "Generic L/55-era tungsten long rod; approximate public figures (L/D ~27).");
     }},
    {"120 mm APFSDS - DU (M829A2-class)", [] {
         return rod("120 mm APFSDS - DU (M829A2-class)", "Depleted Uranium", "Aluminium 7039", 0.024f, 0.65f, 1680.f,
                    6, 0.07f, 0.09f, 0.004f, "Generic DU long rod; approximate public figures.");
     }},
    {"125 mm APFSDS (3BM42-class)", [] {
         return rod("125 mm APFSDS (3BM42-class)", "Tungsten Heavy Alloy", "RHA Steel", 0.023f, 0.57f, 1700.f, 5,
                    0.06f, 0.07f, 0.003f, "Generic 125 mm tungsten long rod; approximate public figures.");
     }},
    {"105 mm APFSDS (M833-class)", [] {
         return rod("105 mm APFSDS (M833-class)", "Depleted Uranium", "Aluminium 7039", 0.024f, 0.49f, 1500.f, 6,
                    0.065f, 0.07f, 0.004f, "Generic 105 mm DU long rod; approximate public figures.");
     }},
    {"30 mm APFSDS (autocannon)", [] {
         return rod("30 mm APFSDS (autocannon)", "Tungsten Heavy Alloy", "Aluminium 7039", 0.012f, 0.12f, 1400.f, 4,
                    0.03f, 0.025f, 0.0015f, "Generic 30 mm sub-calibre round; approximate.");
     }},
    {"120 mm T14E3 APCBC (T34)", [] {
         ProjectileDef p; p.name = "120 mm T14E3 APCBC (T34)"; p.kind = ProjectileKind::APCBC;
         p.material = "High-Hardness Steel"; p.secondaryMaterial = "RHA Steel";
         p.diameter = 0.12f; p.length = 0.42f; p.noseLength = 0.14f; p.capLength = 0.05f;
         p.velocity = 960.f; p.referenceMass = 22.6f;
         p.source = "War Thunder T34 (120 mm T53): 283 mm pen @10 m; 960 m/s, 22.6 kg. Historical: 50 lb shot at "
                    "3,150 ft/s (Wikipedia, T34 heavy tank).";
         return p;
     }},
    {"120 mm T17E1 APCR (T34)", [] {
         ProjectileDef p; p.name = "120 mm T17E1 APCR (T34)"; p.kind = ProjectileKind::CoredShot;
         p.material = "Tungsten Carbide (WC-Co)"; p.secondaryMaterial = "Aluminium 6061-T6";
         p.diameter = 0.12f; p.length = 0.38f; p.noseLength = 0.10f; p.coreDiameter = 0.06f; p.coreLength = 0.20f;
         p.velocity = 1082.f; p.referenceMass = 16.3f;
         p.source = "War Thunder T34: 306 mm pen @10 m; 1,082 m/s, 16.3 kg. Core geometry estimated.";
         return p;
     }},
    {"120 mm M73 HE (T34)", [] {
         ProjectileDef p; p.name = "120 mm M73 HE (T34)"; p.kind = ProjectileKind::HEShell;
         p.material = "Mild Steel"; p.fillerMaterial = "TNT (explosive)";
         p.diameter = 0.12f; p.length = 0.50f; p.noseLength = 0.16f; p.wallThickness = 0.018f;
         p.velocity = 944.f; p.referenceMass = 22.5f; p.fuseDelay = 0.f;
         p.source = "War Thunder T34: 31 mm pen @10 m; 944 m/s, 22.5 kg. Filler volume estimated from geometry.";
         return p;
     }},
    {"12.7 mm M2 AP (T34 M2HB)", [] {
         ProjectileDef p; p.name = "12.7 mm M2 AP (T34 M2HB)"; p.kind = ProjectileKind::CoredShot;
         p.material = "High-Hardness Steel"; p.secondaryMaterial = "Copper (OFHC)";
         p.diameter = 0.0127f; p.length = 0.058f; p.noseLength = 0.02f; p.coreDiameter = 0.0109f; p.coreLength = 0.03f;
         p.velocity = 887.f; p.referenceMass = 0.0459f;
         p.source = "M2 AP: 45.9 g at 887 m/s. War Thunder T34 M2HB belt: 31 mm pen @10 m.";
         return p;
     }},
    // Maus (Pz.Kpfw. VIII) ammunition: assets/tanks/maus/ARMOR.md has the sources and conflicts.
    {"12.8 cm PzGr 43 APCBC (Maus)", [] {
         ProjectileDef p; p.name = "12.8 cm PzGr 43 APCBC (Maus)"; p.kind = ProjectileKind::APCBC;
         p.material = "High-Hardness Steel"; p.secondaryMaterial = "RHA Steel";
         p.diameter = 0.128f; p.length = 0.43f; p.noseLength = 0.17f; p.capLength = 0.06f;
         p.velocity = 920.f; p.referenceMass = 28.3f;
         p.source = "12.8 cm KwK 44 L/55: 28.3 kg at 920 m/s (War Thunder 940 m/s; 272 mm pen @10 m, 0 deg). Historical "
                    "pen. at 30 deg: 223 mm @100 m, 200 mm @1000 m. 496.5 mm overall with windshield (not modelled); "
                    "0.55 kg burster not modelled.";
         return p;
     }},
    {"12.8 cm Sprgr L/5,0 HE (Maus)", [] {
         ProjectileDef p; p.name = "12.8 cm Sprgr L/5,0 HE (Maus)"; p.kind = ProjectileKind::HEShell;
         p.material = "Mild Steel"; p.fillerMaterial = "TNT (explosive)";
         p.diameter = 0.128f; p.length = 0.60f; p.noseLength = 0.20f; p.wallThickness = 0.022f;
         p.velocity = 750.f; p.referenceMass = 28.0f; p.fuseDelay = 0.f;
         p.source = "28.0 kg at 750 m/s, 623 mm with fuze, 3.6 kg filler (wall thickness from the filler volume).";
         return p;
     }},
    {"7.5 cm PzGr 39 APCBC (Maus coaxial)", [] {
         ProjectileDef p; p.name = "7.5 cm PzGr 39 APCBC (Maus coaxial)"; p.kind = ProjectileKind::APCBC;
         p.material = "High-Hardness Steel"; p.secondaryMaterial = "RHA Steel";
         p.diameter = 0.075f; p.length = 0.22f; p.noseLength = 0.07f; p.capLength = 0.02f;
         p.velocity = 440.f; p.referenceMass = 6.8f;
         p.source = "7.5 cm KwK 44 L/36.5 (75x243R): 6.8 kg, 244.5 mm overall. Muzzle velocity not found in sources; "
                    "~440 m/s estimated from the barrel length.";
         return p;
     }},
    {"7.5 cm Sprgr 34 HE (Maus coaxial)", [] {
         ProjectileDef p; p.name = "7.5 cm Sprgr 34 HE (Maus coaxial)"; p.kind = ProjectileKind::HEShell;
         p.material = "Mild Steel"; p.fillerMaterial = "TNT (explosive)";
         p.diameter = 0.075f; p.length = 0.32f; p.noseLength = 0.10f; p.wallThickness = 0.011f;
         p.velocity = 420.f; p.referenceMass = 5.74f; p.fuseDelay = 0.f;
         p.source = "5.74 kg, 343 mm with fuze, 725 g amatol (modelled as TNT); 420 m/s as used by War Thunder.";
         return p;
     }},
    {"88 mm APCBC (KwK 43-class)", [] {
         ProjectileDef p; p.name = "88 mm APCBC (KwK 43-class)"; p.kind = ProjectileKind::APCBC;
         p.material = "High-Hardness Steel"; p.secondaryMaterial = "RHA Steel";
         p.diameter = 0.088f; p.length = 0.36f; p.noseLength = 0.12f; p.capLength = 0.03f;
         p.velocity = 1000.f; p.referenceMass = 10.2f;
         p.source = "Pzgr. 39/43-class: ~10.2 kg at ~1000 m/s.";
         return p;
     }},
    {"Shaped-charge jet (copper, 120 mm HEAT-class)", [] {
         ProjectileDef p; p.name = "Shaped-charge jet (copper, 120 mm HEAT-class)"; p.kind = ProjectileKind::ShapedChargeJet;
         p.material = "Copper (OFHC)"; p.diameter = 0.008f; p.length = 0.40f; p.velocity = 8000.f; p.tailVelocity = 2000.f;
         p.source = "Pre-formed particulated jet, linear velocity gradient (formation not simulated).";
         return p;
     }},
    {"20 mm steel sphere @ 2 km/s", [] {
         ProjectileDef p; p.name = "20 mm steel sphere @ 2 km/s"; p.kind = ProjectileKind::Sphere;
         p.material = "High-Hardness Steel"; p.diameter = 0.02f; p.length = 0.02f; p.velocity = 2000.f;
         return p;
     }},
    {"Space debris: 10 mm aluminium sphere @ 7 km/s", [] {
         ProjectileDef p; p.name = "Space debris: 10 mm aluminium sphere @ 7 km/s"; p.kind = ProjectileKind::Sphere;
         p.material = "Aluminium 6061-T6"; p.diameter = 0.01f; p.length = 0.01f; p.velocity = 7000.f;
         return p;
     }},
    {"Nano tungsten rod (2 x 8 nm) @ 1650 m/s", [] {
         ProjectileDef p = rod("Nano tungsten rod (2 x 8 nm) @ 1650 m/s", "Tungsten (pure)", "Tungsten (pure)", 2e-9f,
                               8e-9f, 1650.f, 0, 0, 0, 0, "Atomic-scale test projectile.");
         p.noseLength = 1e-9f;
         return p;
     }},
    {"Nano diamond cluster @ 25 km/s (sub-atomic)", [] {
         ProjectileDef p; p.name = "Nano diamond cluster @ 25 km/s (sub-atomic)"; p.kind = ProjectileKind::Sphere;
         p.material = "Diamond"; p.diameter = 0.32e-9f; p.length = 0.32e-9f; p.velocity = 25000.f;
         return p;
     }},
};

ProjectileDef projectileByName(const char* name) {
    for (const ProjPreset& p : kProjectiles)
        if (std::string(p.name) == name) return p.make();
    return kProjectiles[0].make();
}

Part box(const char* name, const char* mat, Vec3 pos, Vec3 size, AnchorKind anchor = AnchorKind::Edges) {
    Part p; p.name = name; p.material = mat; p.position = pos; p.size = size; p.anchor = anchor;
    return p;
}

struct ScenePreset { const char* name; Scene (*make)(); };

const ScenePreset kScenes[] = {
    {"APFSDS (DM53-class) vs 300 mm RHA block", [] {
         Scene s; s.name = "APFSDS vs RHA block";
         s.parts.push_back(box("RHA block 300 mm", "RHA Steel", {0, 0.125f, 0}, {0.25f, 0.25f, 0.30f}));
         s.projectile = projectileByName("120 mm APFSDS - tungsten (DM53-class)");
         return s;
     }},
    {"T34: T14E3 APCBC vs 102 mm plate @ 54 deg", [] {
         Scene s; s.name = "T14E3 vs 102 mm glacis";
         Part p = box("Glacis 102 mm @ 54 deg", "RHA Steel", {0, 0.35f, 0}, {0.42f, 0.42f, 0.102f});
         p.rotationDeg = {54, 0, 0};
         s.parts.push_back(p);
         s.projectile = projectileByName("120 mm T14E3 APCBC (T34)");
         s.projectile.aimOffset = {0, 0, 0};
         return s;
     }},
    {"T34: T17E1 APCR vs 203 mm cast turret face", [] {
         Scene s; s.name = "T17E1 vs 203 mm cast";
         s.parts.push_back(box("Turret face 203 mm (cast)", "Cast Armour Steel", {0, 0.22f, 0}, {0.42f, 0.42f, 0.203f}));
         s.projectile = projectileByName("120 mm T17E1 APCR (T34)");
         return s;
     }},
    {"Sloped RHA 100 mm @ 60 deg vs APFSDS", [] {
         Scene s; s.name = "Sloped RHA";
         Part p = box("RHA 100 mm @ 60 deg", "RHA Steel", {0, 0.35f, 0}, {0.30f, 0.50f, 0.10f});
         p.rotationDeg = {60, 0, 0};
         s.parts.push_back(p);
         s.projectile = projectileByName("120 mm APFSDS - tungsten (DM53-class)");
         return s;
     }},
    {"Composite armour (HHA / alumina / RHA) vs DU APFSDS", [] {
         Scene s; s.name = "Composite armour";
         s.parts.push_back(box("HHA front 25 mm", "High-Hardness Steel", {0, 0.15f, -0.0775f}, {0.3f, 0.3f, 0.025f}));
         s.parts.push_back(box("Alumina 80 mm", "Alumina Ceramic", {0, 0.15f, -0.025f}, {0.3f, 0.3f, 0.08f}));
         s.parts.push_back(box("RHA back 50 mm", "RHA Steel", {0, 0.15f, 0.04f}, {0.3f, 0.3f, 0.05f}));
         s.projectile = projectileByName("120 mm APFSDS - DU (M829A2-class)");
         return s;
     }},
    {"Spaced armour (2 x 40 mm RHA) vs 30 mm APFSDS", [] {
         Scene s; s.name = "Spaced armour";
         Part a = box("Front plate 40 mm", "RHA Steel", {0, 0.1f, -0.1f}, {0.2f, 0.2f, 0.04f}); a.welded = false;
         Part b = box("Rear plate 40 mm", "RHA Steel", {0, 0.1f, 0.1f}, {0.2f, 0.2f, 0.04f}); b.welded = false;
         s.parts.push_back(a); s.parts.push_back(b);
         s.projectile = projectileByName("30 mm APFSDS (autocannon)");
         return s;
     }},
    {"Reinforced concrete wall vs 120 mm M73 HE", [] {
         Scene s; s.name = "Reinforced concrete vs HE";
         s.parts.push_back(box("Concrete wall 400 mm", "Concrete (C40)", {0, 0.4f, 0}, {0.8f, 0.8f, 0.4f}, AnchorKind::Base));
         for (int face = 0; face < 2; ++face)
             for (int i = 0; i < 5; ++i) {
                 const float z = face == 0 ? -0.14f : 0.14f;
                 const float o = -0.3f + 0.15f * i;
                 Part h; h.name = "Rebar H"; h.shape = ShapeKind::Cylinder; h.material = "Mild Steel";
                 h.size = {0.02f, 0.02f, 0.78f}; h.position = {0, 0.4f + o, z}; h.rotationDeg = {0, 90, 0};
                 Part v = h; v.name = "Rebar V"; v.position = {o, 0.4f, z + (face == 0 ? 0.022f : -0.022f)}; v.rotationDeg = {90, 0, 0};
                 s.parts.push_back(h); s.parts.push_back(v);
             }
         s.projectile = projectileByName("120 mm M73 HE (T34)");
         return s;
     }},
    {"SiC tile on aluminium vs 12.7 mm AP", [] {
         Scene s; s.name = "Ceramic tile";
         s.parts.push_back(box("SiC tile 20 mm", "Silicon Carbide", {0, 0.05f, -0.0125f}, {0.1f, 0.1f, 0.02f}));
         s.parts.push_back(box("Al 7039 backing 25 mm", "Aluminium 7039", {0, 0.05f, 0.01f}, {0.1f, 0.1f, 0.025f}));
         s.projectile = projectileByName("12.7 mm M2 AP (T34 M2HB)");
         return s;
     }},
    {"Tungsten sheet 1 in x 3 ft x 3 ft vs T14E3", [] {
         Scene s; s.name = "Tungsten sheet"; s.unit = LengthUnit::Inch;
         s.parts.push_back(box("Tungsten sheet 1in x 3ft x 3ft", "Tungsten (pure)", {0, 0.4572f, 0},
                               {0.9144f, 0.9144f, 0.0254f}, AnchorKind::Base));
         s.projectile = projectileByName("120 mm T14E3 APCBC (T34)");
         return s;
     }},
    {"Structure: concrete slab on 4 columns (gravity)", [] {
         Scene s; s.name = "Slab on columns"; s.unit = LengthUnit::Meter;
         s.hasProjectile = false;
         s.settings.mode = TestMode::Structure;
         for (int i = 0; i < 4; ++i) {
             const float x = (i & 1) ? 1.7f : -1.7f, z = (i & 2) ? 1.7f : -1.7f;
             s.parts.push_back(box("Column", "Concrete (C40)", {x, 1.5f, z}, {0.3f, 3.0f, 0.3f}, AnchorKind::Base));
         }
         s.parts.push_back(box("Slab 250 mm", "Concrete (C40)", {0, 3.125f, 0}, {4.0f, 0.25f, 4.0f}, AnchorKind::None));
         return s;
     }},
    {"Electric: exploding copper wire (capacitor bank)", [] {
         Scene s; s.name = "Exploding wire"; s.hasProjectile = false;
         s.settings.mode = TestMode::Structure; s.settings.gravity = false;
         Part w; w.name = "Copper wire 1 mm"; w.shape = ShapeKind::Cylinder; w.material = "Copper (OFHC)";
         w.size = {0.001f, 0.001f, 0.06f}; w.position = {0, 0.02f, 0}; w.rotationDeg = {0, 90, 0};
         s.parts.push_back(w);
         s.parts.push_back(box("Electrode +", "Copper (OFHC)", {-0.033f, 0.02f, 0}, {0.006f, 0.006f, 0.006f}, AnchorKind::Rigid));
         s.parts.push_back(box("Electrode -", "Copper (OFHC)", {0.033f, 0.02f, 0}, {0.006f, 0.006f, 0.006f}, AnchorKind::Rigid));
         ElectricComponent c; c.name = "Capacitor bank 100 uF @ 10 kV"; c.kind = ElectricKind::CapacitorBank;
         c.capacitance = 100e-6f; c.voltage = 10000.f; c.internalResistance = 0.02f; c.inductance = 100e-9f;
         c.posA = {-0.034f, 0.02f, 0}; c.sizeA = {0.004f, 0.006f, 0.006f};
         c.posB = {0.034f, 0.02f, 0}; c.sizeB = {0.004f, 0.006f, 0.006f};
         s.electrics.push_back(c);
         s.electric.enabled = true;
         return s;
     }},
    {"Electric: railgun (copper rails, aluminium armature)", [] {
         Scene s; s.name = "Railgun"; s.hasProjectile = false;
         s.settings.mode = TestMode::Structure; s.settings.gravity = false;
         s.parts.push_back(box("Rail +", "Copper (OFHC)", {-0.02f, 0.05f, 0}, {0.012f, 0.02f, 0.5f}, AnchorKind::Rigid));
         s.parts.push_back(box("Rail -", "Copper (OFHC)", {0.02f, 0.05f, 0}, {0.012f, 0.02f, 0.5f}, AnchorKind::Rigid));
         Part a = box("Armature", "Aluminium 6061-T6", {0, 0.05f, -0.2f}, {0.028f, 0.018f, 0.012f}, AnchorKind::None);
         a.welded = false;
         s.parts.push_back(a);
         ElectricComponent c; c.name = "Capacitor bank 1 mF @ 5 kV"; c.kind = ElectricKind::CapacitorBank;
         c.capacitance = 1e-3f; c.voltage = 5000.f; c.internalResistance = 0.005f; c.inductance = 1e-6f;
         c.posA = {-0.02f, 0.05f, -0.245f}; c.sizeA = {0.014f, 0.022f, 0.01f};
         c.posB = {0.02f, 0.05f, -0.245f}; c.sizeB = {0.014f, 0.022f, 0.01f};
         s.electrics.push_back(c);
         s.electric.enabled = true;
         // The rails are separate (not welded) so the armature is the only current path.
         s.parts[0].welded = false; s.parts[1].welded = false;
         return s;
     }},
    {"Nanoscale: tungsten nanorod vs copper slab (atomic)", [] {
         Scene s; s.name = "Atomic impact"; s.unit = LengthUnit::Nanometer;
         s.settings.level = kAtomicLevel;
         s.settings.gravity = false;
         s.parts.push_back(box("Copper slab", "Copper (OFHC)", {0, 0, 0}, {10e-9f, 10e-9f, 5e-9f}));
         s.projectile = projectileByName("Nano tungsten rod (2 x 8 nm) @ 1650 m/s");
         s.autoGround = false; s.settings.groundPlane = false;
         return s;
     }},
    {"Sub-atomic: diamond nanocluster impact (electron force field)", [] {
         Scene s; s.name = "Sub-atomic impact"; s.unit = LengthUnit::Angstrom;
         s.settings.level = kSubAtomicLevel;
         s.settings.gravity = false;
         s.parts.push_back(box("Diamond slab", "Diamond", {0, 0, 0}, {0.7e-9f, 0.7e-9f, 0.4e-9f}));
         s.projectile = projectileByName("Nano diamond cluster @ 25 km/s (sub-atomic)");
         s.autoGround = false; s.settings.groundPlane = false;
         return s;
     }},
    {"Empty scene", [] {
         Scene s; s.name = "Untitled"; s.hasProjectile = true;
         s.projectile = projectileByName("120 mm APFSDS - tungsten (DM53-class)");
         return s;
     }},
    // (appended after "Empty scene" so earlier preset numbers stay stable for scripts)
    {"Maus: T34's T14E3 APCBC vs 200 mm upper front @ 55 deg", [] {
         Scene s; s.name = "T14E3 vs Maus glacis";
         Part p = box("Maus upper front 200 mm @ 55 deg", "RHA Steel", {0, 0.45f, 0}, {0.6f, 0.6f, 0.2f});
         p.rotationDeg = {55, 0, 0};
         s.parts.push_back(p);
         s.projectile = projectileByName("120 mm T14E3 APCBC (T34)");
         return s;
     }},
    {"Maus: 12.8 cm PzGr 43 vs T34 102 mm glacis @ 54 deg", [] {
         Scene s; s.name = "PzGr 43 vs T34 glacis";
         Part p = box("T34 glacis 102 mm @ 54 deg", "RHA Steel", {0, 0.35f, 0}, {0.45f, 0.45f, 0.102f});
         p.rotationDeg = {54, 0, 0};
         s.parts.push_back(p);
         s.projectile = projectileByName("12.8 cm PzGr 43 APCBC (Maus)");
         return s;
     }},
    // ---- Reactive armour (README, "Reactive armour (ERA and NERA)"). The base armour is an RHA witness block
    // square to the shot (the usual ERA test arrangement); the ERA sits at high obliquity with an air gap. ----
    {"Reactive armour: Kontakt-1 vs shaped-charge jet", [] {
         Scene s; s.name = "Kontakt-1 vs HEAT jet"; s.settings.level = 23; // 2.1 mm: the 2.3 mm plates need a particle layer of their own
         s.parts.push_back(box("Base armour: RHA witness block 500 mm", "RHA Steel", {0, 0.12f, 0.42f}, {0.1f, 0.1f, 0.5f}));
         placeReactiveArmour(s, reactiveArmourParts(ReactiveArmourKind::Kontakt1Box), {0, 0.12f, 0}, {68, 0, 0}, true, "Kontakt-1");
         s.projectile = projectileByName("Shaped-charge jet (copper, 120 mm HEAT-class)");
         return s;
     }},
    {"Reactive armour: bare base armour vs shaped-charge jet (no ERA)", [] {
         Scene s; s.name = "Bare base armour vs HEAT jet"; s.settings.level = 23; // 2.1 mm: the 2.3 mm plates need a particle layer of their own
         s.parts.push_back(box("Base armour: RHA witness block 500 mm", "RHA Steel", {0, 0.12f, 0.42f}, {0.1f, 0.1f, 0.5f}));
         s.projectile = projectileByName("Shaped-charge jet (copper, 120 mm HEAT-class)");
         return s;
     }},
    {"Reactive armour: Kontakt-5 vs APFSDS (DM53-class)", [] {
         Scene s; s.name = "Kontakt-5 vs APFSDS"; s.settings.level = 23; // 2.1 mm: the 2.3 mm plates need a particle layer of their own
         s.parts.push_back(box("Base armour: RHA witness block 700 mm", "RHA Steel", {0, 0.12f, 0.155f + 0.35f}, {0.1f, 0.1f, 0.7f}));
         placeReactiveArmour(s, reactiveArmourParts(ReactiveArmourKind::Kontakt5Module), {0, 0.12f, 0}, {68, 0, 0}, true, "Kontakt-5");
         s.projectile = projectileByName("120 mm APFSDS - tungsten (DM53-class)");
         return s;
     }},
    {"Reactive armour: bare base armour vs APFSDS (no ERA)", [] {
         Scene s; s.name = "Bare base armour vs APFSDS"; s.settings.level = 23; // 2.1 mm: the 2.3 mm plates need a particle layer of their own
         s.parts.push_back(box("Base armour: RHA witness block 700 mm", "RHA Steel", {0, 0.12f, 0.155f + 0.35f}, {0.1f, 0.1f, 0.7f}));
         s.projectile = projectileByName("120 mm APFSDS - tungsten (DM53-class)");
         return s;
     }},
    {"Reactive armour: NERA (2 x RHA/rubber/RHA @ 60 deg) vs shaped-charge jet", [] {
         Scene s; s.name = "NERA vs HEAT jet"; s.settings.level = 23; // 2.1 mm: the 2.3 mm plates need a particle layer of their own
         s.parts.push_back(box("Base armour: RHA witness block 500 mm", "RHA Steel", {0, 0.12f, 0.43f}, {0.1f, 0.1f, 0.5f}));
         for (int k = 0; k < 2; ++k)
             placeReactiveArmour(s, reactiveArmourParts(ReactiveArmourKind::NeraSandwich), {0, 0.12f, 0.06f * k}, {60, 0, 0},
                                 true, "NERA");
         s.projectile = projectileByName("Shaped-charge jet (copper, 120 mm HEAT-class)");
         return s;
     }},
    {"Reactive armour: Kontakt-1 vs 12.7 mm AP at 0 deg (should not initiate)", [] {
         Scene s; s.name = "Kontakt-1 vs 12.7 mm AP"; s.settings.level = 23; // 2.1 mm: the 2.3 mm plates need a particle layer of their own
         s.parts.push_back(box("Base armour: RHA 20 mm", "RHA Steel", {0, 0.16f, 0.1f}, {0.1f, 0.1f, 0.02f}));
         placeReactiveArmour(s, reactiveArmourParts(ReactiveArmourKind::Kontakt1Box), {0, 0.16f, 0}, {0, 0, 0}, true, "Kontakt-1");
         s.projectile = projectileByName("12.7 mm M2 AP (T34 M2HB)");
         return s;
     }},
};

} // namespace

std::vector<std::string> projectilePresetNames() {
    std::vector<std::string> v;
    for (const ProjPreset& p : kProjectiles) v.push_back(p.name);
    return v;
}
ProjectileDef makeProjectilePreset(int i) {
    const int n = (int)(sizeof(kProjectiles) / sizeof(kProjectiles[0]));
    return kProjectiles[std::clamp(i, 0, n - 1)].make();
}
std::vector<std::string> scenePresetNames() {
    std::vector<std::string> v;
    for (const ScenePreset& p : kScenes) v.push_back(p.name);
    return v;
}
Scene makeScenePreset(int i) {
    const int n = (int)(sizeof(kScenes) / sizeof(kScenes[0]));
    Scene s = kScenes[std::clamp(i, 0, n - 1)].make();
    // Armour targets stay rigid and uncomputed until the projectile reaches them.
    if (s.hasProjectile && s.settings.level > 0)
        for (Part& p : s.parts) p.sleepUntilHit = true;
    return s;
}

// ---------------------------------------------------------------------------
// Scene files: one record per line, "type key=value key="quoted value" ..."
// ---------------------------------------------------------------------------
namespace {

std::string quote(const std::string& s) {
    std::string r = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') r += '\\';
        if (c == '\n') { r += "\\n"; continue; }
        r += c;
    }
    return r + "\"";
}

using KV = std::map<std::string, std::string>;

KV parseKV(const std::string& line, std::string& type) {
    KV kv;
    size_t i = 0;
    auto skip = [&] { while (i < line.size() && (line[i] == ' ' || line[i] == '\t' || line[i] == '\r')) ++i; };
    skip();
    while (i < line.size() && line[i] != ' ') type += line[i++];
    while (true) {
        skip();
        if (i >= line.size()) break;
        std::string key;
        while (i < line.size() && line[i] != '=' && line[i] != ' ') key += line[i++];
        if (i >= line.size() || line[i] != '=') continue;
        ++i;
        std::string val;
        if (i < line.size() && line[i] == '"') {
            ++i;
            while (i < line.size() && line[i] != '"') {
                if (line[i] == '\\' && i + 1 < line.size()) {
                    ++i;
                    val += line[i] == 'n' ? '\n' : line[i];
                    ++i;
                    continue;
                }
                val += line[i++];
            }
            ++i;
        } else {
            while (i < line.size() && line[i] != ' ' && line[i] != '\r') val += line[i++];
        }
        kv[key] = val;
    }
    return kv;
}

float getF(const KV& kv, const char* k, float def) {
    auto it = kv.find(k);
    return it == kv.end() ? def : std::strtof(it->second.c_str(), nullptr);
}
int getI(const KV& kv, const char* k, int def) {
    auto it = kv.find(k);
    return it == kv.end() ? def : std::atoi(it->second.c_str());
}
std::string getS(const KV& kv, const char* k, const std::string& def) {
    auto it = kv.find(k);
    return it == kv.end() ? def : it->second;
}
Vec3 getV(const KV& kv, const char* k, Vec3 def) {
    auto it = kv.find(k);
    if (it == kv.end()) return def;
    Vec3 v = def;
    std::sscanf(it->second.c_str(), "%f,%f,%f", &v.x, &v.y, &v.z);
    return v;
}
std::string v3(const Vec3& v) {
    std::ostringstream o;
    o << std::setprecision(9) << v.x << "," << v.y << "," << v.z;
    return o.str();
}

} // namespace

bool saveScene(const std::string& path, const Scene& s, const MaterialDB& db, std::string& error) {
    std::ofstream out(path);
    if (!out) { error = "Cannot write " + path; return false; }
    out << std::setprecision(9);
    out << "ARMORSIM 1\n";
    out << "scene name=" << quote(s.name) << " unit=" << (int)s.unit << " autoGround=" << s.autoGround
        << " groundY=" << s.groundY << " crop=" << s.cropEnabled << " cropCenter=" << v3(s.cropCenter)
        << " cropSize=" << v3(s.cropSize) << " clampCrop=" << s.clampCropBoundary << " hasProjectile=" << s.hasProjectile
        << "\n";
    const SimSettings& t = s.settings;
    out << "settings level=" << t.level << " budget=" << t.particleBudget << " mode=" << (int)t.mode
        << " courant=" << t.courant << " travel=" << t.maxStepTravel << " ambient=" << t.ambientTemp
        << " gravity=" << t.gravity << " ground=" << t.groundPlane << " groundFriction=" << t.groundFriction
        << " bondDamping=" << t.bondDamping << " contactDamping=" << t.contactDamping
        << " shockViscosity=" << t.shockViscosity << " contactStiffness=" << t.contactStiffness
        << " taylorQuinney=" << t.taylorQuinney << " conduction=" << t.heatConduction << " cooling=" << t.surfaceCooling
        << " convection=" << t.convectionCoeff << " wakeSpeed=" << t.wakeSpeed << " resleep=" << t.allowResleep
        << " settle=" << t.settleFirst << " settleDamping=" << t.settleDamping << " advanced=" << t.advancedMaterials
        << " optimize=" << t.autoOptimize << " optimizeStrain=" << t.optimizeStrain << " optimizeBlock=" << t.optimizeBlock
        << "\n";
    for (const Material& m : db.all()) {
        if (m.builtin) continue;
        out << "material name=" << quote(m.name) << " category=" << quote(m.category) << " notes=" << quote(m.notes);
        for (const MaterialField& f : materialFields()) out << " " << f.key << "=" << m.*(f.ptr);
        out << " brittle=" << m.brittle << " granular=" << m.granular << " crystal=" << (int)m.crystal
            << " basis=" << quote(m.crystalBasis) << " cell=" << v3(m.crystalCell)
            << " customPotential=" << m.useCustomPotential << " Z=" << m.atomicNumber << " valence=" << m.valenceElectrons
            << " color=" << v3({m.color[0], m.color[1], m.color[2]}) << "\n";
    }
    for (const Part& p : s.parts) {
        out << "part name=" << quote(p.name) << " role=" << (int)p.role << " shape=" << (int)p.shape
            << " material=" << quote(p.material) << " pos=" << v3(p.position) << " size=" << v3(p.size)
            << " rot=" << v3(p.rotationDeg) << " lattice=" << (int)p.lattice << " basis=" << quote(p.customBasis)
            << " cell=" << v3(p.customCell) << " anchor=" << (int)p.anchor << " welded=" << p.welded
            << " loose=" << p.loose << " temp=" << p.initialTemp << " vel=" << v3(p.initialVelocity)
            << " mesh=" << quote(p.meshPath) << " meshObject=" << quote(p.meshObject) << " visible=" << p.visible
            << " locked=" << p.locked << " group=" << p.groupId << " sleep=" << p.sleepUntilHit
            << " clipped=" << p.clipped << " clipMin=" << v3(p.clipMin) << " clipMax=" << v3(p.clipMax) << "\n";
    }
    for (const Group& g : s.groups) {
        out << "group id=" << g.id << " name=" << quote(g.name) << " welded=" << g.welded
            << " sleep=" << g.sleepUntilHit << " driven=" << g.driven << " driveVel=" << v3(g.driveVelocity)
            << " traction=" << g.tractionCoefficient << " expanded=" << g.expanded << "\n";
    }
    const ProjectileDef& d = s.projectile;
    out << "projectile name=" << quote(d.name) << " source=" << quote(d.source) << " kind=" << (int)d.kind
        << " material=" << quote(d.material) << " secondary=" << quote(d.secondaryMaterial)
        << " filler=" << quote(d.fillerMaterial) << " d=" << d.diameter << " L=" << d.length << " nose=" << d.noseLength
        << " coreD=" << d.coreDiameter << " coreL=" << d.coreLength << " cap=" << d.capLength
        << " wall=" << d.wallThickness << " fins=" << d.finCount << " span=" << d.finSpan << " chord=" << d.finChord
        << " finT=" << d.finThickness << " v=" << d.velocity << " vtail=" << d.tailVelocity
        << " refMass=" << d.referenceMass << " fuse=" << d.fuseDelay << " az=" << d.azimuthDeg << " el=" << d.elevationDeg
        << " yaw=" << d.yawDeg << " aim=" << v3(d.aimOffset) << " temp=" << d.initialTemp << "\n";
    out << "air enabled=" << s.air.enabled << " p=" << s.air.pressure << " T=" << s.air.temperature
        << " cell=" << s.air.cellSize << " pad=" << s.air.padding << "\n";
    const ElectricSettings& e = s.electric;
    out << "electricSettings enabled=" << e.enabled << " arcs=" << e.arcs << " magnetic=" << e.magneticForces
        << " breakdown=" << e.airBreakdownField << " field=" << v3(e.externalField) << "\n";
    for (const ElectricComponent& c : s.electrics) {
        out << "electric name=" << quote(c.name) << " kind=" << (int)c.kind << " enabled=" << c.enabled
            << " posA=" << v3(c.posA) << " sizeA=" << v3(c.sizeA) << " posB=" << v3(c.posB) << " sizeB=" << v3(c.sizeB)
            << " V=" << c.voltage << " I=" << c.current << " C=" << c.capacitance << " R=" << c.internalResistance
            << " L=" << c.inductance << " on=" << c.switchOnTime << " off=" << c.switchOffTime << "\n";
    }
    return true;
}

bool loadScene(const std::string& path, Scene& s, MaterialDB& db, std::string& error) {
    std::ifstream in(path);
    if (!in) { error = "Cannot open " + path; return false; }
    std::string line;
    if (!std::getline(in, line) || line.rfind("ARMORSIM", 0) != 0) { error = "Not an ArmorSim scene file"; return false; }
    Scene out;
    out.parts.clear();
    while (std::getline(in, line)) {
        std::string type;
        const KV kv = parseKV(line, type);
        if (type == "scene") {
            out.name = getS(kv, "name", out.name);
            out.unit = (LengthUnit)getI(kv, "unit", (int)out.unit);
            out.autoGround = getI(kv, "autoGround", 1) != 0;
            out.groundY = getF(kv, "groundY", 0);
            out.cropEnabled = getI(kv, "crop", 0) != 0;
            out.cropCenter = getV(kv, "cropCenter", out.cropCenter);
            out.cropSize = getV(kv, "cropSize", out.cropSize);
            out.clampCropBoundary = getI(kv, "clampCrop", 1) != 0;
            out.hasProjectile = getI(kv, "hasProjectile", 1) != 0;
        } else if (type == "air") {
            AirSettings& a = out.air;
            a.enabled = getI(kv, "enabled", 0) != 0;
            a.pressure = getF(kv, "p", a.pressure);
            a.temperature = getF(kv, "T", a.temperature);
            a.cellSize = getF(kv, "cell", a.cellSize);
            a.padding = getF(kv, "pad", a.padding);
        } else if (type == "settings") {
            SimSettings& t = out.settings;
            t.level = getI(kv, "level", t.level);
            t.particleBudget = getF(kv, "budget", (float)t.particleBudget);
            t.mode = (TestMode)getI(kv, "mode", (int)t.mode);
            t.courant = getF(kv, "courant", t.courant);
            t.maxStepTravel = getF(kv, "travel", t.maxStepTravel);
            t.ambientTemp = getF(kv, "ambient", t.ambientTemp);
            t.gravity = getI(kv, "gravity", t.gravity) != 0;
            t.groundPlane = getI(kv, "ground", t.groundPlane) != 0;
            t.groundFriction = getF(kv, "groundFriction", t.groundFriction);
            t.bondDamping = getF(kv, "bondDamping", t.bondDamping);
            t.contactDamping = getF(kv, "contactDamping", t.contactDamping);
            t.shockViscosity = getF(kv, "shockViscosity", t.shockViscosity);
            t.contactStiffness = getF(kv, "contactStiffness", t.contactStiffness);
            t.taylorQuinney = getF(kv, "taylorQuinney", t.taylorQuinney);
            t.heatConduction = getI(kv, "conduction", t.heatConduction) != 0;
            t.surfaceCooling = getI(kv, "cooling", t.surfaceCooling) != 0;
            t.convectionCoeff = getF(kv, "convection", t.convectionCoeff);
            t.wakeSpeed = getF(kv, "wakeSpeed", t.wakeSpeed);
            t.allowResleep = getI(kv, "resleep", t.allowResleep) != 0;
            t.settleFirst = getI(kv, "settle", t.settleFirst) != 0;
            t.settleDamping = getF(kv, "settleDamping", t.settleDamping);
            t.advancedMaterials = getI(kv, "advanced", t.advancedMaterials) != 0;
            t.autoOptimize = getI(kv, "optimize", t.autoOptimize) != 0;
            t.optimizeStrain = getF(kv, "optimizeStrain", t.optimizeStrain);
            t.optimizeBlock = getI(kv, "optimizeBlock", t.optimizeBlock);
        } else if (type == "material") {
            Material m;
            m.builtin = false;
            m.name = getS(kv, "name", "Custom material");
            m.category = getS(kv, "category", "Custom");
            m.notes = getS(kv, "notes", "");
            for (const MaterialField& f : materialFields()) m.*(f.ptr) = getF(kv, f.key, m.*(f.ptr));
            m.brittle = getI(kv, "brittle", 0) != 0;
            m.granular = getI(kv, "granular", 0) != 0;
            m.crystal = (LatticeKind)getI(kv, "crystal", (int)m.crystal);
            m.crystalBasis = getS(kv, "basis", "");
            m.crystalCell = getV(kv, "cell", m.crystalCell);
            m.useCustomPotential = getI(kv, "customPotential", 0) != 0;
            m.atomicNumber = getI(kv, "Z", m.atomicNumber);
            m.valenceElectrons = getI(kv, "valence", m.valenceElectrons);
            const Vec3 c = getV(kv, "color", {0.6f, 0.6f, 0.6f});
            m.color[0] = c.x; m.color[1] = c.y; m.color[2] = c.z;
            db.add(m);
        } else if (type == "part") {
            Part p;
            p.name = getS(kv, "name", p.name);
            p.role = (PartRole)getI(kv, "role", 0);
            p.shape = (ShapeKind)getI(kv, "shape", 0);
            p.material = getS(kv, "material", p.material);
            p.position = getV(kv, "pos", p.position);
            p.size = getV(kv, "size", p.size);
            p.rotationDeg = getV(kv, "rot", p.rotationDeg);
            p.lattice = (LatticeKind)getI(kv, "lattice", 0);
            p.customBasis = getS(kv, "basis", p.customBasis);
            p.customCell = getV(kv, "cell", p.customCell);
            p.anchor = (AnchorKind)getI(kv, "anchor", 0);
            p.welded = getI(kv, "welded", 1) != 0;
            p.loose = getI(kv, "loose", 0) != 0;
            p.initialTemp = getF(kv, "temp", p.initialTemp);
            p.initialVelocity = getV(kv, "vel", p.initialVelocity);
            p.meshPath = getS(kv, "mesh", "");
            p.meshObject = getS(kv, "meshObject", "");
            p.visible = getI(kv, "visible", 1) != 0;
            p.locked = getI(kv, "locked", 0) != 0;
            p.groupId = getI(kv, "group", -1);
            p.sleepUntilHit = getI(kv, "sleep", 0) != 0;
            p.clipped = getI(kv, "clipped", 0) != 0;
            p.clipMin = getV(kv, "clipMin", p.clipMin);
            p.clipMax = getV(kv, "clipMax", p.clipMax);
            out.parts.push_back(p);
        } else if (type == "group") {
            Group g;
            g.id = getI(kv, "id", 0);
            g.name = getS(kv, "name", g.name);
            g.welded = getI(kv, "welded", 1) != 0;
            g.sleepUntilHit = getI(kv, "sleep", 0) != 0;
            g.driven = getI(kv, "driven", 0) != 0;
            g.driveVelocity = getV(kv, "driveVel", g.driveVelocity);
            g.tractionCoefficient = getF(kv, "traction", g.tractionCoefficient);
            g.expanded = getI(kv, "expanded", 1) != 0;
            out.groups.push_back(g);
            out.nextGroupId = std::max(out.nextGroupId, g.id + 1);
        } else if (type == "projectile") {
            ProjectileDef& d = out.projectile;
            d.name = getS(kv, "name", d.name);
            d.source = getS(kv, "source", "");
            d.kind = (ProjectileKind)getI(kv, "kind", (int)d.kind);
            d.material = getS(kv, "material", d.material);
            d.secondaryMaterial = getS(kv, "secondary", d.secondaryMaterial);
            d.fillerMaterial = getS(kv, "filler", d.fillerMaterial);
            d.diameter = getF(kv, "d", d.diameter);
            d.length = getF(kv, "L", d.length);
            d.noseLength = getF(kv, "nose", d.noseLength);
            d.coreDiameter = getF(kv, "coreD", d.coreDiameter);
            d.coreLength = getF(kv, "coreL", d.coreLength);
            d.capLength = getF(kv, "cap", d.capLength);
            d.wallThickness = getF(kv, "wall", d.wallThickness);
            d.finCount = getI(kv, "fins", d.finCount);
            d.finSpan = getF(kv, "span", d.finSpan);
            d.finChord = getF(kv, "chord", d.finChord);
            d.finThickness = getF(kv, "finT", d.finThickness);
            d.velocity = getF(kv, "v", d.velocity);
            d.tailVelocity = getF(kv, "vtail", d.tailVelocity);
            d.referenceMass = getF(kv, "refMass", d.referenceMass);
            d.fuseDelay = getF(kv, "fuse", d.fuseDelay);
            d.azimuthDeg = getF(kv, "az", d.azimuthDeg);
            d.elevationDeg = getF(kv, "el", d.elevationDeg);
            d.yawDeg = getF(kv, "yaw", d.yawDeg);
            d.aimOffset = getV(kv, "aim", d.aimOffset);
            d.initialTemp = getF(kv, "temp", d.initialTemp);
        } else if (type == "electricSettings") {
            ElectricSettings& e = out.electric;
            e.enabled = getI(kv, "enabled", 0) != 0;
            e.arcs = getI(kv, "arcs", 1) != 0;
            e.magneticForces = getI(kv, "magnetic", 1) != 0;
            e.airBreakdownField = getF(kv, "breakdown", e.airBreakdownField);
            e.externalField = getV(kv, "field", e.externalField);
        } else if (type == "electric") {
            ElectricComponent c;
            c.name = getS(kv, "name", c.name);
            c.kind = (ElectricKind)getI(kv, "kind", 0);
            c.enabled = getI(kv, "enabled", 1) != 0;
            c.posA = getV(kv, "posA", c.posA); c.sizeA = getV(kv, "sizeA", c.sizeA);
            c.posB = getV(kv, "posB", c.posB); c.sizeB = getV(kv, "sizeB", c.sizeB);
            c.voltage = getF(kv, "V", c.voltage); c.current = getF(kv, "I", c.current);
            c.capacitance = getF(kv, "C", c.capacitance); c.internalResistance = getF(kv, "R", c.internalResistance);
            c.inductance = getF(kv, "L", c.inductance);
            c.switchOnTime = getF(kv, "on", c.switchOnTime); c.switchOffTime = getF(kv, "off", c.switchOffTime);
            out.electrics.push_back(c);
        }
    }
    s = out;
    return true;
}

const char* electricKindName(ElectricKind k) {
    static const char* n[] = {"Voltage source (DC)", "Current source (DC)", "Capacitor bank"};
    return (int)k >= 0 && k < ElectricKind::Count ? n[(int)k] : "?";
}

} // namespace ap
