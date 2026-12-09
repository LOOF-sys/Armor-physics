#include "App.h"
#include "CircuitWorkspace.h"
#include "Lattice.h"
#include "Mesh.h"
#include "Parallel.h"
#include "imgui.h"
#include "imgui_impl_dx11.h"
#include <cctype>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <shellapi.h>
#include <sstream>
#include <wincodec.h>
#pragma comment(lib, "windowscodecs.lib")
#pragma comment(lib, "ole32.lib")

using namespace ap;
using namespace DirectX;
namespace fs = std::filesystem;

namespace {

uint32_t packColor(float r, float g, float b, float a = 1.f) {
    auto c = [](float v) { return uint32_t(std::clamp(v, 0.f, 1.f) * 255.f + 0.5f); };
    return c(r) | (c(g) << 8) | (c(b) << 16) | (c(a) << 24);
}

// Perceptual-ish colormaps (piecewise linear approximations).
void inferno(float t, float& r, float& g, float& b) {
    static const float k[6][3] = {{0.0f, 0.0f, 0.02f}, {0.26f, 0.04f, 0.41f}, {0.58f, 0.15f, 0.40f},
                                  {0.87f, 0.32f, 0.23f}, {0.98f, 0.65f, 0.04f}, {0.99f, 1.0f, 0.64f}};
    t = std::clamp(t, 0.f, 1.f) * 5.f;
    const int i = std::min(4, (int)t);
    const float f = t - i;
    r = k[i][0] + (k[i + 1][0] - k[i][0]) * f;
    g = k[i][1] + (k[i + 1][1] - k[i][1]) * f;
    b = k[i][2] + (k[i + 1][2] - k[i][2]) * f;
}
void viridis(float t, float& r, float& g, float& b) {
    static const float k[5][3] = {{0.27f, 0.00f, 0.33f}, {0.23f, 0.32f, 0.55f}, {0.13f, 0.57f, 0.55f},
                                  {0.37f, 0.79f, 0.38f}, {0.99f, 0.91f, 0.14f}};
    t = std::clamp(t, 0.f, 1.f) * 4.f;
    const int i = std::min(3, (int)t);
    const float f = t - i;
    r = k[i][0] + (k[i + 1][0] - k[i][0]) * f;
    g = k[i][1] + (k[i + 1][1] - k[i][1]) * f;
    b = k[i][2] + (k[i + 1][2] - k[i][2]) * f;
}
void diverging(float t, float& r, float& g, float& b) { // -1 blue .. 0 white .. +1 red
    t = std::clamp(t, -1.f, 1.f);
    if (t < 0) { r = 1.f + 0.8f * t; g = 1.f + 0.6f * t; b = 1.f; }
    else { r = 1.f; g = 1.f - 0.75f * t; b = 1.f - 0.85f * t; }
}

XMMATRIX rotationRows(const Mat3& R) {
    return XMMATRIX(R.m[0][0], R.m[1][0], R.m[2][0], 0.f, R.m[0][1], R.m[1][1], R.m[2][1], 0.f, R.m[0][2], R.m[1][2],
                    R.m[2][2], 0.f, 0.f, 0.f, 0.f, 1.f);
}

// ---- primitive triangle meshes in local metres (for picking and clipped sections) ----
void addTri(LocalMesh& m, const Vec3& a, const Vec3& b, const Vec3& c) {
    const uint32_t base = (uint32_t)m.verts.size();
    m.verts.push_back(a); m.verts.push_back(b); m.verts.push_back(c);
    m.idx.push_back(base); m.idx.push_back(base + 1); m.idx.push_back(base + 2);
}

void primitiveMesh(const Part& p, LocalMesh& m) {
    const Vec3 s = p.size;
    const int seg = 32;
    auto quad = [&](Vec3 a, Vec3 b, Vec3 c, Vec3 d) { addTri(m, a, b, c); addTri(m, a, c, d); };
    switch (p.shape) {
    case ShapeKind::Box: {
        const Vec3 h = s * 0.5f;
        const Vec3 v[8] = {{-h.x, -h.y, -h.z}, {h.x, -h.y, -h.z}, {h.x, h.y, -h.z}, {-h.x, h.y, -h.z},
                           {-h.x, -h.y, h.z},  {h.x, -h.y, h.z},  {h.x, h.y, h.z},  {-h.x, h.y, h.z}};
        quad(v[0], v[3], v[2], v[1]); quad(v[4], v[5], v[6], v[7]); quad(v[0], v[1], v[5], v[4]);
        quad(v[3], v[7], v[6], v[2]); quad(v[0], v[4], v[7], v[3]); quad(v[1], v[2], v[6], v[5]);
        break;
    }
    case ShapeKind::Wedge: {
        const Vec3 h = s * 0.5f; // inside when y <= z (scaled)
        const Vec3 a{-h.x, -h.y, -h.z}, b{-h.x, -h.y, h.z}, c{-h.x, h.y, h.z};
        const Vec3 d{h.x, -h.y, -h.z}, e{h.x, -h.y, h.z}, f{h.x, h.y, h.z};
        addTri(m, a, c, b); addTri(m, d, e, f);
        quad(a, b, e, d); quad(b, c, f, e); quad(a, d, f, c);
        break;
    }
    case ShapeKind::Sphere: {
        const float r = s.x * 0.5f;
        const int st = 16;
        for (int i = 0; i < st; ++i)
            for (int j = 0; j < seg; ++j) {
                auto P = [&](int a, int b) {
                    const float th = float(kPi) * a / st, ph = 2.f * float(kPi) * b / seg;
                    return Vec3(r * std::sin(th) * std::cos(ph), r * std::cos(th), r * std::sin(th) * std::sin(ph));
                };
                quad(P(i, j), P(i, j + 1), P(i + 1, j + 1), P(i + 1, j));
            }
        break;
    }
    case ShapeKind::Cylinder:
    case ShapeKind::Cone:
    case ShapeKind::Tube: {
        const float ro = s.x * 0.5f, ri = p.shape == ShapeKind::Tube ? s.y * 0.5f : 0.f, hz = s.z * 0.5f;
        const float rTop = p.shape == ShapeKind::Cone ? 0.f : ro;
        for (int j = 0; j < seg; ++j) {
            const float a0 = 2.f * float(kPi) * j / seg, a1 = 2.f * float(kPi) * (j + 1) / seg;
            const Vec3 c0(std::cos(a0), std::sin(a0), 0), c1(std::cos(a1), std::sin(a1), 0);
            const Vec3 b0 = c0 * ro + Vec3(0, 0, -hz), b1 = c1 * ro + Vec3(0, 0, -hz);
            const Vec3 t0 = c0 * rTop + Vec3(0, 0, hz), t1 = c1 * rTop + Vec3(0, 0, hz);
            quad(b0, b1, t1, t0);
            if (ri > 0) {
                const Vec3 ib0 = c0 * ri + Vec3(0, 0, -hz), ib1 = c1 * ri + Vec3(0, 0, -hz);
                const Vec3 it0 = c0 * ri + Vec3(0, 0, hz), it1 = c1 * ri + Vec3(0, 0, hz);
                quad(ib1, ib0, it0, it1);
                quad(b1, b0, ib0, ib1);
                quad(t0, t1, it1, it0);
            } else {
                addTri(m, Vec3(0, 0, -hz), b1, b0);
                if (rTop > 0) addTri(m, Vec3(0, 0, hz), t0, t1);
            }
        }
        break;
    }
    case ShapeKind::Mesh: {
        auto f = loadObjCached(p.meshPath);
        if (const MeshObject* o = findMeshObject(*f, p.meshObject)) {
            for (size_t t = 0; t + 2 < o->mesh.idx.size(); t += 3)
                addTri(m, vmul(o->mesh.verts[o->mesh.idx[t]], s), vmul(o->mesh.verts[o->mesh.idx[t + 1]], s),
                       vmul(o->mesh.verts[o->mesh.idx[t + 2]], s));
        }
        break;
    }
    default: break;
    }
}

// Sutherland-Hodgman clip of every triangle against an axis-aligned box.
void clipMesh(LocalMesh& m, const Vec3& lo, const Vec3& hi) {
    LocalMesh out;
    std::vector<Vec3> poly, next;
    for (size_t t = 0; t + 2 < m.idx.size(); t += 3) {
        poly = {m.verts[m.idx[t]], m.verts[m.idx[t + 1]], m.verts[m.idx[t + 2]]};
        for (int axis = 0; axis < 3 && !poly.empty(); ++axis)
            for (int side = 0; side < 2 && !poly.empty(); ++side) {
                const float lim = side == 0 ? lo[axis] : hi[axis];
                auto inside = [&](const Vec3& v) { return side == 0 ? v[axis] >= lim : v[axis] <= lim; };
                next.clear();
                for (size_t k = 0; k < poly.size(); ++k) {
                    const Vec3& a = poly[k];
                    const Vec3& b = poly[(k + 1) % poly.size()];
                    const bool ia = inside(a), ib = inside(b);
                    if (ia) next.push_back(a);
                    if (ia != ib) {
                        const float u = (lim - a[axis]) / (b[axis] - a[axis]);
                        next.push_back(a + (b - a) * u);
                    }
                }
                poly.swap(next);
            }
        for (size_t k = 1; k + 1 < poly.size(); ++k) addTri(out, poly[0], poly[k], poly[k + 1]);
    }
    m.verts.swap(out.verts);
    m.idx.swap(out.idx);
}

bool rayTriangle(const Vec3& o, const Vec3& d, const Vec3& a, const Vec3& b, const Vec3& c, float& t) {
    const Vec3 e1 = b - a, e2 = c - a, pv = cross(d, e2);
    const float det = dot(e1, pv);
    if (std::fabs(det) < 1e-30f) return false;
    const float inv = 1.f / det;
    const Vec3 tv = o - a;
    const float u = dot(tv, pv) * inv;
    if (u < 0 || u > 1) return false;
    const Vec3 qv = cross(tv, e1);
    const float v = dot(d, qv) * inv;
    if (v < 0 || u + v > 1) return false;
    t = dot(e2, qv) * inv;
    return t > 0;
}

std::string narrow(const wchar_t* w) {
    const int n = WideCharToMultiByte(CP_UTF8, 0, w, -1, nullptr, 0, nullptr, nullptr);
    std::string s(n > 0 ? n - 1 : 0, '\0');
    if (n > 0) WideCharToMultiByte(CP_UTF8, 0, w, -1, s.data(), n, nullptr, nullptr);
    return s;
}

} // namespace

std::string resolveAsset(const std::string& rel) {
    std::error_code ec;
    if (fs::exists(rel, ec)) return fs::absolute(rel, ec).string();
    wchar_t exe[MAX_PATH];
    GetModuleFileNameW(nullptr, exe, MAX_PATH);
    fs::path dir = fs::path(exe).parent_path();
    for (int up = 0; up < 4; ++up) {
        const fs::path candidate = dir / rel;
        if (fs::exists(candidate, ec)) return candidate.string();
        dir = dir.parent_path();
    }
    return rel;
}

App::App() = default;
App::~App() { shutdown(); }

bool App::init(HWND hwnd, Renderer* renderer, float dpiScale, std::string& error) {
    hwnd_ = hwnd;
    renderer_ = renderer;
    dpi_ = dpiScale;
    onDpiChanged(dpiScale);
    circuit_ = std::make_unique<circuit::Workspace>();
    atomOffscreen_ = renderer_->createOffscreen(512, 512);
    atomCam_.distance = 4.f;
    loadPreset(0);
    (void)error;
    return true;
}

void App::setAutomation(const Automation& a) {
    auto_ = a;
    automating_ = !a.screenshot.empty();
    autoFrames_ = 0;
    if (a.preset >= 0) loadPreset(a.preset);
    if (!a.importObj.empty()) importObj(resolveAsset(a.importObj), fs::path(a.importObj).stem().string());
    if (!a.spawn.empty()) {
        vehiclePlace_ = a.spawnStandalone ? 1 : 0;
        std::stringstream ss(a.spawn);
        std::string one;
        while (std::getline(ss, one, ';')) spawnFromSpec(one);
        fitView();
    }
    showVehicles_ = showVehicles_ || a.showLibrary;
    if (a.level > -1000) scene_.settings.level = a.level;
    if (a.advanced >= 0) scene_.settings.advancedMaterials = a.advanced != 0;
    if (a.air) { scene_.air.enabled = true; showAir_ = true; }
    if (a.durationUs > 0) precomputeDuration_ = a.durationUs * 1e-6;
    if (a.replayFrames > 0) precomputeFrames_ = a.replayFrames;
    if (a.colorMode >= 0 && a.colorMode < (int)ColorMode::Count) disp_.colorMode = (ColorMode)a.colorMode;
    disp_.crossSection = a.crossSection;
    if (a.circuitry) mode_ = AppMode::Circuitry;
    if (a.run == "live") startLive();
    else if (a.run == "precompute") startBuild(AfterBuild::Precompute);
    else if (a.run == "preview") { previewParticles_ = true; startBuild(AfterBuild::Preview); }
}

bool App::saveCapture(const std::vector<uint8_t>& rgba, uint32_t w, uint32_t h) {
    captureRequested_ = false;
    std::string path = capturePath_;
    std::error_code ec;
    if (fs::path(path).has_parent_path()) fs::create_directories(fs::path(path).parent_path(), ec);
    bool ok = false;
    const HRESULT coinit = CoInitializeEx(nullptr, COINIT_APARTMENTTHREADED);
    IWICImagingFactory* factory = nullptr;
    if (SUCCEEDED(CoCreateInstance(CLSID_WICImagingFactory, nullptr, CLSCTX_INPROC_SERVER, IID_PPV_ARGS(&factory)))) {
        IWICStream* stream = nullptr;
        IWICBitmapEncoder* enc = nullptr;
        IWICBitmapFrameEncode* frame = nullptr;
        const std::wstring wpath = fs::path(path).wstring();
        if (SUCCEEDED(factory->CreateStream(&stream)) && SUCCEEDED(stream->InitializeFromFilename(wpath.c_str(), GENERIC_WRITE)) &&
            SUCCEEDED(factory->CreateEncoder(GUID_ContainerFormatPng, nullptr, &enc)) &&
            SUCCEEDED(enc->Initialize(stream, WICBitmapEncoderNoCache)) && SUCCEEDED(enc->CreateNewFrame(&frame, nullptr)) &&
            SUCCEEDED(frame->Initialize(nullptr)) && SUCCEEDED(frame->SetSize(w, h))) {
            WICPixelFormatGUID fmt = GUID_WICPixelFormat32bppRGBA;
            frame->SetPixelFormat(&fmt);
            if (fmt == GUID_WICPixelFormat32bppRGBA) {
                ok = SUCCEEDED(frame->WritePixels(h, w * 4, (UINT)rgba.size(), const_cast<BYTE*>(rgba.data())));
            } else { // encoder wants BGRA: swizzle
                std::vector<uint8_t> bgra(rgba);
                for (size_t i = 0; i + 3 < bgra.size(); i += 4) std::swap(bgra[i], bgra[i + 2]);
                ok = SUCCEEDED(frame->WritePixels(h, w * 4, (UINT)bgra.size(), bgra.data()));
            }
            ok = ok && SUCCEEDED(frame->Commit()) && SUCCEEDED(enc->Commit());
        }
        if (frame) frame->Release();
        if (enc) enc->Release();
        if (stream) stream->Release();
        factory->Release();
    }
    if (SUCCEEDED(coinit)) CoUninitialize();
    if (!automating_) toast(ok ? "Screenshot saved: " + path : "Screenshot failed: " + path);
    if (automating_) quitConfirmed_ = true; // no unsaved-scene prompt when scripted
    return automating_;
}

void App::shutdown() {
    if (job_) job_->cancel();
    job_.reset();
    if (buildThread_.joinable()) buildThread_.join();
    circuit_.reset();
}

void App::onDpiChanged(float scale) {
    dpi_ = scale;
    ImGuiIO& io = ImGui::GetIO();
    io.Fonts->Clear();
    const char* fonts[] = {"C:\\Windows\\Fonts\\segoeui.ttf", "C:\\Windows\\Fonts\\arial.ttf"};
    bool loaded = false;
    for (const char* f : fonts)
        if (GetFileAttributesA(f) != INVALID_FILE_ATTRIBUTES) {
            io.Fonts->AddFontFromFileTTF(f, 16.f * scale);
            loaded = true;
            break;
        }
    if (!loaded) io.Fonts->AddFontDefault();
    ImGuiStyle style;
    ImGui::StyleColorsDark(&style);
    style.WindowRounding = 4.f;
    style.FrameRounding = 3.f;
    style.GrabRounding = 3.f;
    style.WindowBorderSize = 1.f;
    style.Colors[ImGuiCol_WindowBg].w = 0.94f;
    style.ScaleAllSizes(scale);
    ImGui::GetStyle() = style;
    io.Fonts->Build();
    // The DX11 backend recreates its font texture on the next NewFrame after invalidation.
    ImGui_ImplDX11_InvalidateDeviceObjects();
}

void App::onFileDropped(const wchar_t* path) {
    const std::string p = narrow(path);
    const std::string ext = fs::path(p).extension().string();
    if (ext == ".obj" || ext == ".OBJ") importObj(p, fs::path(p).stem().string());
    else if (ext == ".armorreplay") openReplay(p);
    else {
        std::string err;
        Scene s;
        if (loadScene(p, s, db_, err)) {
            stopSimulation();
            scene_ = s;
            scenePath_ = p;
            ++sceneRev_;
            clearSelection();
            updateRenderScale(true);
            fitView();
            toast("Loaded " + p);
        } else {
            toast("Could not open " + p + ": " + err);
        }
    }
}

bool App::requestQuit() {
    if (sceneDirty_ && !quitConfirmed_) {
        const int r = MessageBoxA(hwnd_, "Quit without saving the scene?", "ArmorSim", MB_YESNO | MB_ICONQUESTION);
        if (r != IDYES) return false;
        quitConfirmed_ = true;
    }
    return true;
}

void App::toast(const std::string& text, float seconds) { toasts_.push_back({text, seconds}); }

// ---------------------------------------------------------------------------
// Scene editing
// ---------------------------------------------------------------------------
void App::loadPreset(int index) {
    stopSimulation();
    presetIndex_ = index;
    scene_ = makeScenePreset(index);
    scenePath_.clear();
    sceneDirty_ = false;
    ++sceneRev_;
    clearSelection();
    updateRenderScale(true);
    fitView();
    const LengthUnit u = scene_.unit;
    snapSize_ = (float)(u == LengthUnit::Inch ? 0.0254 : u == LengthUnit::Foot ? 0.3048 / 4
                        : u == LengthUnit::Meter ? 0.05 : u == LengthUnit::Nanometer ? 1e-10
                        : u == LengthUnit::Angstrom ? 1e-11 : 0.005);
}

void App::newScene() {
    stopSimulation();
    scene_ = Scene{};
    scene_.hasProjectile = false;
    scene_.projectile = makeProjectilePreset(0);
    scenePath_.clear();
    clearSelection();
    Part ground;
    ground.name = "Ground slab";
    ground.material = "Concrete (C40)";
    ground.size = {4.f, 0.2f, 4.f};
    ground.position = {0, 0.1f, 0};
    ground.anchor = AnchorKind::Rigid;
    ground.sleepUntilHit = true;
    addPart(ground, false);
    updateRenderScale(true);
    fitView();
    sceneDirty_ = false;
}

void App::markDirty() {
    sceneDirty_ = true;
    ++sceneRev_;
    if (state_ == WorldState::Replay || state_ == WorldState::Live) {
        // edits apply to the next run; the current one keeps showing until stopped
    }
}

int App::addPart(const Part& p, bool select) {
    scene_.parts.push_back(p);
    const int idx = (int)scene_.parts.size() - 1;
    if (select) { clearSelection(); selection_.push_back(idx); }
    markDirty();
    return idx;
}

void App::addPrimitive(ShapeKind shape) {
    Part p;
    p.shape = shape;
    p.name = shapeName(shape);
    p.material = "RHA Steel";
    const float base = std::max(0.05f, 1.f / renderScale_ * 0.25f);
    switch (shape) {
    case ShapeKind::Box: p.size = {base, base, base}; break;
    case ShapeKind::Cylinder: p.size = {base, base, base * 2}; break;
    case ShapeKind::Sphere: p.size = {base, base, base}; break;
    case ShapeKind::Tube: p.size = {base, base * 0.7f, base * 2}; break;
    case ShapeKind::Cone: p.size = {base, base, base * 1.5f}; break;
    case ShapeKind::Wedge: p.size = {base, base, base * 2}; break;
    default: break;
    }
    const Vec3 t = fromRender({cam_.target.x, cam_.target.y, cam_.target.z});
    p.position = t;
    if (snap_) {
        p.position.x = std::round(p.position.x / snapSize_) * snapSize_;
        p.position.z = std::round(p.position.z / snapSize_) * snapSize_;
    }
    p.position.y = std::max(p.position.y, shapeHalfExtents(p).y);
    addPart(p);
}

void App::addTemplate(int index) {
    const Vec3 at = fromRender({cam_.target.x, 0.f, cam_.target.z});
    auto snapXZ = [&](Vec3 v) {
        if (snap_) { v.x = std::round(v.x / snapSize_) * snapSize_; v.z = std::round(v.z / snapSize_) * snapSize_; }
        return v;
    };
    const Vec3 base = snapXZ(Vec3(at.x, 0.f, at.z));
    auto newGroup = [&](const std::string& name, bool welded) {
        Group g;
        g.id = scene_.nextGroupId++;
        g.name = name;
        g.welded = welded;
        scene_.groups.push_back(g);
        return g.id;
    };
    clearSelection();
    switch (index) {
    case 0: { // tungsten sheet 1in x 3ft x 3ft
        Part p; p.name = "Tungsten sheet 1in x 3ft x 3ft"; p.material = "Tungsten (pure)";
        p.size = {0.9144f, 0.9144f, 0.0254f}; p.position = base + Vec3(0, 0.4572f, 0);
        selection_.push_back(addPart(p, false));
        break;
    }
    case 1: {
        Part p; p.name = "RHA plate 1 m x 1 m x 100 mm"; p.material = "RHA Steel";
        p.size = {1.f, 1.f, 0.1f}; p.position = base + Vec3(0, 0.5f, 0); p.anchor = AnchorKind::Edges;
        selection_.push_back(addPart(p, false));
        break;
    }
    case 2: {
        Part p; p.name = "Concrete block 1 m"; p.material = "Concrete (C40)";
        p.size = {1, 1, 1}; p.position = base + Vec3(0, 0.5f, 0);
        selection_.push_back(addPart(p, false));
        break;
    }
    case 3: { // I-beam along Z
        const int g = newGroup("Steel I-beam 6 m", true);
        const float L = 6.f, H = 0.3f, B = 0.15f, tf = 0.0107f, tw = 0.0071f;
        Part top; top.name = "Top flange"; top.material = "Mild Steel"; top.size = {B, tf, L};
        top.position = base + Vec3(0, H - tf * 0.5f + 0.5f, 0); top.groupId = g;
        Part bot = top; bot.name = "Bottom flange"; bot.position.y = base.y + tf * 0.5f + 0.5f;
        Part web = top; web.name = "Web"; web.size = {tw, H - 2 * tf, L}; web.position.y = base.y + H * 0.5f + 0.5f;
        selection_.push_back(addPart(top, false)); selection_.push_back(addPart(web, false));
        selection_.push_back(addPart(bot, false));
        break;
    }
    case 4: {
        Part p; p.name = "Concrete column 3 m"; p.material = "Concrete (C40)"; p.size = {0.3f, 3.f, 0.3f};
        p.position = base + Vec3(0, 1.5f, 0); p.anchor = AnchorKind::Base;
        selection_.push_back(addPart(p, false));
        break;
    }
    case 5: { // loose brick wall
        const int g = newGroup("Brick wall", false);
        const float bl = 0.215f, bh = 0.065f, bd = 0.1025f, mortar = 0.01f;
        for (int row = 0; row < 10; ++row)
            for (int k = 0; k < 6; ++k) {
                Part b; b.name = "Brick"; b.material = "Concrete (C40)"; b.size = {bl, bh, bd};
                b.welded = false; b.groupId = g;
                const float off = (row % 2) ? 0.5f * (bl + mortar) : 0.f;
                b.position = base + Vec3(-2.5f * (bl + mortar) + k * (bl + mortar) + off, bh * 0.5f + row * (bh + 0.001f), 0);
                selection_.push_back(addPart(b, false));
            }
        break;
    }
    case 6: { // driven car
        const int g = newGroup("Car (driven, ~1.5 t)", true);
        Group* grp = scene_.findGroup(g);
        grp->driven = true;
        grp->driveVelocity = {0, 0, 15.f};
        Part body; body.name = "Body"; body.material = "Vehicle body (homogenized)";
        body.size = {1.8f, 1.0f, 4.2f}; body.position = base + Vec3(0, 0.33f + 0.5f + 0.02f, 0); body.groupId = g;
        selection_.push_back(addPart(body, false));
        for (int w = 0; w < 4; ++w) {
            Part wh; wh.name = "Wheel"; wh.shape = ShapeKind::Cylinder; wh.material = "Tyre (homogenized)";
            wh.size = {0.65f, 0.65f, 0.22f}; wh.rotationDeg = {0, 90, 0}; wh.groupId = g;
            wh.position = base + Vec3((w & 1) ? 0.8f : -0.8f, 0.325f, (w & 2) ? 1.35f : -1.35f);
            selection_.push_back(addPart(wh, false));
        }
        break;
    }
    case 7: { // bridge
        const int g = newGroup("Concrete bridge 20 m", true);
        Part a; a.name = "Abutment A"; a.material = "Concrete (C40)"; a.size = {7, 2, 2};
        a.position = base + Vec3(0, 1, -11); a.anchor = AnchorKind::Base; a.groupId = g;
        Part b = a; b.name = "Abutment B"; b.position.z = base.z + 11;
        Part d; d.name = "Deck 400 mm"; d.material = "Concrete (C40)"; d.size = {7, 0.4f, 24};
        d.position = base + Vec3(0, 2.2f, 0); d.groupId = g;
        selection_.push_back(addPart(a, false)); selection_.push_back(addPart(b, false));
        selection_.push_back(addPart(d, false));
        break;
    }
    default: break;
    }
    markDirty();
    updateRenderScale(false);
}

// Reactive armour tiles (src/core/Scene.cpp reactiveArmourParts; README "Reactive armour"). Spawned upright at
// the view centre, outer face toward -Z, as one welded group ready to be moved / rotated onto a vehicle.
// Explosive layers stay separate charges (one per part) and only initiate when the physics says so.
void App::addReactiveTemplate(int index) {
    struct T { ReactiveArmourKind kind; int nx, ny; const char* name; };
    static const T kinds[] = {
        {ReactiveArmourKind::Kontakt1Element, 1, 1, "Kontakt-1 element (4S20)"},
        {ReactiveArmourKind::Kontakt1Box, 1, 1, "Kontakt-1 container (2 x 4S20)"},
        {ReactiveArmourKind::Kontakt1Box, 3, 2, "Kontakt-1 array (3 x 2 containers)"},
        {ReactiveArmourKind::Kontakt5Module, 1, 1, "Kontakt-5 module (15 mm lid + 4S22)"},
        {ReactiveArmourKind::Kontakt5Module, 3, 1, "Kontakt-5 array (3 modules)"},
        {ReactiveArmourKind::NeraSandwich, 1, 1, "NERA sandwich (RHA / rubber / RHA)"},
    };
    if (index < 0 || index >= (int)(sizeof kinds / sizeof kinds[0])) return;
    const T& t = kinds[index];
    // 12 mm between array members: wider than the bond horizon down to 4 mm precision, so neighbouring
    // tiles are separate bodies inside the welded group.
    const std::vector<Part> local = (t.nx * t.ny > 1) ? reactiveArmourArray(t.kind, t.nx, t.ny, 0.012f)
                                                       : reactiveArmourParts(t.kind);
    float ylo = 1e30f;
    for (const Part& p : local) ylo = std::min(ylo, p.position.y - 0.5f * p.size.y);
    Vec3 at = fromRender({cam_.target.x, 0.f, cam_.target.z});
    if (snap_) { at.x = std::round(at.x / snapSize_) * snapSize_; at.z = std::round(at.z / snapSize_) * snapSize_; }
    at.y = -ylo + 0.002f; // standing on the ground plane
    clearSelection();
    for (int i : placeReactiveArmour(scene_, local, at, {0, 0, 0}, false, t.name)) selection_.push_back(i);
    markDirty();
    updateRenderScale(false);
    toast(std::string(t.name) + ": explosive layers are reactive charges (shock-initiated, Gurney sandwich)");
}

void App::deleteSelection() {
    if (selection_.empty()) return;
    std::vector<int> sel = selection_;
    std::sort(sel.rbegin(), sel.rend());
    for (int i : sel)
        if (i >= 0 && i < (int)scene_.parts.size()) scene_.parts.erase(scene_.parts.begin() + i);
    // drop empty groups
    scene_.groups.erase(std::remove_if(scene_.groups.begin(), scene_.groups.end(),
                                       [&](const Group& g) {
                                           for (const Part& p : scene_.parts) if (p.groupId == g.id) return false;
                                           return true;
                                       }),
                        scene_.groups.end());
    clearSelection();
    markDirty();
}

void App::copySelection() {
    clipboard_.clear();
    clipboardGroups_.clear();
    for (int i : selection_) {
        clipboard_.push_back(scene_.parts[i]);
        if (const Group* g = scene_.findGroup(scene_.parts[i].groupId)) {
            bool have = false;
            for (const Group& c : clipboardGroups_) have = have || c.id == g->id;
            if (!have) clipboardGroups_.push_back(*g);
        }
    }
    if (!clipboard_.empty()) toast("Copied " + std::to_string(clipboard_.size()) + " part(s)");
}

void App::pasteClipboard() {
    if (clipboard_.empty()) return;
    std::map<int, int> remap;
    for (const Group& g : clipboardGroups_) {
        Group n = g;
        n.id = scene_.nextGroupId++;
        n.name = g.name + " copy";
        scene_.groups.push_back(n);
        remap[g.id] = n.id;
    }
    // Offset the copy by its own width along X so it lands beside the original.
    Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
    for (const Part& p : clipboard_) {
        const Vec3 he = shapeHalfExtents(p);
        lo = vmin(lo, p.position - he);
        hi = vmax(hi, p.position + he);
    }
    float dx = (hi.x - lo.x) * 1.1f;
    if (snap_) dx = std::ceil(dx / snapSize_) * snapSize_;
    clearSelection();
    for (Part p : clipboard_) {
        p.position.x += dx;
        if (p.groupId >= 0) p.groupId = remap.count(p.groupId) ? remap[p.groupId] : -1;
        selection_.push_back(addPart(p, false));
    }
    // Shift the clipboard so repeated pastes walk along +X.
    for (Part& p : clipboard_) p.position.x += dx;
    markDirty();
}

void App::duplicateSelection() {
    copySelection();
    pasteClipboard();
}

void App::groupSelection() {
    if (selection_.size() < 1) return;
    Group g;
    g.id = scene_.nextGroupId++;
    g.name = "Group " + std::to_string(g.id);
    g.welded = true;
    scene_.groups.push_back(g);
    for (int i : selection_) scene_.parts[i].groupId = g.id;
    activeGroup_ = g.id;
    toast("Grouped " + std::to_string(selection_.size()) + " part(s): members now build as one bonded object");
    markDirty();
}

void App::ungroupSelection() {
    std::vector<int> groups;
    for (int i : selection_)
        if (scene_.parts[i].groupId >= 0) groups.push_back(scene_.parts[i].groupId);
    for (Part& p : scene_.parts)
        if (std::find(groups.begin(), groups.end(), p.groupId) != groups.end()) p.groupId = -1;
    scene_.groups.erase(std::remove_if(scene_.groups.begin(), scene_.groups.end(),
                                       [&](const Group& g) { return std::find(groups.begin(), groups.end(), g.id) != groups.end(); }),
                        scene_.groups.end());
    activeGroup_ = -1;
    markDirty();
}

void App::splitSelection(int count) {
    if (selection_.empty()) return;
    std::vector<int> sel = selection_;
    std::sort(sel.rbegin(), sel.rend());
    std::vector<Part> added;
    int made = 0;
    for (int i : sel) {
        const Part src = scene_.parts[i];
        if (count <= 0) { // "all parts": every unit becomes loose (no bonds), the object stays in place
            scene_.parts[i].loose = true;
            scene_.parts[i].name = src.name + " (all units loose)";
            continue;
        }
        Group g;
        g.id = scene_.nextGroupId++;
        g.name = src.name + " sections";
        g.welded = true; // sections still bond to each other; untick "welded" to make them separable
        if (const Group* og = scene_.findGroup(src.groupId)) { g.sleepUntilHit = og->sleepUntilHit; g.driven = og->driven; g.driveVelocity = og->driveVelocity; }
        g.sleepUntilHit = g.sleepUntilHit || src.sleepUntilHit;
        scene_.groups.push_back(g);
        std::vector<Part> parts = splitPart(src, count);
        for (Part& p : parts) p.groupId = g.id;
        made += (int)parts.size();
        scene_.parts.erase(scene_.parts.begin() + i);
        added.insert(added.end(), parts.begin(), parts.end());
    }
    clearSelection();
    for (const Part& p : added) selection_.push_back(addPart(p, false));
    toast(count <= 0 ? "Converted to loose units" : "Split into " + std::to_string(made) + " sections");
    markDirty();
}

void App::addSectionToSelection(PartRole role) {
    if (selection_.empty()) return;
    const Part& host = scene_.parts[selection_[0]];
    Part s;
    s.role = role;
    s.shape = ShapeKind::Box;
    s.name = role == PartRole::Void ? "Void (cut-out)" : "Section";
    s.material = role == PartRole::Void ? host.material : "Copper (OFHC)";
    s.size = shapeHalfExtents(host);
    s.position = host.position;
    s.rotationDeg = host.rotationDeg;
    s.groupId = host.groupId;
    addPart(s);
}

void App::selectPart(int index, bool additive) {
    if (!additive) selection_.clear();
    auto it = std::find(selection_.begin(), selection_.end(), index);
    if (it != selection_.end()) { if (additive) selection_.erase(it); }
    else selection_.push_back(index);
    activeGroup_ = (index >= 0 && index < (int)scene_.parts.size()) ? scene_.parts[index].groupId : -1;
}

void App::selectGroup(int groupId, bool additive) {
    if (!additive) selection_.clear();
    for (int i = 0; i < (int)scene_.parts.size(); ++i)
        if (scene_.parts[i].groupId == groupId && !isSelected(i)) selection_.push_back(i);
    activeGroup_ = groupId;
}

void App::clearSelection() { selection_.clear(); activeGroup_ = -1; }
bool App::isSelected(int index) const { return std::find(selection_.begin(), selection_.end(), index) != selection_.end(); }
std::vector<int> App::selectedIndices() const { return selection_; }

Vec3 App::selectionCenter() const {
    Vec3 c(0, 0, 0);
    if (selection_.empty()) return c;
    for (int i : selection_) c += scene_.parts[i].position;
    return c / float(selection_.size());
}

void App::applyMaterialToSelection(const std::string& material) {
    for (int i : selection_) scene_.parts[i].material = material;
    markDirty();
}

void App::importObj(const std::string& path, const std::string& groupName) {
    auto f = loadObjCached(path);
    if (!f->error.empty()) { toast("OBJ import failed: " + f->error); return; }
    Group g;
    g.id = scene_.nextGroupId++;
    g.name = groupName;
    g.welded = true;
    scene_.groups.push_back(g);
    clearSelection();
    int unknown = 0;
    for (const MeshObject& o : f->objects) {
        Part p;
        p.name = o.name;
        p.shape = ShapeKind::Mesh;
        p.meshPath = path;
        p.meshObject = o.name;
        p.material = db_.find(o.material) >= 0 ? o.material : "RHA Steel";
        if (db_.find(o.material) < 0) ++unknown;
        p.position = o.center;
        p.size = {1, 1, 1};
        p.groupId = g.id;
        selection_.push_back(addPart(p, false));
    }
    activeGroup_ = g.id;
    updateRenderScale(true);
    fitView();
    toast("Imported " + std::to_string(f->objects.size()) + " objects from " + fs::path(path).filename().string() +
          (unknown ? " (" + std::to_string(unknown) + " unknown materials -> RHA Steel)" : ""));
}


void App::updateRenderScale(bool force) {
    Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
    for (const Part& p : scene_.parts) {
        const Vec3 he = vabs(partRotation(p) * shapeHalfExtents(p));
        lo = vmin(lo, p.position - he);
        hi = vmax(hi, p.position + he);
    }
    if (scene_.hasProjectile) {
        const float L = std::max(scene_.projectile.length, scene_.projectile.diameter);
        lo = vmin(lo, Vec3(-L, -L, -L));
        hi = vmax(hi, Vec3(L, L, L));
    }
    if (lo.x > hi.x) { lo = Vec3(-1, 0, -1); hi = Vec3(1, 1, 1); }
    const float extent = std::max(1e-10f, length(hi - lo));
    const float wanted = 2.f / extent;
    if (force || wanted > renderScale_ * 8.f || wanted < renderScale_ / 8.f) {
        renderScale_ = wanted;
        renderOrigin_ = Vec3((lo.x + hi.x) * 0.5f, 0.f, (lo.z + hi.z) * 0.5f);
        meshCache_.clear();
    }
}

void App::fitView() {
    Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
    for (const Part& p : scene_.parts) {
        const Vec3 he = vabs(partRotation(p) * shapeHalfExtents(p));
        lo = vmin(lo, p.position - he);
        hi = vmax(hi, p.position + he);
    }
    if (lo.x > hi.x) { lo = Vec3(-1, 0, -1); hi = Vec3(1, 1, 1); }
    const Vec3 c = toRender((lo + hi) * 0.5f);
    cam_.target = {c.x, c.y, c.z};
    cam_.distance = std::max(0.5f, length(hi - lo) * renderScale_ * 2.2f);
}

void App::focusSelection() {
    if (selection_.empty()) { fitView(); return; }
    Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
    for (int i : selection_) {
        const Part& p = scene_.parts[i];
        const Vec3 he = vabs(partRotation(p) * shapeHalfExtents(p));
        lo = vmin(lo, p.position - he);
        hi = vmax(hi, p.position + he);
    }
    const Vec3 c = toRender((lo + hi) * 0.5f);
    cam_.target = {c.x, c.y, c.z};
    cam_.distance = std::max(0.05f, length(hi - lo) * renderScale_ * 1.8f);
}

const LocalMesh& App::localMesh(const Part& p) {
    char key[512];
    std::snprintf(key, sizeof key, "%d|%.6g,%.6g,%.6g|%d|%.6g,%.6g,%.6g|%.6g,%.6g,%.6g|%s|%s", (int)p.shape, p.size.x,
                  p.size.y, p.size.z, (int)p.clipped, p.clipMin.x, p.clipMin.y, p.clipMin.z, p.clipMax.x, p.clipMax.y,
                  p.clipMax.z, p.meshPath.c_str(), p.meshObject.c_str());
    auto it = meshCache_.find(key);
    if (it != meshCache_.end()) return it->second;
    if (meshCache_.size() > 4000) {
        for (auto& kv : meshCache_)
            if (kv.second.gpuMesh >= 0) renderer_->destroyMesh(kv.second.gpuMesh);
        meshCache_.clear();
    }
    LocalMesh m;
    primitiveMesh(p, m);
    if (p.clipped) clipMesh(m, p.clipMin, p.clipMax);
    m.bmin = Vec3(1e30f, 1e30f, 1e30f);
    m.bmax = -m.bmin;
    for (const Vec3& v : m.verts) { m.bmin = vmin(m.bmin, v); m.bmax = vmax(m.bmax, v); }
    if ((p.clipped || p.shape == ShapeKind::Mesh) && !m.idx.empty()) {
        std::vector<MeshVertex> mv;
        mv.reserve(m.verts.size());
        for (size_t t = 0; t + 2 < m.idx.size(); t += 3) {
            const Vec3 a = m.verts[m.idx[t]], b = m.verts[m.idx[t + 1]], c = m.verts[m.idx[t + 2]];
            const Vec3 n = normalize(cross(b - a, c - a));
            for (const Vec3& v : {a, b, c}) mv.push_back({v.x, v.y, v.z, n.x, n.y, n.z});
        }
        std::vector<uint32_t> idx(mv.size());
        for (uint32_t k = 0; k < idx.size(); ++k) idx[k] = k;
        m.gpuMesh = renderer_->createMesh(mv, idx);
    }
    return meshCache_.emplace(key, std::move(m)).first->second;
}

static XMMATRIX shapeScaling(const Part& p) {
    switch (p.shape) {
    case ShapeKind::Box:
    case ShapeKind::Wedge: return XMMatrixScaling(p.size.x, p.size.y, p.size.z);
    case ShapeKind::Cylinder:
    case ShapeKind::Tube:
    case ShapeKind::Cone: return XMMatrixScaling(p.size.x, p.size.x, p.size.z);
    case ShapeKind::Sphere: return XMMatrixScaling(p.size.x, p.size.x, p.size.x);
    default: return XMMatrixIdentity();
    }
}

DirectX::XMFLOAT4X4 App::partWorldMatrix(const Part& p) const {
    const Vec3 t = toRender(p.position);
    const XMMATRIX M = shapeScaling(p) * rotationRows(partRotation(p)) *
                       XMMatrixScaling(renderScale_, renderScale_, renderScale_) * XMMatrixTranslation(t.x, t.y, t.z);
    XMFLOAT4X4 out;
    XMStoreFloat4x4(&out, M);
    return out;
}

int App::pickPart(float mx, float my) {
    XMFLOAT3 o, d;
    cam_.ray(mx, my, (float)renderer_->width(), (float)renderer_->height(), o, d);
    const Vec3 ro = fromRender({o.x, o.y, o.z});
    const Vec3 rd = normalize(Vec3(d.x, d.y, d.z));
    int best = -1;
    float bestT = 1e30f;
    for (int i = 0; i < (int)scene_.parts.size(); ++i) {
        const Part& p = scene_.parts[i];
        if (!p.visible) continue;
        const Mat3 Rt = partRotation(p).transposed();
        const Vec3 lo = Rt * (ro - p.position), ld = Rt * rd;
        const LocalMesh& m = localMesh(p);
        // slab test on the local bounds first
        float t0 = 0, t1 = 1e30f;
        bool miss = false;
        for (int a = 0; a < 3 && !miss; ++a) {
            if (std::fabs(ld[a]) < 1e-20f) { if (lo[a] < m.bmin[a] || lo[a] > m.bmax[a]) miss = true; continue; }
            float ta = (m.bmin[a] - lo[a]) / ld[a], tb = (m.bmax[a] - lo[a]) / ld[a];
            if (ta > tb) std::swap(ta, tb);
            t0 = std::max(t0, ta);
            t1 = std::min(t1, tb);
            if (t0 > t1) miss = true;
        }
        if (miss || t0 > bestT) continue;
        for (size_t t = 0; t + 2 < m.idx.size(); t += 3) {
            float th;
            if (rayTriangle(lo, ld, m.verts[m.idx[t]], m.verts[m.idx[t + 1]], m.verts[m.idx[t + 2]], th) && th < bestT) {
                bestT = th;
                best = i;
            }
        }
    }
    return best;
}

// ---------------------------------------------------------------------------
// Simulation lifecycle
// ---------------------------------------------------------------------------
std::string App::replayDirectory() const {
    std::error_code ec;
    fs::create_directories("replays", ec);
    return "replays";
}

void App::startBuild(AfterBuild after, int levelOverride) {
    if (state_ == WorldState::Building || state_ == WorldState::Precomputing) return;
    if (buildThread_.joinable()) buildThread_.join();
    afterBuild_ = after;
    SimSettings set = scene_.settings;
    if (levelOverride > -1000) set.level = levelOverride;
    if (after == AfterBuild::Preview) set.level = std::max(set.level, Simulation::autoLevel(scene_, db_, 40000));
    buildDone_ = false;
    buildProgress_ = 0.f;
    buildError_.clear();
    buildResult_.reset();
    state_ = WorldState::Building;
    const Scene scene = scene_;
    const MaterialDB db = db_;
    buildThread_ = std::thread([this, scene, db, set] {
        auto sim = std::make_unique<Simulation>();
        std::string err;
        if (sim->build(scene, db, set, err, &buildProgress_)) buildResult_ = std::move(sim);
        else buildError_ = err;
        buildDone_ = true;
    });
}

void App::pollBuild() {
    if (state_ != WorldState::Building || !buildDone_) return;
    buildThread_.join();
    if (!buildResult_) {
        toast("Build failed: " + buildError_, 8.f);
        state_ = WorldState::Edit;
        return;
    }
    const auto& sh = buildResult_->shot();
    if (sh.valid && sh.hit && sh.firstMaterial >= 0) {
        const ProjectileDef& d = scene_.projectile;
        const int pm = db_.find(d.material);
        if (pm >= 0)
            estimate_ = estimatePenetration(db_[pm], buildResult_->materials()[sh.firstMaterial], d.velocity,
                                            d.kind == ProjectileKind::CoredShot ? d.coreLength : d.length);
    }
    toast(buildResult_->report().summary);
    switch (afterBuild_) {
    case AfterBuild::Precompute: startPrecompute(std::move(buildResult_)); break;
    case AfterBuild::Preview:
        sim_ = std::move(buildResult_);
        previewParticles_ = true;
        state_ = WorldState::Edit;
        break;
    case AfterBuild::Live:
    default:
        sim_ = std::move(buildResult_);
        state_ = WorldState::Live;
        livePlaying_ = true;
        liveStopTime_ = sim_->autoStopTime();
        break;
    }
}

void App::startLive() { startBuild(AfterBuild::Live); }

void App::stopSimulation() {
    if (job_) { job_->cancel(); job_.reset(); }
    if (buildThread_.joinable()) buildThread_.join();
    sim_.reset();
    replay_.reset();
    replayIndex_ = -1;
    previewParticles_ = false;
    livePlaying_ = false;
    state_ = WorldState::Edit;
}

void App::advanceLive(float) {
    if (state_ != WorldState::Live || !sim_ || !livePlaying_) return;
    const auto t0 = std::chrono::steady_clock::now();
    int steps = 0;
    while (true) {
        sim_->step();
        ++steps;
        if (liveStopTime_ > 0 && sim_->time() >= liveStopTime_) { livePlaying_ = false; toast("Reached the stop time"); break; }
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (ms > liveBudgetMs_) break;
    }
    sim_->computeStats();
    sim_->recordHistory();
}

void App::startPrecompute(std::unique_ptr<Simulation> sim) {
    char name[256];
    const std::time_t t = std::time(nullptr);
    std::tm tm{};
    localtime_s(&tm, &t);
    std::string base = scene_.name;
    for (char& c : base) if (!std::isalnum((unsigned char)c)) c = '_';
    std::snprintf(name, sizeof name, "%s/%s_%04d%02d%02d_%02d%02d%02d.armorreplay", replayDirectory().c_str(),
                  base.c_str(), tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec);
    PrecomputeJob::Params params;
    params.duration = precomputeDuration_;
    params.frames = precomputeFrames_;
    params.path = name;
    job_ = std::make_unique<PrecomputeJob>();
    std::string err;
    if (!job_->start(std::move(sim), params, err)) {
        toast("Precompute unavailable (" + err + "); running live instead.", 6.f);
        sim_ = job_->takeSimulation();
        job_.reset();
        if (sim_) {
            state_ = WorldState::Live;
            livePlaying_ = true;
            liveStopTime_ = precomputeDuration_;
        } else {
            state_ = WorldState::Edit;
        }
        return;
    }
    state_ = WorldState::Precomputing;
}

void App::pollPrecompute() {
    if (state_ != WorldState::Precomputing || !job_ || !job_->finished()) return;
    const bool ok = job_->succeeded();
    const std::string path = job_->path();
    const std::string err = job_->error();
    sim_ = job_->takeSimulation();
    job_.reset();
    if (ok && openReplay(path)) {
        recentReplays_.insert(recentReplays_.begin(), path);
        toast("Precompute finished: " + path);
        if (automating_ && replay_) {
            const int last = replay_->frameCount() - 1;
            const int f = auto_.showReplayFrame >= 0 ? std::min(auto_.showReplayFrame, last) : last;
            replayCursor_ = float(f);
            loadReplayFrame(f);
        }
    } else {
        toast("Precompute stopped: " + err, 8.f);
        state_ = sim_ ? WorldState::Live : WorldState::Edit;
        livePlaying_ = false;
    }
}

bool App::openReplay(const std::string& path) {
    auto r = std::make_unique<ReplayReader>();
    std::string err;
    if (!r->open(path, err)) { toast("Cannot open replay: " + err); return false; }
    replay_ = std::move(r);
    replayIndex_ = -1;
    replayCursor_ = 0.f;
    replayPlaying_ = false;
    state_ = WorldState::Replay;
    loadReplayFrame(0);
    return true;
}

void App::loadReplayFrame(int index) {
    if (!replay_ || replay_->frameCount() == 0) return;
    index = std::clamp(index, 0, replay_->frameCount() - 1);
    if (index == replayIndex_) return;
    std::string err;
    if (replay_->readFrame(index, replayFrame_, err)) replayIndex_ = index;
    else toast("Replay frame read failed: " + err);
}

void App::advanceReplay(float frameDt) {
    if (state_ != WorldState::Replay || !replay_ || !replayPlaying_) return;
    const int n = replay_->frameCount();
    replayCursor_ += frameDt * replayFps_;
    if (replayCursor_ >= n - 1) {
        if (replayLoop_) replayCursor_ = 0.f;
        else { replayCursor_ = float(n - 1); replayPlaying_ = false; }
    }
    loadReplayFrame((int)replayCursor_);
}

void App::demolishAtCursor(float mx, float my, bool heat) {
    if (!sim_ || state_ != WorldState::Live) return;
    XMFLOAT3 o, d;
    cam_.ray(mx, my, (float)renderer_->width(), (float)renderer_->height(), o, d);
    const Vec3 ro = fromRender({o.x, o.y, o.z}), rd = normalize(Vec3(d.x, d.y, d.z));
    const ParticleStore& s = sim_->store();
    float best = 1e30f;
    Vec3 hit;
    for (size_t i = 0; i < s.size(); ++i) {
        if (s.flags[i] & PF_DEAD) continue;
        const Vec3 rel = s.pos[i] - ro;
        const float t = dot(rel, rd);
        if (t <= 0 || t > best) continue;
        const float d2 = length2(rel - rd * t);
        const float r = s.radius[i];
        if (d2 < r * r) { best = t; hit = s.pos[i]; }
    }
    if (best >= 1e29f) return;
    const Vec3 he(demolishRadius_, demolishRadius_, demolishRadius_);
    const size_t n = heat ? sim_->heatBox(hit, he, Mat3{}, heatTemperature_) : sim_->demolishBox(hit, he, Mat3{});
    toast((heat ? "Heated " : "Removed ") + std::to_string(n) + " particles");
}

// ---------------------------------------------------------------------------
// Frame
// ---------------------------------------------------------------------------
void App::frame(float dt) {
    pollBuild();
    pollPrecompute();
    if (ImGui::IsKeyPressed(ImGuiKey_F12)) {
        char name[128];
        const std::time_t t = std::time(nullptr);
        std::tm tm{};
        localtime_s(&tm, &t);
        std::snprintf(name, sizeof name, "screenshots/armorsim_%04d%02d%02d_%02d%02d%02d.png", tm.tm_year + 1900,
                      tm.tm_mon + 1, tm.tm_mday, tm.tm_hour, tm.tm_min, tm.tm_sec);
        capturePath_ = name;
        captureRequested_ = true;
    }
    if (automating_ && !captureRequested_ && state_ != WorldState::Building && state_ != WorldState::Precomputing &&
        ++autoFrames_ >= auto_.frames) {
        capturePath_ = auto_.screenshot;
        captureRequested_ = true;
    }
    for (Toast& t : toasts_) t.time -= dt;
    toasts_.erase(std::remove_if(toasts_.begin(), toasts_.end(), [](const Toast& t) { return t.time <= 0; }), toasts_.end());

    if (mode_ == AppMode::Circuitry) {
        drawMenuBar();
        const float top = ImGui::GetFrameHeight();
        const ImVec2 size = ImGui::GetIO().DisplaySize;
        circuit_->draw(0, top, size.x, size.y - top);
        drawStatusToasts();
        renderer_->beginFrame();
        return;
    }
    advanceLive(dt);
    advanceReplay(dt);
    drawUI();
    handleShortcuts();
    handleViewportInput();
    render();
}

// ---------------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------------
void App::buildViewData(ViewData& v) {
    v = ViewData{};
    if (state_ == WorldState::Replay && replay_ && replayIndex_ >= 0) {
        const ReplayHeader& h = replay_->header();
        const ReplayFrame& f = replayFrame_;
        v.n = std::min<size_t>(h.particles, f.pos.size());
        v.pos = f.pos.data();
        v.temp = f.temp.empty() ? nullptr : f.temp.data();
        v.phase = f.phase.empty() ? nullptr : f.phase.data();
        v.damage = f.damage.empty() ? nullptr : f.damage.data();
        v.speed = f.speed.empty() ? nullptr : f.speed.data();
        v.plastic = f.plasticStrain.empty() ? nullptr : f.plasticStrain.data();
        v.pressure = f.pressure.empty() ? nullptr : f.pressure.data();
        v.potential = f.potential.empty() ? nullptr : f.potential.data();
        v.current = f.currentDensity.empty() ? nullptr : f.currentDensity.data();
        v.flags = f.flags.empty() ? nullptr : f.flags.data();
        v.mat = h.mat.data();
        v.part = h.part.data();
        v.radius = h.radius.data();
        v.materials = &h.materials;
        v.spacing = h.spacing;
        v.groundY = h.groundY;
        v.groundOn = h.groundOn;
        v.shot = &h.shot;
        return;
    }
    if (!sim_) return;
    const ParticleStore& s = sim_->store();
    const size_t n = s.size();
    v.n = n;
    v.pos = s.pos.data();
    v.temp = s.temp.data();
    v.phase = s.melt.data();
    v.plastic = s.epsP.data();
    v.flags = s.flags.data();
    v.awake = s.awake.data();
    v.mat = s.mat.data();
    v.part = s.part.data();
    v.radius = s.radius.data();
    v.materials = &sim_->materials();
    v.spacing = sim_->spacing();
    v.groundY = sim_->groundY();
    v.groundOn = sim_->settings().groundPlane;
    v.shot = &sim_->shot();
    if (sim_->electric()) { v.potential = s.potential.data(); v.current = s.currentDensity.data(); }
    // Derived channels only when the colour mode needs them.
    const ColorMode cm = disp_.colorMode;
    if (cm == ColorMode::Damage || cm == ColorMode::MaterialHeat) {
        scratchDamage_.resize(n);
        const bool atomicLike = sim_->level() <= 0;
        parallelChunks((int)n, 8192, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) {
                const float total = atomicLike ? float(s.coord0[i]) : float(s.bCount[i]);
                const float broken = total > 0 ? clampf(1.f - s.intact[i] / total, 0.f, 1.f) : 0.f;
                // continuum damage (advanced models) shows as well: 0.5 = fully damaged but still bonded
                const float D = i < s.damage.size() ? 0.5f * s.damage[i] : 0.f;
                scratchDamage_[i] = std::max(broken, D);
            }
        });
        v.damage = scratchDamage_.data();
    }
    if (cm == ColorMode::Velocity) {
        scratchSpeed_.resize(n);
        parallelChunks((int)n, 8192, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) scratchSpeed_[i] = length(s.vel[i]);
        });
        v.speed = scratchSpeed_.data();
    }
    if (cm == ColorMode::Pressure && !sim_->matConsts().empty()) {
        scratchPressure_.resize(n);
        const auto& mc = sim_->matConsts();
        parallelChunks((int)n, 8192, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) scratchPressure_[i] = -mc[s.mat[i]].K * s.theta[i];
        });
        v.pressure = scratchPressure_.data();
    }
}

void App::fillParticles(const ViewData& v) {
    gpu_.resize(v.n);
    if (v.n == 0) return;
    const ColorMode cm = disp_.colorMode;
    const float lnMin = std::log(std::max(1.f, disp_.tempMin)), lnMax = std::log(std::max(disp_.tempMin + 1.f, disp_.tempMax));
    float vmax = 1.f;
    if (cm == ColorMode::Velocity && v.speed) {
        vmax = v.shot && v.shot->velocity > 0 ? v.shot->velocity : 0.f;
        if (vmax <= 0) for (size_t i = 0; i < v.n; ++i) vmax = std::max(vmax, v.speed[i]);
        vmax = std::max(vmax, 1e-6f);
    }
    float pmax = 1e9f, phimax = 1.f, jmax = 1.f;
    if (cm == ColorMode::Pressure && v.pressure) { pmax = 1.f; for (size_t i = 0; i < v.n; i += 7) pmax = std::max(pmax, std::fabs(v.pressure[i])); }
    if (cm == ColorMode::Potential && v.potential) { phimax = 1e-9f; for (size_t i = 0; i < v.n; i += 3) phimax = std::max(phimax, std::fabs(v.potential[i])); }
    if (cm == ColorMode::Current && v.current) { jmax = 1e-9f; for (size_t i = 0; i < v.n; i += 3) jmax = std::max(jmax, v.current[i]); }
    const float scale = renderScale_ * disp_.particleScale;
    const std::vector<Material>& mats = *v.materials;
    parallelChunks((int)v.n, 4096, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            GPUParticle& g = gpu_[i];
            const Vec3 p = toRender(v.pos[i]);
            g.x = p.x; g.y = p.y; g.z = p.z;
            g.radius = v.radius[i] * scale;
            g.glowT = 0.f;
            const uint8_t f = v.flags ? v.flags[i] : 0;
            const bool proj = (f & PF_PROJECTILE) != 0;
            if ((f & PF_DEAD) || (proj && disp_.hideProjectile) || (!proj && disp_.hideTargets)) { g.color = 0; continue; }
            const Material& m = mats[v.mat[i]];
            float r = m.color[0], gg = m.color[1], bb = m.color[2];
            const float T = v.temp ? v.temp[i] : 293.f;
            switch (cm) {
            case ColorMode::MaterialHeat: {
                const float dmg = v.damage ? v.damage[i] : 0.f;
                const float k = 1.f - 0.45f * dmg;
                r *= k; gg *= k; bb *= k;
                if (f & PF_ELECTRON) { r = 0.3f; gg = 0.8f; bb = 1.f; if (f & PF_SPINUP) { r = 1.f; gg = 0.4f; bb = 0.9f; } }
                g.glowT = T;
                break;
            }
            case ColorMode::Temperature: inferno((std::log(std::max(1.f, T)) - lnMin) / (lnMax - lnMin), r, gg, bb); break;
            case ColorMode::Damage: {
                const float dmg = v.damage ? v.damage[i] : 0.f;
                r = std::min(1.f, 2.f * dmg); gg = std::min(1.f, 2.f * (1.f - dmg)) * 0.85f; bb = 0.15f;
                break;
            }
            case ColorMode::Velocity: viridis(v.speed ? v.speed[i] / vmax : 0.f, r, gg, bb); break;
            case ColorMode::PlasticStrain: inferno(v.plastic ? std::sqrt(std::min(1.f, v.plastic[i])) : 0.f, r, gg, bb); break;
            case ColorMode::Pressure: diverging(v.pressure ? v.pressure[i] / pmax : 0.f, r, gg, bb); break;
            case ColorMode::Phase: {
                const float ph = v.phase ? v.phase[i] : 0.f;
                if (ph >= 1.5f) { r = 0.9f; gg = 0.3f; bb = 0.9f; }
                else if (ph >= 0.5f) { r = 1.f; gg = 0.55f; bb = 0.1f; }
                else { r = 0.55f; gg = 0.6f; bb = 0.68f; }
                break;
            }
            case ColorMode::Potential: diverging(v.potential ? v.potential[i] / phimax : 0.f, r, gg, bb); break;
            case ColorMode::Current: inferno(v.current ? std::log10(1.f + 9.f * v.current[i] / jmax) : 0.f, r, gg, bb); break;
            case ColorMode::PartId: {
                const uint32_t hsh = (v.part ? v.part[i] : 0) * 2654435761u;
                r = 0.3f + 0.7f * ((hsh >> 8) & 255) / 255.f; gg = 0.3f + 0.7f * ((hsh >> 16) & 255) / 255.f;
                bb = 0.3f + 0.7f * ((hsh >> 24) & 255) / 255.f;
                break;
            }
            case ColorMode::Awake: {
                const bool aw = v.awake ? v.awake[i] != 0 : true;
                if (!aw) { r *= 0.35f; gg *= 0.4f; bb = std::min(1.f, bb * 0.5f + 0.35f); }
                else { r = std::min(1.f, r * 1.2f + 0.2f); gg = std::min(1.f, gg * 1.1f); }
                break;
            }
            default: break;
            }
            g.color = packColor(r, gg, bb);
        }
    });
}

void App::drawEditorSolids() {
    solids_.clear();
    const uint32_t selColorTint = 0;
    (void)selColorTint;
    for (int i = 0; i < (int)scene_.parts.size(); ++i) {
        const Part& p = scene_.parts[i];
        if (!p.visible) continue;
        SolidInstance s;
        const int mi = db_.find(p.material);
        float c[3] = {0.6f, 0.6f, 0.6f};
        if (mi >= 0) for (int k = 0; k < 3; ++k) c[k] = db_[mi].color[k];
        float alpha = 1.f;
        if (p.role == PartRole::Section) alpha = 0.55f;
        if (p.role == PartRole::Void) { c[0] = 0.9f; c[1] = 0.2f; c[2] = 0.2f; alpha = 0.35f; }
        if (p.sleepUntilHit) for (float& x : c) x *= 0.9f;
        s.color = packColor(c[0], c[1], c[2], alpha);
        s.selected = isSelected(i);
        s.hovered = false;
        if (p.clipped || p.shape == ShapeKind::Mesh) {
            const LocalMesh& m = localMesh(p);
            if (m.gpuMesh < 0) continue;
            s.meshId = m.gpuMesh;
            const Vec3 t = toRender(p.position);
            XMStoreFloat4x4(&s.world, rotationRows(partRotation(p)) * XMMatrixScaling(renderScale_, renderScale_, renderScale_) *
                                          XMMatrixTranslation(t.x, t.y, t.z));
        } else {
            s.world = partWorldMatrix(p);
            static const PrimitiveKind kinds[] = {PrimitiveKind::Box, PrimitiveKind::Cylinder, PrimitiveKind::Sphere,
                                                  PrimitiveKind::Tube, PrimitiveKind::Cone, PrimitiveKind::Wedge};
            s.kind = kinds[(int)p.shape];
            s.tubeInnerRatio = p.size.x > 0 ? std::clamp(p.size.y / p.size.x, 0.02f, 0.98f) : 0.5f;
        }
        solids_.push_back(s);
    }

    // Projectile ghost on its flight line, nose just short of where the line enters the target.
    if (scene_.hasProjectile && disp_.showShotLine) {
        const ProjectileDef& d = scene_.projectile;
        const Mat3 F = shotFrame(d);
        const Vec3 right = F.column(0), up = F.column(1), dir = F.column(2);
        Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
        for (const Part& p : scene_.parts) {
            if (p.role == PartRole::Void) continue;
            const Vec3 he = vabs(partRotation(p) * shapeHalfExtents(p));
            lo = vmin(lo, p.position - he);
            hi = vmax(hi, p.position + he);
        }
        const bool haveTarget = lo.x <= hi.x;
        const Vec3 aim = (haveTarget ? (lo + hi) * 0.5f : Vec3()) + right * d.aimOffset.x + up * d.aimOffset.y;
        float sEnter = 0.f;
        bool hit = false;
        if (haveTarget) { // slab test of the flight line against the target bounds
            float t0 = -1e30f, t1 = 1e30f;
            hit = true;
            for (int a = 0; a < 3 && hit; ++a) {
                if (std::fabs(dir[a]) < 1e-9f) { hit = aim[a] >= lo[a] && aim[a] <= hi[a]; continue; }
                float ta = (lo[a] - aim[a]) / dir[a], tb = (hi[a] - aim[a]) / dir[a];
                if (ta > tb) std::swap(ta, tb);
                t0 = std::max(t0, ta);
                t1 = std::min(t1, tb);
                hit = t0 <= t1;
            }
            sEnter = t0;
        }
        const float L = d.kind == ProjectileKind::Sphere ? d.diameter : d.length;
        const float yaw = degToRad(d.yawDeg);
        const Mat3 Rb = frameFromForward(dir * std::cos(yaw) + right * std::sin(yaw));
        const Vec3 nose = aim + dir * (hit ? sEnter - 0.05f * L : -0.5f * L);
        const Vec3 origin = nose - Rb * Vec3(0, 0, 0.5f * L);
        static const PrimitiveKind kinds[] = {PrimitiveKind::Box, PrimitiveKind::Cylinder, PrimitiveKind::Sphere,
                                              PrimitiveKind::Tube, PrimitiveKind::Cone, PrimitiveKind::Wedge};
        for (const Part& p : projectileParts(d)) {
            if (p.shape == ShapeKind::Mesh) continue;
            SolidInstance s;
            const int mi = db_.find(p.material);
            const float* c = mi >= 0 ? db_[mi].color : nullptr;
            s.color = packColor(c ? c[0] : 0.6f, c ? c[1] : 0.6f, c ? c[2] : 0.6f, 0.85f);
            s.kind = kinds[(int)p.shape];
            const Vec3 t = toRender(origin + Rb * p.position);
            XMStoreFloat4x4(&s.world, shapeScaling(p) * rotationRows(Rb * partRotation(p)) *
                                          XMMatrixScaling(renderScale_, renderScale_, renderScale_) *
                                          XMMatrixTranslation(t.x, t.y, t.z));
            solids_.push_back(s);
        }
    }
    if (!solids_.empty()) renderer_->drawSolids(solids_.data(), (uint32_t)solids_.size());
}

void App::drawOverlays() {
    lines_.clear();
    auto line = [&](const Vec3& a, const Vec3& b, uint32_t col) {
        const Vec3 ra = toRender(a), rb = toRender(b);
        lines_.push_back({ra.x, ra.y, ra.z, col});
        lines_.push_back({rb.x, rb.y, rb.z, col});
    };
    auto boxLines = [&](const Vec3& c, const Vec3& size, const Mat3& R, uint32_t col) {
        const Vec3 h = size * 0.5f;
        Vec3 v[8];
        for (int k = 0; k < 8; ++k) v[k] = c + R * Vec3((k & 1) ? h.x : -h.x, (k & 2) ? h.y : -h.y, (k & 4) ? h.z : -h.z);
        const int e[12][2] = {{0, 1}, {2, 3}, {4, 5}, {6, 7}, {0, 2}, {1, 3}, {4, 6}, {5, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
        for (auto& ed : e) line(v[ed[0]], v[ed[1]], col);
    };
    const bool editing = state_ == WorldState::Edit || state_ == WorldState::Building;
    // Shot line and projectile ghost
    if (scene_.hasProjectile && disp_.showShotLine) {
        const ShotInfo* sh = sim_ ? &sim_->shot() : nullptr;
        if (state_ == WorldState::Replay && replay_) sh = &replay_->header().shot;
        Vec3 aim, dir = shotDirection(scene_.projectile);
        if (sh && sh->valid) { aim = sh->aim; dir = sh->dir; }
        else {
            Vec3 lo(1e30f, 1e30f, 1e30f), hi(-1e30f, -1e30f, -1e30f);
            for (const Part& p : scene_.parts) {
                const Vec3 he = vabs(partRotation(p) * shapeHalfExtents(p));
                lo = vmin(lo, p.position - he); hi = vmax(hi, p.position + he);
            }
            const Mat3 F = shotFrame(scene_.projectile);
            aim = (lo.x <= hi.x ? (lo + hi) * 0.5f : Vec3()) + F.column(0) * scene_.projectile.aimOffset.x +
                  F.column(1) * scene_.projectile.aimOffset.y;
        }
        const float L = std::max(scene_.projectile.length * 3.f, 2.f / renderScale_);
        line(aim - dir * L, aim + dir * L * 0.5f, packColor(1.f, 0.85f, 0.2f, 1.f));
        const float s = 0.03f / renderScale_;
        line(aim - Vec3(s, 0, 0), aim + Vec3(s, 0, 0), packColor(1, 0.3f, 0.2f));
        line(aim - Vec3(0, s, 0), aim + Vec3(0, s, 0), packColor(1, 0.3f, 0.2f));
    }
    if (editing) {
        for (int i : selection_) {
            const Part& p = scene_.parts[i];
            Vec3 lo, hi;
            shapeLocalBounds(p, lo, hi);
            boxLines(p.position + partRotation(p) * ((lo + hi) * 0.5f), hi - lo, partRotation(p), packColor(1.f, 0.6f, 0.1f));
        }
    }
    for (const ElectricComponent& c : scene_.electrics) {
        if (!c.enabled) continue;
        boxLines(c.posA, c.sizeA, Mat3{}, packColor(1.f, 0.25f, 0.2f));
        boxLines(c.posB, c.sizeB, Mat3{}, packColor(0.25f, 0.5f, 1.f));
        line(c.posA, c.posB, packColor(0.9f, 0.9f, 0.3f, 1.f));
    }
    if (scene_.cropEnabled) boxLines(scene_.cropCenter, scene_.cropSize, Mat3{}, packColor(0.3f, 1.f, 0.6f));
    if (sim_ && state_ == WorldState::Live)
        if (ElectricSolver* e = sim_->electric())
            for (const ArcSegment& a : e->arcs()) line(a.a, a.b, packColor(0.8f, 0.85f, 1.f));
    if (!lines_.empty()) renderer_->drawLines(lines_.data(), (uint32_t)lines_.size(), true);
}

void App::render() {
    renderer_->beginFrame();
    const float W = (float)renderer_->width(), H = (float)renderer_->height();
    ViewParams vp;
    XMStoreFloat4x4(&vp.view, cam_.view());
    XMStoreFloat4x4(&vp.proj, cam_.proj(W / std::max(1.f, H)));
    vp.eye = cam_.eye();
    vp.glowScale = disp_.glow;
    vp.colormapUnlit = (disp_.colorMode == ColorMode::MaterialHeat || disp_.colorMode == ColorMode::Awake) ? 0.f : 0.55f;
    vp.showGround = disp_.showGround;
    float groundY = 0.f;
    if (sim_ && state_ != WorldState::Edit) groundY = sim_->groundY();
    else if (state_ == WorldState::Replay && replay_) groundY = replay_->header().groundY;
    else {
        float ymin = 1e30f;
        for (const Part& p : scene_.parts) ymin = std::min(ymin, p.position.y - vabs(partRotation(p) * shapeHalfExtents(p)).y);
        groundY = scene_.autoGround ? (ymin < 1e29f ? ymin : 0.f) : scene_.groundY;
    }
    if (state_ == WorldState::Replay && replay_) groundY = replay_->header().groundY;
    vp.groundY = toRender(Vec3(0, groundY, 0)).y;
    // grid spacing: a round number in metres, about 1/40 of the view
    const double viewM = cam_.distance / renderScale_;
    double g = std::pow(10.0, std::floor(std::log10(std::max(1e-12, viewM / 20.0))));
    vp.gridSpacing = float(g * renderScale_);
    vp.groundExtent = cam_.distance * 30.f;
    if (disp_.crossSection) {
        Vec3 n(0, 0, 0);
        n[disp_.crossAxis] = disp_.crossFlip ? -1.f : 1.f;
        Vec3 center(0, 0, 0);
        if (sim_) center = (sim_->boundsMin() + sim_->boundsMax()) * 0.5f;
        else if (!scene_.parts.empty()) center = scene_.parts[0].position;
        Vec3 pt = center;
        pt[disp_.crossAxis] += disp_.crossOffset;
        const Vec3 rp = toRender(pt);
        vp.clipEnabled = true;
        vp.clipPlane = {n.x, n.y, n.z, -(n.x * rp.x + n.y * rp.y + n.z * rp.z)};
    }
    renderer_->setView(vp);
    renderer_->drawGround();

    const bool showParticles = state_ == WorldState::Live || state_ == WorldState::Replay ||
                               state_ == WorldState::Precomputing || (previewParticles_ && sim_);
    if (showParticles && !(state_ == WorldState::Precomputing)) {
        ViewData v;
        buildViewData(v);
        fillParticles(v);
        renderer_->setParticleCubes(disp_.cubes);
        if (!gpu_.empty()) renderer_->drawParticles(gpu_.data(), (uint32_t)gpu_.size());
    } else {
        drawEditorSolids();
    }
    drawOverlays();

    // Atomic viewer offscreen pass
    if (showAtomic_ && atomOffscreen_ >= 0) {
        renderer_->beginOffscreen(atomOffscreen_);
        std::string matName = materialSel_ < db_.size() ? db_[materialSel_].name : "RHA Steel";
        LatticeKind lk = LatticeKind::Auto;
        std::string basis;
        Vec3 cell{1, 1, 1};
        if (atomicTarget_ == 1 && !selection_.empty()) {
            const Part& p = scene_.parts[selection_[0]];
            matName = p.material;
            lk = p.lattice;
            basis = p.customBasis;
            cell = p.customCell;
        }
        const int mi = db_.find(matName);
        if (mi >= 0) {
            const Material& m = db_[mi];
            if (lk == LatticeKind::Auto) { lk = m.crystal; basis = m.crystalBasis; cell = m.crystalCell; }
            const LatticeDef lat = makeLattice(lk, basis, cell);
            if (lat.valid) {
                std::vector<GPUParticle> atoms;
                const float rv = 0.5f; // NN distance = 1 in viewer units
                const Vec3 cs = lat.cell;
                for (int k = 0; k < atomCells_; ++k)
                    for (int j = 0; j < atomCells_; ++j)
                        for (int i = 0; i < atomCells_; ++i)
                            for (const Vec3& b : lat.basis) {
                                const Vec3 p((i + b.x) * cs.x, (j + b.y) * cs.y, (k + b.z) * cs.z);
                                const Vec3 c = p - vmul(cs, Vec3(0.5f, 0.5f, 0.5f)) * float(atomCells_);
                                GPUParticle a{c.x, c.y, c.z, rv * 0.42f, packColor(m.color[0], m.color[1], m.color[2]), 0.f};
                                atoms.push_back(a);
                            }
                std::vector<LineVertex> bonds;
                for (size_t a = 0; a < atoms.size(); ++a)
                    for (size_t b = a + 1; b < atoms.size(); ++b) {
                        const float dx = atoms[a].x - atoms[b].x, dy = atoms[a].y - atoms[b].y, dz = atoms[a].z - atoms[b].z;
                        if (dx * dx + dy * dy + dz * dz < 1.0201f)
                            for (size_t q : {a, b}) bonds.push_back({atoms[q].x, atoms[q].y, atoms[q].z, packColor(0.75f, 0.8f, 0.9f)});
                    }
                // cell outline
                const Vec3 L = vmul(cs, Vec3(1, 1, 1)) * float(atomCells_) * 0.5f;
                for (int e = 0; e < 12; ++e) {
                    static const int E[12][2] = {{0, 1}, {2, 3}, {4, 5}, {6, 7}, {0, 2}, {1, 3}, {4, 6}, {5, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
                    for (int q = 0; q < 2; ++q) {
                        const int k = E[e][q];
                        bonds.push_back({(k & 1) ? L.x : -L.x, (k & 2) ? L.y : -L.y, (k & 4) ? L.z : -L.z, packColor(0.4f, 0.9f, 0.5f)});
                    }
                }
                ViewParams av;
                XMStoreFloat4x4(&av.view, atomCam_.view());
                XMStoreFloat4x4(&av.proj, atomCam_.proj(1.f));
                av.eye = atomCam_.eye();
                av.showGround = false;
                renderer_->setView(av);
                renderer_->setParticleCubes(false); // atoms read best as spheres
                renderer_->drawParticles(atoms.data(), (uint32_t)atoms.size());
                renderer_->setParticleCubes(disp_.cubes);
                renderer_->drawLines(bonds.data(), (uint32_t)bonds.size(), true);
            }
        }
        renderer_->bindBackBuffer();
    }
}
