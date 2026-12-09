// Direct3D 11 renderer implementation. See Renderer.h for conventions.
#include "Renderer.h"

#include <d3dcompiler.h>
#include <dxgi1_2.h>

#include <algorithm>
#include <cmath>
#include <cstring>

#pragma comment(lib, "d3d11.lib")
#pragma comment(lib, "dxgi.lib")
#pragma comment(lib, "d3dcompiler.lib")

using namespace DirectX;

namespace {

template <class T>
void safeRelease(T*& p) {
    if (p) {
        p->Release();
        p = nullptr;
    }
}

// Mirrors cbuffer FrameCB (register b0). Matrices are stored transposed.
struct FrameCB {
    XMFLOAT4X4 view;
    XMFLOAT4X4 proj;
    XMFLOAT4X4 viewProj;
    XMFLOAT4 eye;
    XMFLOAT4 lightDirW;
    XMFLOAT4 lightDirV;
    XMFLOAT4 upV;
    XMFLOAT4 clipPlane;
    XMFLOAT4 params;    // x clip enabled, y glow scale, z colormap unlit
    XMFLOAT4 ground;    // x groundY, y grid spacing, z extent
    XMFLOAT4 viewport;  // x w, y h, z 1/w, w 1/h
};
static_assert(sizeof(FrameCB) % 16 == 0, "FrameCB must be 16-byte aligned");

// Mirrors cbuffer ObjectCB (register b1).
struct ObjectCB {
    XMFLOAT4X4 world;    // transposed world
    XMFLOAT4X4 worldIT;  // transposed inverse-transpose of world
    XMFLOAT4 color;      // sRGB rgba
    XMFLOAT4 wireColor;  // sRGB rgba
};
static_assert(sizeof(ObjectCB) % 16 == 0, "ObjectCB must be 16-byte aligned");

XMFLOAT4 unpackRGBA(uint32_t c) {
    return XMFLOAT4((c & 255u) / 255.f, ((c >> 8) & 255u) / 255.f, ((c >> 16) & 255u) / 255.f,
                    ((c >> 24) & 255u) / 255.f);
}

const char* kShaderSource = R"HLSL(
cbuffer FrameCB : register(b0)
{
    float4x4 gView;
    float4x4 gProj;
    float4x4 gViewProj;
    float4 gEye;
    float4 gLightDirW;
    float4 gLightDirV;
    float4 gUpV;
    float4 gClipPlane;
    float4 gParams;
    float4 gGround;
    float4 gViewport;
};

cbuffer ObjectCB : register(b1)
{
    float4x4 gWorld;
    float4x4 gWorldIT;
    float4 gColor;
    float4 gWireColor;
};

float3 srgbToLinear(float3 c) { return pow(saturate(c), 2.2); }
float3 linearToSrgb(float3 c) { return pow(saturate(c), 1.0 / 2.2); }

float3 tonemap(float3 x)
{
    // Narkowicz ACES fit with a slight exposure lift so lit albedo stays close to its authored value.
    x *= 1.15;
    return saturate((x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14));
}

bool clipped(float3 p)
{
    return gParams.x > 0.5 && dot(p, gClipPlane.xyz) + gClipPlane.w > 0.0;
}

// Approximate blackbody chromaticity (Tanner Helland fit), returned in linear space.
float3 blackbodyColor(float T)
{
    float t = T / 100.0;
    float r, g, b;
    if (t <= 66.0)
    {
        r = 1.0;
        g = saturate(0.39008157876 * log(t) - 0.63184144378);
    }
    else
    {
        r = saturate(1.29293618606 * pow(max(t - 60.0, 1e-3), -0.1332047592));
        g = saturate(1.12989086089 * pow(max(t - 60.0, 1e-3), -0.0755148492));
    }
    if (t >= 66.0)      b = 1.0;
    else if (t <= 19.0) b = 0.0;
    else                b = saturate(0.54320678911 * log(t - 10.0) - 1.19625408914);
    return srgbToLinear(float3(r, g, b));
}

// Incandescent emission: invisible below ~700 K, dull red ~800-1000 K, orange ~1500 K,
// yellow-white beyond ~2500 K. Intensity rises steeply but is tonemapped afterwards.
float3 incandescence(float T)
{
    if (T < 700.0) return float3(0, 0, 0);
    float x = max((T - 700.0) / 300.0, 0.0);
    float I = 0.25 * pow(x, 1.4);
    return blackbodyColor(T) * I;
}

// Emission dominates reflected light on glowing material: fade the lit albedo as it heats up.
float reflectanceFade(float T, float glowScale)
{
    float x = max((T - 700.0) / 300.0, 0.0);
    return 1.0 - 0.8 * saturate(0.25 * pow(x, 1.4) * glowScale);
}

float3 shade(float3 albedoLin, float3 n, float3 l, float3 v, float3 up)
{
    float ndl = saturate(dot(n, l));
    float hemi = 0.5 + 0.5 * dot(n, up);
    float3 ambient = lerp(float3(0.10, 0.10, 0.11), float3(0.30, 0.32, 0.36), hemi);
    float3 h = normalize(l + v);
    float spec = pow(saturate(dot(n, h)), 48.0) * 0.25 * (ndl > 0.0 ? 1.0 : 0.0);
    return albedoLin * (ambient + ndl * float3(1.0, 0.97, 0.92) * 0.95) + spec;
}

// ---------------------------------------------------------------- particles
struct Particle
{
    float3 pos;
    float radius;
    uint color;
    float glowT;
};
StructuredBuffer<Particle> gParticles : register(t0);

struct PVOut
{
    float4 pos : SV_Position;
    float3 posV : TEXCOORD0;
    nointerpolation float3 centerV : TEXCOORD1;
    nointerpolation float radius : TEXCOORD2;
    nointerpolation float4 albedo : COLOR0;
    nointerpolation float glowT : TEXCOORD3;
};

float4 unpackColor(uint c)
{
    return float4(c & 255, (c >> 8) & 255, (c >> 16) & 255, (c >> 24) & 255) / 255.0;
}

PVOut ParticleVS(uint vid : SV_VertexID, uint iid : SV_InstanceID)
{
    Particle p = gParticles[iid];
    PVOut o;
    float4 col = unpackColor(p.color);
    float3 cv = mul(float4(p.pos, 1.0), gView).xyz;
    float d = length(cv);
    // Enlarge the billboard so the exact perspective silhouette (ray traced in the PS) fits.
    float k = (d > 2.0 * p.radius) ? 1.35 : 2.5;
    float2 corner = float2((vid & 1) ? 1.0 : -1.0, (vid & 2) ? 1.0 : -1.0);
    float3 v = cv + float3(corner * p.radius * k, 0.0);
    o.posV = v;
    o.centerV = cv;
    o.radius = p.radius;
    o.albedo = col;
    o.glowT = p.glowT;
    o.pos = mul(float4(v, 1.0), gProj);
    if (col.a <= 0.0 || p.radius <= 0.0 || clipped(p.pos))
        o.pos = float4(0.0, 0.0, -1.0, 1.0); // in front of the near plane -> clipped away
    return o;
}

struct PSOutDepth
{
    float4 color : SV_Target;
    float depth : SV_DepthLessEqual;
};

// Same layout as PVOut; conservative depth output requires a noperspective-centroid SV_Position.
struct PPIn
{
    noperspective centroid float4 pos : SV_Position;
    float3 posV : TEXCOORD0;
    nointerpolation float3 centerV : TEXCOORD1;
    nointerpolation float radius : TEXCOORD2;
    nointerpolation float4 albedo : COLOR0;
    nointerpolation float glowT : TEXCOORD3;
};

PSOutDepth ParticlePS(PPIn i)
{
    float3 dir = normalize(i.posV);
    float3 c = i.centerV;
    float b = dot(dir, c);
    float3 q = c - dir * b;                  // closest approach vector (precise for small spheres)
    float disc = i.radius * i.radius - dot(q, q);
    if (disc < 0.0) discard;
    float t = b - sqrt(disc);
    if (t <= 0.0) discard;
    float3 P = dir * t;
    float3 n = (P - c) / i.radius;
    float4 clipP = mul(float4(P, 1.0), gProj);

    PSOutDepth o;
    o.depth = min(clipP.z / clipP.w, i.pos.z); // never deeper than the rasterised billboard
    float3 albedo = srgbToLinear(i.albedo.rgb);
    float3 lit = shade(albedo, n, normalize(gLightDirV.xyz), normalize(-P), normalize(gUpV.xyz));
    lit = lerp(lit, albedo, saturate(gParams.z));
    float3 col = lit * reflectanceFade(i.glowT, gParams.y) + incandescence(i.glowT) * gParams.y;
    o.color = float4(linearToSrgb(tonemap(col)), 1.0);
    return o;
}

// ---------------------------------------------------------------- particles as cubes
// Each coarse particle stands for a cubic block of material, so drawing it as an
// axis-aligned cube (edge = 2 * radius = particle spacing) tiles into solid faces.
static const float3 kCubeNormal[6] = {float3(1, 0, 0), float3(-1, 0, 0), float3(0, 1, 0),
                                      float3(0, -1, 0), float3(0, 0, 1), float3(0, 0, -1)};
static const float2 kCubeQuad[6] = {float2(-1, -1), float2(1, -1), float2(-1, 1),
                                    float2(-1, 1), float2(1, -1), float2(1, 1)};

struct CVOut
{
    float4 pos : SV_Position;
    float3 wpos : TEXCOORD0;
    float2 uv : TEXCOORD1;
    nointerpolation float3 nrm : TEXCOORD2;
    nointerpolation float4 albedo : COLOR0;
    nointerpolation float glowT : TEXCOORD3;
};

CVOut CubeVS(uint vid : SV_VertexID, uint iid : SV_InstanceID)
{
    Particle p = gParticles[iid];
    CVOut o;
    uint face = vid / 6;
    float2 q = kCubeQuad[vid % 6];
    float3 n = kCubeNormal[face];
    float3 t = abs(n.x) > 0.5 ? float3(0, 1, 0) : float3(1, 0, 0);
    float3 b = cross(n, t);
    float3 w = p.pos + (n + t * q.x + b * q.y) * p.radius;
    float4 col = unpackColor(p.color);
    o.wpos = w;
    o.uv = q;
    o.nrm = n;
    o.albedo = col;
    o.glowT = p.glowT;
    o.pos = mul(float4(w, 1.0), gViewProj);
    if (col.a <= 0.0 || p.radius <= 0.0 || clipped(p.pos))
        o.pos = float4(0.0, 0.0, -1.0, 1.0);
    return o;
}

float4 CubePS(CVOut i) : SV_Target
{
    float3 albedo = srgbToLinear(i.albedo.rgb);
    float3 v = normalize(gEye.xyz - i.wpos);
    float3 lit = shade(albedo, i.nrm, normalize(gLightDirW.xyz), v, float3(0.0, 1.0, 0.0));
    lit = lerp(lit, albedo, saturate(gParams.z));
    // Faint darkening toward each face's border keeps the voxel granularity readable.
    float edge = max(abs(i.uv.x), abs(i.uv.y));
    lit *= 1.0 - 0.18 * smoothstep(0.82, 1.0, edge);
    float3 col = lit * reflectanceFade(i.glowT, gParams.y) + incandescence(i.glowT) * gParams.y;
    return float4(linearToSrgb(tonemap(col)), 1.0);
}

// ---------------------------------------------------------------- solids
struct SVIn
{
    float3 pos : POSITION;
    float3 nrm : NORMAL;
};
struct SVOut
{
    float4 pos : SV_Position;
    float3 wpos : TEXCOORD0;
    float3 nrm : TEXCOORD1;
};

SVOut SolidVS(SVIn v)
{
    SVOut o;
    float4 w = mul(float4(v.pos, 1.0), gWorld);
    o.wpos = w.xyz;
    o.pos = mul(w, gViewProj);
    o.nrm = mul(v.nrm, (float3x3)gWorldIT);
    return o;
}

float4 SolidPS(SVOut i) : SV_Target
{
    if (clipped(i.wpos)) discard;
    float3 n = normalize(i.nrm);
    float3 v = normalize(gEye.xyz - i.wpos);
    if (dot(n, v) < 0.0) n = -n; // two-sided lighting (winding/mirroring agnostic)
    float3 albedo = srgbToLinear(gColor.rgb);
    float3 lit = shade(albedo, n, normalize(gLightDirW.xyz), v, float3(0.0, 1.0, 0.0));
    return float4(linearToSrgb(tonemap(lit)), gColor.a);
}

float4 WirePS(SVOut i) : SV_Target
{
    if (clipped(i.wpos)) discard;
    return gWireColor;
}

// ---------------------------------------------------------------- lines
struct LVIn
{
    float3 pos : POSITION;
    float4 color : COLOR;
};
struct LVOut
{
    float4 pos : SV_Position;
    float4 color : COLOR;
};

LVOut LineVS(LVIn v)
{
    LVOut o;
    o.pos = mul(float4(v.pos, 1.0), gViewProj);
    o.color = v.color;
    return o;
}

float4 LinePS(LVOut i) : SV_Target
{
    return i.color;
}

// ---------------------------------------------------------------- sky
struct SkyOut
{
    float4 pos : SV_Position;
    float2 uv : TEXCOORD0;
};

SkyOut SkyVS(uint vid : SV_VertexID)
{
    SkyOut o;
    float2 uv = float2((vid << 1) & 2, vid & 2);
    o.uv = uv;
    o.pos = float4(uv * float2(2.0, -2.0) + float2(-1.0, 1.0), 0.0, 1.0);
    return o;
}

float4 SkyPS(SkyOut i) : SV_Target
{
    float t = saturate(i.uv.y); // 0 at the top of the screen, 1 at the bottom
    float3 top = float3(0.075, 0.09, 0.12);
    float3 horizon = float3(0.30, 0.32, 0.35);
    return float4(lerp(top, horizon, pow(t, 1.4)), 1.0);
}

// ---------------------------------------------------------------- ground
struct GOut
{
    float4 pos : SV_Position;
    float3 wpos : TEXCOORD0;
};

GOut GroundVS(uint vid : SV_VertexID)
{
    float2 c = float2((vid & 1) ? 1.0 : -1.0, (vid & 2) ? 1.0 : -1.0) * gGround.z;
    float3 w = float3(c.x, gGround.x, c.y);
    GOut o;
    o.wpos = w;
    o.pos = mul(float4(w, 1.0), gViewProj);
    return o;
}

float gridMask(float2 p, float spacing)
{
    float2 g = p / spacing;
    float2 fw = max(fwidth(g), 1e-6);
    float2 d = abs(frac(g - 0.5) - 0.5) / fw;
    float lineMask = 1.0 - saturate(min(d.x, d.y));
    float density = saturate(1.0 - max(fw.x, fw.y) * 2.5); // fade lines closer than ~2.5 px apart
    return lineMask * density;
}

float4 GroundPS(GOut i) : SV_Target
{
    float spacing = max(gGround.y, 1e-6);
    float2 p = i.wpos.xz;
    float minorMask = gridMask(p, spacing);
    float majorMask = gridMask(p, spacing * 10.0);
    float3 c = float3(0.105, 0.11, 0.12);
    c = lerp(c, float3(0.17, 0.18, 0.20), minorMask * 0.8);
    c = lerp(c, float3(0.27, 0.29, 0.32), majorMask);
    float2 fwA = max(fwidth(p), 1e-6);
    float axisX = 1.0 - saturate(abs(p.y) / (fwA.y * 1.5)); // z == 0 : X axis
    float axisZ = 1.0 - saturate(abs(p.x) / (fwA.x * 1.5)); // x == 0 : Z axis
    c = lerp(c, float3(0.62, 0.20, 0.20), axisX * 0.8);
    c = lerp(c, float3(0.20, 0.32, 0.66), axisZ * 0.8);
    float dist = length(i.wpos - gEye.xyz);
    float fog = saturate(dist / (gGround.z * 1.2));
    c = lerp(c, float3(0.28, 0.30, 0.33), fog * fog);
    return float4(c, 1.0);
}
)HLSL";

// ---------------------------------------------------------------- primitive mesh building
struct MeshBuilder {
    std::vector<MeshVertex> v;
    std::vector<uint32_t> idx;

    uint32_t vert(float x, float y, float z, float nx, float ny, float nz) {
        v.push_back({x, y, z, nx, ny, nz});
        return (uint32_t)v.size() - 1;
    }
    // Emits a triangle wound so that its geometric normal agrees with the vertex normals
    // (cross(b-a, c-a) along the outward normal -> clockwise seen from outside in LH space).
    void tri(uint32_t a, uint32_t b, uint32_t c) {
        const MeshVertex& A = v[a];
        const MeshVertex& B = v[b];
        const MeshVertex& C = v[c];
        float ux = B.px - A.px, uy = B.py - A.py, uz = B.pz - A.pz;
        float wx = C.px - A.px, wy = C.py - A.py, wz = C.pz - A.pz;
        float gx = uy * wz - uz * wy, gy = uz * wx - ux * wz, gz = ux * wy - uy * wx;
        float area2 = gx * gx + gy * gy + gz * gz;
        if (area2 < 1e-14f) return; // degenerate (sphere poles)
        float hx = A.nx + B.nx + C.nx, hy = A.ny + B.ny + C.ny, hz = A.nz + B.nz + C.nz;
        if (gx * hx + gy * hy + gz * hz < 0.f) std::swap(b, c);
        idx.push_back(a);
        idx.push_back(b);
        idx.push_back(c);
    }
    void quad(uint32_t a, uint32_t b, uint32_t c, uint32_t d) {
        tri(a, b, c);
        tri(a, c, d);
    }
};

constexpr float kTwoPi = 6.28318530718f;
constexpr int kRoundSegments = 48;

void buildBox(MeshBuilder& m) {
    struct Face { float n[3]; float u[3]; float w[3]; };
    const Face faces[6] = {
        {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}},  {{-1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
        {{0, 1, 0}, {1, 0, 0}, {0, 0, 1}},  {{0, -1, 0}, {1, 0, 0}, {0, 0, 1}},
        {{0, 0, 1}, {1, 0, 0}, {0, 1, 0}},  {{0, 0, -1}, {1, 0, 0}, {0, 1, 0}},
    };
    for (const Face& f : faces) {
        uint32_t ids[4];
        const float su[4] = {-0.5f, 0.5f, 0.5f, -0.5f};
        const float sw[4] = {-0.5f, -0.5f, 0.5f, 0.5f};
        for (int k = 0; k < 4; ++k) {
            float p[3];
            for (int a = 0; a < 3; ++a) p[a] = f.n[a] * 0.5f + f.u[a] * su[k] + f.w[a] * sw[k];
            ids[k] = m.vert(p[0], p[1], p[2], f.n[0], f.n[1], f.n[2]);
        }
        m.quad(ids[0], ids[1], ids[2], ids[3]);
    }
}

// Adds a flat disc / annulus cap at height z with normal (0,0,nz).
void buildCap(MeshBuilder& m, float z, float nz, float rOuter, float rInner) {
    if (rInner <= 0.f) {
        uint32_t c = m.vert(0, 0, z, 0, 0, nz);
        for (int i = 0; i < kRoundSegments; ++i) {
            float a0 = kTwoPi * i / kRoundSegments, a1 = kTwoPi * (i + 1) / kRoundSegments;
            uint32_t p0 = m.vert(rOuter * std::cos(a0), rOuter * std::sin(a0), z, 0, 0, nz);
            uint32_t p1 = m.vert(rOuter * std::cos(a1), rOuter * std::sin(a1), z, 0, 0, nz);
            m.tri(c, p0, p1);
        }
    } else {
        for (int i = 0; i < kRoundSegments; ++i) {
            float a0 = kTwoPi * i / kRoundSegments, a1 = kTwoPi * (i + 1) / kRoundSegments;
            float c0 = std::cos(a0), s0 = std::sin(a0), c1 = std::cos(a1), s1 = std::sin(a1);
            uint32_t o0 = m.vert(rOuter * c0, rOuter * s0, z, 0, 0, nz);
            uint32_t o1 = m.vert(rOuter * c1, rOuter * s1, z, 0, 0, nz);
            uint32_t i1 = m.vert(rInner * c1, rInner * s1, z, 0, 0, nz);
            uint32_t i0 = m.vert(rInner * c0, rInner * s0, z, 0, 0, nz);
            m.quad(o0, o1, i1, i0);
        }
    }
}

// Adds a smooth cylindrical side of radius r between z=-0.5 and z=0.5. inward flips normals.
void buildSide(MeshBuilder& m, float r, bool inward) {
    const float s = inward ? -1.f : 1.f;
    for (int i = 0; i < kRoundSegments; ++i) {
        float a0 = kTwoPi * i / kRoundSegments, a1 = kTwoPi * (i + 1) / kRoundSegments;
        float c0 = std::cos(a0), s0 = std::sin(a0), c1 = std::cos(a1), s1 = std::sin(a1);
        uint32_t b0 = m.vert(r * c0, r * s0, -0.5f, s * c0, s * s0, 0);
        uint32_t b1 = m.vert(r * c1, r * s1, -0.5f, s * c1, s * s1, 0);
        uint32_t t1 = m.vert(r * c1, r * s1, 0.5f, s * c1, s * s1, 0);
        uint32_t t0 = m.vert(r * c0, r * s0, 0.5f, s * c0, s * s0, 0);
        m.quad(b0, b1, t1, t0);
    }
}

void buildCylinder(MeshBuilder& m) {
    buildSide(m, 0.5f, false);
    buildCap(m, 0.5f, 1.f, 0.5f, 0.f);
    buildCap(m, -0.5f, -1.f, 0.5f, 0.f);
}

void buildTube(MeshBuilder& m, float innerRatio) {
    const float ri = 0.5f * innerRatio;
    buildSide(m, 0.5f, false);
    buildSide(m, ri, true);
    buildCap(m, 0.5f, 1.f, 0.5f, ri);
    buildCap(m, -0.5f, -1.f, 0.5f, ri);
}

void buildSphere(MeshBuilder& m) {
    const int lon = 32, lat = 24;
    const uint32_t base = (uint32_t)m.v.size();
    for (int j = 0; j <= lat; ++j) {
        float phi = 3.14159265359f * j / lat;
        for (int i = 0; i <= lon; ++i) {
            float th = kTwoPi * i / lon;
            float nx = std::sin(phi) * std::cos(th), ny = std::sin(phi) * std::sin(th), nz = std::cos(phi);
            m.vert(0.5f * nx, 0.5f * ny, 0.5f * nz, nx, ny, nz);
        }
    }
    for (int j = 0; j < lat; ++j) {
        for (int i = 0; i < lon; ++i) {
            uint32_t a = base + j * (lon + 1) + i;
            uint32_t b = a + 1;
            uint32_t c = a + (lon + 1) + 1;
            uint32_t d = a + (lon + 1);
            m.quad(a, b, c, d);
        }
    }
}

void buildCone(MeshBuilder& m) {
    // Surface r(z) = 0.5*(0.5 - z); outward normal ~ (cos, sin, 0.5).
    const float inv = 1.f / std::sqrt(1.f + 0.25f);
    for (int i = 0; i < kRoundSegments; ++i) {
        float a0 = kTwoPi * i / kRoundSegments, a1 = kTwoPi * (i + 1) / kRoundSegments, am = 0.5f * (a0 + a1);
        float c0 = std::cos(a0), s0 = std::sin(a0), c1 = std::cos(a1), s1 = std::sin(a1);
        uint32_t b0 = m.vert(0.5f * c0, 0.5f * s0, -0.5f, c0 * inv, s0 * inv, 0.5f * inv);
        uint32_t b1 = m.vert(0.5f * c1, 0.5f * s1, -0.5f, c1 * inv, s1 * inv, 0.5f * inv);
        uint32_t ap = m.vert(0, 0, 0.5f, std::cos(am) * inv, std::sin(am) * inv, 0.5f * inv);
        m.tri(b0, b1, ap);
    }
    buildCap(m, -0.5f, -1.f, 0.5f, 0.f);
}

void buildWedge(MeshBuilder& m) {
    // Cross-section (z,y): A(-0.5,-0.5) B(0.5,-0.5) C(0.5,0.5); x in [-0.5,0.5]; inside y <= z.
    const float h = 0.5f;
    const float sn = 0.70710678f;
    auto A = [&](float x, float nx, float ny, float nz) { return m.vert(x, -h, -h, nx, ny, nz); };
    auto B = [&](float x, float nx, float ny, float nz) { return m.vert(x, -h, h, nx, ny, nz); };
    auto C = [&](float x, float nx, float ny, float nz) { return m.vert(x, h, h, nx, ny, nz); };
    // bottom
    m.quad(A(-h, 0, -1, 0), B(-h, 0, -1, 0), B(h, 0, -1, 0), A(h, 0, -1, 0));
    // back (z = +0.5)
    m.quad(B(-h, 0, 0, 1), C(-h, 0, 0, 1), C(h, 0, 0, 1), B(h, 0, 0, 1));
    // slope (y = z), outward normal (0, 1, -1)/sqrt2
    m.quad(A(-h, 0, sn, -sn), C(-h, 0, sn, -sn), C(h, 0, sn, -sn), A(h, 0, sn, -sn));
    // side triangles
    m.tri(A(-h, -1, 0, 0), B(-h, -1, 0, 0), C(-h, -1, 0, 0));
    m.tri(A(h, 1, 0, 0), B(h, 1, 0, 0), C(h, 1, 0, 0));
}

}  // namespace

// ============================================================================ init / shutdown

bool Renderer::init(HWND hwnd, std::string& error) {
    shutdown();
    hwnd_ = hwnd;
    RECT rc{};
    GetClientRect(hwnd, &rc);
    width_ = (uint32_t)std::max<LONG>(1, rc.right - rc.left);
    height_ = (uint32_t)std::max<LONG>(1, rc.bottom - rc.top);

    UINT flags = 0;
#ifdef _DEBUG
    flags |= D3D11_CREATE_DEVICE_DEBUG;
#endif
    const D3D_FEATURE_LEVEL levels[] = {D3D_FEATURE_LEVEL_11_1, D3D_FEATURE_LEVEL_11_0};
    D3D_FEATURE_LEVEL obtained = D3D_FEATURE_LEVEL_11_0;
    auto tryCreate = [&](D3D_DRIVER_TYPE type, UINT f) -> HRESULT {
        HRESULT hr = D3D11CreateDevice(nullptr, type, nullptr, f, levels, 2, D3D11_SDK_VERSION, &device_,
                                       &obtained, &context_);
        if (hr == E_INVALIDARG)  // 11.0 runtime does not know FL 11_1
            hr = D3D11CreateDevice(nullptr, type, nullptr, f, levels + 1, 1, D3D11_SDK_VERSION, &device_,
                                   &obtained, &context_);
        return hr;
    };
    HRESULT hr = tryCreate(D3D_DRIVER_TYPE_HARDWARE, flags);
    if (FAILED(hr) && (flags & D3D11_CREATE_DEVICE_DEBUG)) {
        flags &= ~D3D11_CREATE_DEVICE_DEBUG;  // SDK layers not installed
        hr = tryCreate(D3D_DRIVER_TYPE_HARDWARE, flags);
    }
    if (FAILED(hr)) hr = tryCreate(D3D_DRIVER_TYPE_WARP, flags);
    if (FAILED(hr)) {
        error = "D3D11CreateDevice failed (feature level 11_0 required).";
        return false;
    }

    // Swap chain: flip-discard first, legacy discard as a fallback.
    IDXGIDevice* dxgiDevice = nullptr;
    IDXGIAdapter* adapter = nullptr;
    IDXGIFactory1* factory = nullptr;
    if (FAILED(device_->QueryInterface(__uuidof(IDXGIDevice), (void**)&dxgiDevice)) ||
        FAILED(dxgiDevice->GetAdapter(&adapter)) ||
        FAILED(adapter->GetParent(__uuidof(IDXGIFactory1), (void**)&factory))) {
        safeRelease(factory);
        safeRelease(adapter);
        safeRelease(dxgiDevice);
        error = "Failed to obtain the DXGI factory.";
        return false;
    }
    IDXGIFactory2* factory2 = nullptr;
    if (SUCCEEDED(factory->QueryInterface(__uuidof(IDXGIFactory2), (void**)&factory2))) {
        DXGI_SWAP_CHAIN_DESC1 d{};
        d.Width = width_;
        d.Height = height_;
        d.Format = DXGI_FORMAT_R8G8B8A8_UNORM;
        d.SampleDesc.Count = 1;
        d.BufferUsage = DXGI_USAGE_RENDER_TARGET_OUTPUT;
        d.BufferCount = 2;
        d.SwapEffect = DXGI_SWAP_EFFECT_FLIP_DISCARD;
        d.Scaling = DXGI_SCALING_STRETCH;
        d.AlphaMode = DXGI_ALPHA_MODE_UNSPECIFIED;
        IDXGISwapChain1* sc1 = nullptr;
        if (SUCCEEDED(factory2->CreateSwapChainForHwnd(device_, hwnd, &d, nullptr, nullptr, &sc1))) {
            swapChain_ = sc1;
            flipModel_ = true;
        }
        safeRelease(factory2);
    }
    if (!swapChain_) {
        DXGI_SWAP_CHAIN_DESC d{};
        d.BufferDesc.Width = width_;
        d.BufferDesc.Height = height_;
        d.BufferDesc.Format = DXGI_FORMAT_R8G8B8A8_UNORM;
        d.SampleDesc.Count = 1;
        d.BufferUsage = DXGI_USAGE_RENDER_TARGET_OUTPUT;
        d.BufferCount = 1;
        d.OutputWindow = hwnd;
        d.Windowed = TRUE;
        d.SwapEffect = DXGI_SWAP_EFFECT_DISCARD;
        hr = factory->CreateSwapChain(device_, &d, &swapChain_);
        flipModel_ = false;
    }
    factory->MakeWindowAssociation(hwnd, DXGI_MWA_NO_ALT_ENTER);
    safeRelease(factory);
    safeRelease(adapter);
    safeRelease(dxgiDevice);
    if (!swapChain_) {
        error = "Failed to create the DXGI swap chain.";
        return false;
    }
    if (!createBackBufferViews()) {
        error = "Failed to create back buffer views.";
        return false;
    }
    if (!compileShaders(error)) return false;

    // Fixed-function state.
    D3D11_RASTERIZER_DESC rd{};
    rd.FillMode = D3D11_FILL_SOLID;
    rd.CullMode = D3D11_CULL_BACK;
    rd.DepthClipEnable = TRUE;
    device_->CreateRasterizerState(&rd, &rsSolid_);
    rd.CullMode = D3D11_CULL_NONE;
    device_->CreateRasterizerState(&rd, &rsNoCull_);
    rd.FillMode = D3D11_FILL_WIREFRAME;
    rd.DepthBias = -2000;
    rd.SlopeScaledDepthBias = -1.0f;
    rd.DepthBiasClamp = 0.0f;
    rd.AntialiasedLineEnable = TRUE;
    device_->CreateRasterizerState(&rd, &rsWire_);

    D3D11_DEPTH_STENCIL_DESC dd{};
    dd.DepthEnable = TRUE;
    dd.DepthWriteMask = D3D11_DEPTH_WRITE_MASK_ALL;
    dd.DepthFunc = D3D11_COMPARISON_LESS_EQUAL;
    device_->CreateDepthStencilState(&dd, &dsDefault_);
    dd.DepthWriteMask = D3D11_DEPTH_WRITE_MASK_ZERO;
    device_->CreateDepthStencilState(&dd, &dsNoWrite_);
    dd.DepthEnable = FALSE;
    device_->CreateDepthStencilState(&dd, &dsOff_);

    D3D11_BLEND_DESC bd{};
    bd.RenderTarget[0].RenderTargetWriteMask = D3D11_COLOR_WRITE_ENABLE_ALL;
    device_->CreateBlendState(&bd, &bsOpaque_);
    bd.RenderTarget[0].BlendEnable = TRUE;
    bd.RenderTarget[0].SrcBlend = D3D11_BLEND_SRC_ALPHA;
    bd.RenderTarget[0].DestBlend = D3D11_BLEND_INV_SRC_ALPHA;
    bd.RenderTarget[0].BlendOp = D3D11_BLEND_OP_ADD;
    bd.RenderTarget[0].SrcBlendAlpha = D3D11_BLEND_ONE;
    bd.RenderTarget[0].DestBlendAlpha = D3D11_BLEND_INV_SRC_ALPHA;
    bd.RenderTarget[0].BlendOpAlpha = D3D11_BLEND_OP_ADD;
    device_->CreateBlendState(&bd, &bsAlpha_);

    D3D11_BUFFER_DESC cbd{};
    cbd.Usage = D3D11_USAGE_DEFAULT;
    cbd.BindFlags = D3D11_BIND_CONSTANT_BUFFER;
    cbd.ByteWidth = sizeof(FrameCB);
    device_->CreateBuffer(&cbd, nullptr, &frameCB_);
    cbd.ByteWidth = sizeof(ObjectCB);
    device_->CreateBuffer(&cbd, nullptr, &objectCB_);

    if (!rsSolid_ || !rsNoCull_ || !rsWire_ || !dsDefault_ || !dsNoWrite_ || !dsOff_ || !bsOpaque_ ||
        !bsAlpha_ || !frameCB_ || !objectCB_) {
        error = "Failed to create D3D11 pipeline state objects.";
        return false;
    }
    if (!createPrimitiveMeshes()) {
        error = "Failed to create primitive meshes.";
        return false;
    }

    // Sensible default view so draws before setView() don't use garbage.
    ViewParams v;
    XMStoreFloat4x4(&v.view, XMMatrixLookAtLH(XMVectorSet(0, 2, -5, 1), XMVectorZero(), XMVectorSet(0, 1, 0, 0)));
    XMStoreFloat4x4(&v.proj, XMMatrixPerspectiveFovLH(0.8f, (float)width_ / (float)height_, 0.01f, 1000.f));
    v.eye = XMFLOAT3(0, 2, -5);
    bindBackBuffer();
    setView(v);
    return true;
}

void Renderer::releaseOffscreen(Offscreen& o) {
    safeRelease(o.srv);
    safeRelease(o.rtv);
    safeRelease(o.color);
    safeRelease(o.dsv);
    safeRelease(o.depth);
    o.w = o.h = 0;
}

void Renderer::shutdown() {
    if (context_) {
        context_->ClearState();
        context_->Flush();
    }
    auto releaseMesh = [](Mesh& m) {
        safeRelease(m.vb);
        safeRelease(m.ib);
        m.indexCount = 0;
    };
    for (Mesh& m : primitives_) releaseMesh(m);
    for (auto& t : tubeMeshes_) releaseMesh(t.second);
    tubeMeshes_.clear();
    for (Mesh& m : meshes_) releaseMesh(m);
    meshes_.clear();
    for (Offscreen& o : offscreens_) releaseOffscreen(o);
    offscreens_.clear();

    safeRelease(particleSRV_);
    safeRelease(particleBuf_);
    particleCap_ = 0;
    safeRelease(lineVB_);
    lineCap_ = 0;

    safeRelease(rsSolid_);
    safeRelease(rsNoCull_);
    safeRelease(rsWire_);
    safeRelease(dsDefault_);
    safeRelease(dsNoWrite_);
    safeRelease(dsOff_);
    safeRelease(bsOpaque_);
    safeRelease(bsAlpha_);
    safeRelease(frameCB_);
    safeRelease(objectCB_);
    safeRelease(solidLayout_);
    safeRelease(lineLayout_);
    safeRelease(particleVS_);
    safeRelease(particlePS_);
    safeRelease(cubeVS_);
    safeRelease(cubePS_);
    safeRelease(solidVS_);
    safeRelease(solidPS_);
    safeRelease(wirePS_);
    safeRelease(lineVS_);
    safeRelease(linePS_);
    safeRelease(skyVS_);
    safeRelease(skyPS_);
    safeRelease(groundVS_);
    safeRelease(groundPS_);

    releaseBackBufferViews();
    safeRelease(swapChain_);
    safeRelease(context_);
    safeRelease(device_);
    flipModel_ = false;
    hwnd_ = nullptr;
}

bool Renderer::createBackBufferViews() {
    ID3D11Texture2D* back = nullptr;
    if (FAILED(swapChain_->GetBuffer(0, __uuidof(ID3D11Texture2D), (void**)&back))) return false;
    HRESULT hr = device_->CreateRenderTargetView(back, nullptr, &backRTV_);
    safeRelease(back);
    if (FAILED(hr)) return false;

    D3D11_TEXTURE2D_DESC td{};
    td.Width = width_;
    td.Height = height_;
    td.MipLevels = 1;
    td.ArraySize = 1;
    td.Format = DXGI_FORMAT_D32_FLOAT;
    td.SampleDesc.Count = 1;
    td.Usage = D3D11_USAGE_DEFAULT;
    td.BindFlags = D3D11_BIND_DEPTH_STENCIL;
    if (FAILED(device_->CreateTexture2D(&td, nullptr, &depthTex_))) return false;
    if (FAILED(device_->CreateDepthStencilView(depthTex_, nullptr, &depthDSV_))) return false;
    return true;
}

void Renderer::releaseBackBufferViews() {
    safeRelease(backRTV_);
    safeRelease(depthDSV_);
    safeRelease(depthTex_);
}

void Renderer::resize(uint32_t width, uint32_t height) {
    if (!swapChain_ || width == 0 || height == 0) return;  // minimised: keep current buffers
    if (width == width_ && height == height_ && backRTV_) return;
    context_->OMSetRenderTargets(0, nullptr, nullptr);
    releaseBackBufferViews();
    context_->Flush();
    if (FAILED(swapChain_->ResizeBuffers(0, width, height, DXGI_FORMAT_UNKNOWN, 0))) return;
    width_ = width;
    height_ = height;
    createBackBufferViews();
    bindBackBuffer();
}

// ============================================================================ shaders

bool Renderer::compileShaders(std::string& error) {
    UINT flags = D3DCOMPILE_ENABLE_STRICTNESS | D3DCOMPILE_OPTIMIZATION_LEVEL3;
#ifdef _DEBUG
    flags |= D3DCOMPILE_DEBUG;
#endif
    const size_t srcLen = std::strlen(kShaderSource);
    auto compile = [&](const char* entry, const char* target, ID3DBlob** out) -> bool {
        ID3DBlob* errBlob = nullptr;
        HRESULT hr = D3DCompile(kShaderSource, srcLen, "Renderer.hlsl", nullptr, nullptr, entry, target, flags, 0,
                                out, &errBlob);
        if (FAILED(hr)) {
            error = std::string("Shader compile failed (") + entry + "): ";
            if (errBlob) error.append((const char*)errBlob->GetBufferPointer(), errBlob->GetBufferSize());
            safeRelease(errBlob);
            return false;
        }
        safeRelease(errBlob);
        return true;
    };

    ID3DBlob* b = nullptr;
    bool ok = true;
    auto vs = [&](const char* entry, ID3D11VertexShader** outVS, ID3DBlob** keep) {
        if (!ok) return;
        if (!compile(entry, "vs_5_0", &b)) { ok = false; return; }
        if (FAILED(device_->CreateVertexShader(b->GetBufferPointer(), b->GetBufferSize(), nullptr, outVS))) {
            error = std::string("CreateVertexShader failed: ") + entry;
            ok = false;
        }
        if (keep) *keep = b; else safeRelease(b);
        b = nullptr;
    };
    auto ps = [&](const char* entry, ID3D11PixelShader** outPS) {
        if (!ok) return;
        if (!compile(entry, "ps_5_0", &b)) { ok = false; return; }
        if (FAILED(device_->CreatePixelShader(b->GetBufferPointer(), b->GetBufferSize(), nullptr, outPS))) {
            error = std::string("CreatePixelShader failed: ") + entry;
            ok = false;
        }
        safeRelease(b);
    };

    ID3DBlob* solidBlob = nullptr;
    ID3DBlob* lineBlob = nullptr;
    vs("ParticleVS", &particleVS_, nullptr);
    ps("ParticlePS", &particlePS_);
    vs("CubeVS", &cubeVS_, nullptr);
    ps("CubePS", &cubePS_);
    vs("SolidVS", &solidVS_, &solidBlob);
    ps("SolidPS", &solidPS_);
    ps("WirePS", &wirePS_);
    vs("LineVS", &lineVS_, &lineBlob);
    ps("LinePS", &linePS_);
    vs("SkyVS", &skyVS_, nullptr);
    ps("SkyPS", &skyPS_);
    vs("GroundVS", &groundVS_, nullptr);
    ps("GroundPS", &groundPS_);

    if (ok && solidBlob) {
        const D3D11_INPUT_ELEMENT_DESC el[] = {
            {"POSITION", 0, DXGI_FORMAT_R32G32B32_FLOAT, 0, 0, D3D11_INPUT_PER_VERTEX_DATA, 0},
            {"NORMAL", 0, DXGI_FORMAT_R32G32B32_FLOAT, 0, 12, D3D11_INPUT_PER_VERTEX_DATA, 0},
        };
        if (FAILED(device_->CreateInputLayout(el, 2, solidBlob->GetBufferPointer(), solidBlob->GetBufferSize(),
                                              &solidLayout_))) {
            error = "CreateInputLayout (solid) failed.";
            ok = false;
        }
    }
    if (ok && lineBlob) {
        const D3D11_INPUT_ELEMENT_DESC el[] = {
            {"POSITION", 0, DXGI_FORMAT_R32G32B32_FLOAT, 0, 0, D3D11_INPUT_PER_VERTEX_DATA, 0},
            {"COLOR", 0, DXGI_FORMAT_R8G8B8A8_UNORM, 0, 12, D3D11_INPUT_PER_VERTEX_DATA, 0},
        };
        if (FAILED(device_->CreateInputLayout(el, 2, lineBlob->GetBufferPointer(), lineBlob->GetBufferSize(),
                                              &lineLayout_))) {
            error = "CreateInputLayout (line) failed.";
            ok = false;
        }
    }
    safeRelease(solidBlob);
    safeRelease(lineBlob);
    return ok;
}

// ============================================================================ meshes

static bool uploadMesh(ID3D11Device* dev, const std::vector<MeshVertex>& v, const std::vector<uint32_t>& idx,
                       ID3D11Buffer** vb, ID3D11Buffer** ib) {
    if (v.empty() || idx.empty()) return false;
    D3D11_BUFFER_DESC bd{};
    bd.Usage = D3D11_USAGE_IMMUTABLE;
    bd.BindFlags = D3D11_BIND_VERTEX_BUFFER;
    bd.ByteWidth = (UINT)(v.size() * sizeof(MeshVertex));
    D3D11_SUBRESOURCE_DATA sd{};
    sd.pSysMem = v.data();
    if (FAILED(dev->CreateBuffer(&bd, &sd, vb))) return false;
    bd.BindFlags = D3D11_BIND_INDEX_BUFFER;
    bd.ByteWidth = (UINT)(idx.size() * sizeof(uint32_t));
    sd.pSysMem = idx.data();
    if (FAILED(dev->CreateBuffer(&bd, &sd, ib))) {
        safeRelease(*vb);
        return false;
    }
    return true;
}

bool Renderer::createPrimitiveMeshes() {
    for (int k = 0; k < (int)PrimitiveKind::Count; ++k) {
        MeshBuilder m;
        switch ((PrimitiveKind)k) {
            case PrimitiveKind::Box: buildBox(m); break;
            case PrimitiveKind::Cylinder: buildCylinder(m); break;
            case PrimitiveKind::Sphere: buildSphere(m); break;
            case PrimitiveKind::Tube: buildTube(m, 0.5f); break;  // default; real tubes use tubeMeshFor()
            case PrimitiveKind::Cone: buildCone(m); break;
            case PrimitiveKind::Wedge: buildWedge(m); break;
            default: break;
        }
        Mesh& out = primitives_[k];
        if (!uploadMesh(device_, m.v, m.idx, &out.vb, &out.ib)) return false;
        out.indexCount = (uint32_t)m.idx.size();
    }
    return true;
}

int Renderer::tubeMeshFor(float innerRatio) {
    int q = (int)std::lround(innerRatio * 64.f);
    q = std::clamp(q, 1, 63);
    for (size_t i = 0; i < tubeMeshes_.size(); ++i)
        if (tubeMeshes_[i].first == q) return (int)i;
    MeshBuilder m;
    buildTube(m, q / 64.f);
    Mesh mesh;
    if (!uploadMesh(device_, m.v, m.idx, &mesh.vb, &mesh.ib)) return -1;
    mesh.indexCount = (uint32_t)m.idx.size();
    tubeMeshes_.push_back({q, mesh});
    return (int)tubeMeshes_.size() - 1;
}

int Renderer::createMesh(const std::vector<MeshVertex>& vertices, const std::vector<uint32_t>& indices) {
    if (!device_ || vertices.empty() || indices.empty() || indices.size() % 3 != 0) return -1;
    const uint32_t nv = (uint32_t)vertices.size();
    for (uint32_t i : indices)
        if (i >= nv) return -1;
    Mesh mesh;
    if (!uploadMesh(device_, vertices, indices, &mesh.vb, &mesh.ib)) return -1;
    mesh.indexCount = (uint32_t)indices.size();
    for (size_t i = 0; i < meshes_.size(); ++i) {
        if (!meshes_[i].vb) {
            meshes_[i] = mesh;
            return (int)i;
        }
    }
    meshes_.push_back(mesh);
    return (int)meshes_.size() - 1;
}

void Renderer::destroyMesh(int id) {
    if (id < 0 || id >= (int)meshes_.size()) return;
    safeRelease(meshes_[id].vb);
    safeRelease(meshes_[id].ib);
    meshes_[id].indexCount = 0;
}

// ============================================================================ frame / view

void Renderer::bindBackBuffer() {
    if (!context_) return;
    context_->OMSetRenderTargets(1, &backRTV_, depthDSV_);
    D3D11_VIEWPORT vp{0.f, 0.f, (float)width_, (float)height_, 0.f, 1.f};
    context_->RSSetViewports(1, &vp);
    viewportW_ = (float)width_;
    viewportH_ = (float)height_;
}

void Renderer::beginFrame() {
    if (!context_ || !backRTV_) return;
    bindBackBuffer();
    const float clear[4] = {0.1f, 0.11f, 0.13f, 1.f};
    context_->ClearRenderTargetView(backRTV_, clear);
    context_->ClearDepthStencilView(depthDSV_, D3D11_CLEAR_DEPTH, 1.f, 0);
    drawSky();
}

void Renderer::setView(const ViewParams& v) {
    if (!context_) return;
    view_ = v;
    XMMATRIX V = XMLoadFloat4x4(&v.view);
    XMMATRIX P = XMLoadFloat4x4(&v.proj);
    XMMATRIX VP = XMMatrixMultiply(V, P);

    FrameCB cb{};
    XMStoreFloat4x4(&cb.view, XMMatrixTranspose(V));
    XMStoreFloat4x4(&cb.proj, XMMatrixTranspose(P));
    XMStoreFloat4x4(&cb.viewProj, XMMatrixTranspose(VP));
    XMVECTOR L = XMLoadFloat3(&v.lightDir);
    if (XMVectorGetX(XMVector3LengthSq(L)) < 1e-12f) L = XMVectorSet(0.4f, 0.8f, -0.45f, 0.f);
    L = XMVector3Normalize(L);
    XMVECTOR LV = XMVector3Normalize(XMVector3TransformNormal(L, V));
    XMVECTOR UV = XMVector3Normalize(XMVector3TransformNormal(XMVectorSet(0, 1, 0, 0), V));
    cb.eye = XMFLOAT4(v.eye.x, v.eye.y, v.eye.z, 1.f);
    XMStoreFloat4(&cb.lightDirW, L);
    XMStoreFloat4(&cb.lightDirV, LV);
    XMStoreFloat4(&cb.upV, UV);
    cb.clipPlane = v.clipPlane;
    cb.params = XMFLOAT4(v.clipEnabled ? 1.f : 0.f, v.glowScale, v.colormapUnlit, 0.f);
    cb.ground = XMFLOAT4(v.groundY, v.gridSpacing, v.groundExtent, 0.f);
    const float w = std::max(1.f, viewportW_), h = std::max(1.f, viewportH_);
    cb.viewport = XMFLOAT4(w, h, 1.f / w, 1.f / h);
    context_->UpdateSubresource(frameCB_, 0, nullptr, &cb, 0, 0);

    ID3D11Buffer* cbs[2] = {frameCB_, objectCB_};
    context_->VSSetConstantBuffers(0, 2, cbs);
    context_->PSSetConstantBuffers(0, 2, cbs);
}

void Renderer::drawSky() {
    context_->IASetInputLayout(nullptr);
    context_->IASetPrimitiveTopology(D3D11_PRIMITIVE_TOPOLOGY_TRIANGLELIST);
    context_->VSSetShader(skyVS_, nullptr, 0);
    context_->PSSetShader(skyPS_, nullptr, 0);
    context_->RSSetState(rsNoCull_);
    context_->OMSetDepthStencilState(dsOff_, 0);
    context_->OMSetBlendState(bsOpaque_, nullptr, 0xffffffff);
    context_->Draw(3, 0);
}

void Renderer::drawGround() {
    if (!context_ || !view_.showGround) return;
    context_->IASetInputLayout(nullptr);
    context_->IASetPrimitiveTopology(D3D11_PRIMITIVE_TOPOLOGY_TRIANGLESTRIP);
    context_->VSSetShader(groundVS_, nullptr, 0);
    context_->PSSetShader(groundPS_, nullptr, 0);
    context_->RSSetState(rsNoCull_);
    context_->OMSetDepthStencilState(dsDefault_, 0);
    context_->OMSetBlendState(bsOpaque_, nullptr, 0xffffffff);
    context_->Draw(4, 0);
}

// ============================================================================ particles

void Renderer::ensureParticleCapacity(uint32_t count) {
    if (count <= particleCap_ && particleBuf_) return;
    uint32_t cap = std::max<uint32_t>(std::max<uint32_t>(count, particleCap_ * 2), 1024u);
    safeRelease(particleSRV_);
    safeRelease(particleBuf_);
    particleCap_ = 0;

    D3D11_BUFFER_DESC bd{};
    bd.Usage = D3D11_USAGE_DYNAMIC;
    bd.BindFlags = D3D11_BIND_SHADER_RESOURCE;
    bd.CPUAccessFlags = D3D11_CPU_ACCESS_WRITE;
    bd.MiscFlags = D3D11_RESOURCE_MISC_BUFFER_STRUCTURED;
    bd.StructureByteStride = sizeof(GPUParticle);
    bd.ByteWidth = cap * (UINT)sizeof(GPUParticle);
    if (FAILED(device_->CreateBuffer(&bd, nullptr, &particleBuf_))) return;

    D3D11_SHADER_RESOURCE_VIEW_DESC sd{};
    sd.Format = DXGI_FORMAT_UNKNOWN;
    sd.ViewDimension = D3D11_SRV_DIMENSION_BUFFER;
    sd.Buffer.FirstElement = 0;
    sd.Buffer.NumElements = cap;
    if (FAILED(device_->CreateShaderResourceView(particleBuf_, &sd, &particleSRV_))) {
        safeRelease(particleBuf_);
        return;
    }
    particleCap_ = cap;
}

void Renderer::drawParticles(const GPUParticle* particles, uint32_t count) {
    static_assert(sizeof(GPUParticle) == 24, "GPUParticle layout must match HLSL");
    if (!context_ || !particles || count == 0) return;
    ensureParticleCapacity(count);
    if (!particleBuf_ || particleCap_ < count) return;

    D3D11_MAPPED_SUBRESOURCE ms{};
    if (FAILED(context_->Map(particleBuf_, 0, D3D11_MAP_WRITE_DISCARD, 0, &ms))) return;
    std::memcpy(ms.pData, particles, (size_t)count * sizeof(GPUParticle));
    context_->Unmap(particleBuf_, 0);

    context_->IASetInputLayout(nullptr);
    context_->VSSetShaderResources(0, 1, &particleSRV_);
    context_->RSSetState(rsNoCull_);
    context_->OMSetDepthStencilState(dsDefault_, 0);
    context_->OMSetBlendState(bsOpaque_, nullptr, 0xffffffff);
    if (particleCubes_ && cubeVS_ && cubePS_) {
        context_->IASetPrimitiveTopology(D3D11_PRIMITIVE_TOPOLOGY_TRIANGLELIST);
        context_->VSSetShader(cubeVS_, nullptr, 0);
        context_->PSSetShader(cubePS_, nullptr, 0);
        context_->DrawInstanced(36, count, 0, 0);
    } else {
        context_->IASetPrimitiveTopology(D3D11_PRIMITIVE_TOPOLOGY_TRIANGLESTRIP);
        context_->VSSetShader(particleVS_, nullptr, 0);
        context_->PSSetShader(particlePS_, nullptr, 0);
        context_->DrawInstanced(4, count, 0, 0);
    }

    ID3D11ShaderResourceView* nullSRV = nullptr;
    context_->VSSetShaderResources(0, 1, &nullSRV);
}

// ============================================================================ solids

void Renderer::drawSolids(const SolidInstance* solids, uint32_t count) {
    if (!context_ || !solids || count == 0) return;

    struct Resolved { const Mesh* mesh; uint32_t index; float dist2; };
    std::vector<Resolved> opaque, translucent;
    opaque.reserve(count);
    for (uint32_t i = 0; i < count; ++i) {
        const SolidInstance& s = solids[i];
        const Mesh* mesh = nullptr;
        if (s.meshId >= 0) {
            if (s.meshId < (int)meshes_.size() && meshes_[s.meshId].vb) mesh = &meshes_[s.meshId];
        } else if (s.kind == PrimitiveKind::Tube) {
            int t = tubeMeshFor(s.tubeInnerRatio);
            if (t >= 0) mesh = &tubeMeshes_[t].second;
        } else if ((int)s.kind >= 0 && s.kind < PrimitiveKind::Count) {
            mesh = &primitives_[(int)s.kind];
        }
        if (!mesh || !mesh->vb || mesh->indexCount == 0) continue;
        const float dx = s.world._41 - view_.eye.x, dy = s.world._42 - view_.eye.y, dz = s.world._43 - view_.eye.z;
        Resolved r{mesh, i, dx * dx + dy * dy + dz * dz};
        if (((s.color >> 24) & 255u) == 255u) opaque.push_back(r);
        else translucent.push_back(r);
    }
    // tubeMeshFor() may have grown tubeMeshes_, invalidating pointers into it: re-resolve tubes.
    auto fixTube = [&](Resolved& r) {
        const SolidInstance& s = solids[r.index];
        if (s.meshId < 0 && s.kind == PrimitiveKind::Tube) {
            int t = tubeMeshFor(s.tubeInnerRatio);
            r.mesh = t >= 0 ? &tubeMeshes_[t].second : nullptr;
        }
    };
    for (auto& r : opaque) fixTube(r);
    for (auto& r : translucent) fixTube(r);
    std::sort(translucent.begin(), translucent.end(),
              [](const Resolved& a, const Resolved& b) { return a.dist2 > b.dist2; });

    context_->IASetInputLayout(solidLayout_);
    context_->IASetPrimitiveTopology(D3D11_PRIMITIVE_TOPOLOGY_TRIANGLELIST);
    context_->VSSetShader(solidVS_, nullptr, 0);

    auto drawOne = [&](const Resolved& r, const XMFLOAT4& wire) {
        if (!r.mesh) return;
        const SolidInstance& s = solids[r.index];
        XMMATRIX W = XMLoadFloat4x4(&s.world);
        XMVECTOR det;
        XMMATRIX inv = XMMatrixInverse(&det, W);
        float d = XMVectorGetX(det);
        XMMATRIX IT = (std::fabs(d) > 1e-30f) ? XMMatrixTranspose(inv) : W;
        ObjectCB cb{};
        XMStoreFloat4x4(&cb.world, XMMatrixTranspose(W));
        XMStoreFloat4x4(&cb.worldIT, XMMatrixTranspose(IT));
        cb.color = unpackRGBA(s.color);
        cb.wireColor = wire;
        context_->UpdateSubresource(objectCB_, 0, nullptr, &cb, 0, 0);
        UINT stride = sizeof(MeshVertex), offset = 0;
        context_->IASetVertexBuffers(0, 1, &r.mesh->vb, &stride, &offset);
        context_->IASetIndexBuffer(r.mesh->ib, DXGI_FORMAT_R32_UINT, 0);
        context_->DrawIndexed(r.mesh->indexCount, 0, 0);
    };
    const XMFLOAT4 noWire(0, 0, 0, 0);

    context_->PSSetShader(solidPS_, nullptr, 0);
    context_->RSSetState(rsNoCull_);
    context_->OMSetDepthStencilState(dsDefault_, 0);
    context_->OMSetBlendState(bsOpaque_, nullptr, 0xffffffff);
    for (const auto& r : opaque) drawOne(r, noWire);

    if (!translucent.empty()) {
        context_->OMSetDepthStencilState(dsNoWrite_, 0);
        context_->OMSetBlendState(bsAlpha_, nullptr, 0xffffffff);
        for (const auto& r : translucent) drawOne(r, noWire);
    }

    bool anyWire = false;
    for (uint32_t i = 0; i < count && !anyWire; ++i) anyWire = solids[i].selected || solids[i].hovered;
    if (anyWire) {
        context_->PSSetShader(wirePS_, nullptr, 0);
        context_->RSSetState(rsWire_);
        context_->OMSetDepthStencilState(dsNoWrite_, 0);
        context_->OMSetBlendState(bsAlpha_, nullptr, 0xffffffff);
        const XMFLOAT4 selectedWire(1.0f, 0.55f, 0.1f, 1.0f);
        const XMFLOAT4 hoveredWire(1.0f, 1.0f, 1.0f, 0.35f);
        auto wirePass = [&](std::vector<Resolved>& list) {
            for (const auto& r : list) {
                const SolidInstance& s = solids[r.index];
                if (s.selected) drawOne(r, selectedWire);
                else if (s.hovered) drawOne(r, hoveredWire);
            }
        };
        wirePass(opaque);
        wirePass(translucent);
    }
}

// ============================================================================ lines

void Renderer::ensureLineCapacity(uint32_t count) {
    if (count <= lineCap_ && lineVB_) return;
    uint32_t cap = std::max<uint32_t>(std::max<uint32_t>(count, lineCap_ * 2), 1024u);
    safeRelease(lineVB_);
    lineCap_ = 0;
    D3D11_BUFFER_DESC bd{};
    bd.Usage = D3D11_USAGE_DYNAMIC;
    bd.BindFlags = D3D11_BIND_VERTEX_BUFFER;
    bd.CPUAccessFlags = D3D11_CPU_ACCESS_WRITE;
    bd.ByteWidth = cap * (UINT)sizeof(LineVertex);
    if (FAILED(device_->CreateBuffer(&bd, nullptr, &lineVB_))) return;
    lineCap_ = cap;
}

void Renderer::drawLines(const LineVertex* vertices, uint32_t vertexCount, bool depthTest) {
    static_assert(sizeof(LineVertex) == 16, "LineVertex layout must match the input layout");
    if (!context_ || !vertices || vertexCount < 2) return;
    vertexCount &= ~1u;  // line list
    ensureLineCapacity(vertexCount);
    if (!lineVB_ || lineCap_ < vertexCount) return;
    D3D11_MAPPED_SUBRESOURCE ms{};
    if (FAILED(context_->Map(lineVB_, 0, D3D11_MAP_WRITE_DISCARD, 0, &ms))) return;
    std::memcpy(ms.pData, vertices, (size_t)vertexCount * sizeof(LineVertex));
    context_->Unmap(lineVB_, 0);

    UINT stride = sizeof(LineVertex), offset = 0;
    context_->IASetInputLayout(lineLayout_);
    context_->IASetPrimitiveTopology(D3D11_PRIMITIVE_TOPOLOGY_LINELIST);
    context_->IASetVertexBuffers(0, 1, &lineVB_, &stride, &offset);
    context_->VSSetShader(lineVS_, nullptr, 0);
    context_->PSSetShader(linePS_, nullptr, 0);
    context_->RSSetState(rsNoCull_);
    context_->OMSetDepthStencilState(depthTest ? dsNoWrite_ : dsOff_, 0);
    context_->OMSetBlendState(bsAlpha_, nullptr, 0xffffffff);
    context_->Draw(vertexCount, 0);
}

bool Renderer::captureBackBuffer(std::vector<uint8_t>& rgba, uint32_t& w, uint32_t& h) {
    if (!swapChain_ || !device_) return false;
    ID3D11Texture2D* back = nullptr;
    if (FAILED(swapChain_->GetBuffer(0, __uuidof(ID3D11Texture2D), (void**)&back))) return false;
    D3D11_TEXTURE2D_DESC d;
    back->GetDesc(&d);
    d.Usage = D3D11_USAGE_STAGING;
    d.BindFlags = 0;
    d.CPUAccessFlags = D3D11_CPU_ACCESS_READ;
    d.MiscFlags = 0;
    d.SampleDesc.Count = 1;
    d.SampleDesc.Quality = 0;
    ID3D11Texture2D* staging = nullptr;
    if (FAILED(device_->CreateTexture2D(&d, nullptr, &staging))) { back->Release(); return false; }
    context_->CopyResource(staging, back);
    D3D11_MAPPED_SUBRESOURCE m;
    const bool ok = SUCCEEDED(context_->Map(staging, 0, D3D11_MAP_READ, 0, &m));
    if (ok) {
        w = d.Width;
        h = d.Height;
        rgba.resize(size_t(w) * h * 4);
        for (uint32_t y = 0; y < h; ++y)
            std::memcpy(&rgba[size_t(y) * w * 4], static_cast<const uint8_t*>(m.pData) + size_t(y) * m.RowPitch, size_t(w) * 4);
        for (size_t i = 3; i < rgba.size(); i += 4) rgba[i] = 255;
        context_->Unmap(staging, 0);
    }
    staging->Release();
    back->Release();
    return ok;
}

void Renderer::present(bool vsync) {
    if (swapChain_) swapChain_->Present(vsync ? 1 : 0, 0);
}

// ============================================================================ offscreen targets

bool Renderer::buildOffscreen(Offscreen& o, uint32_t w, uint32_t h) {
    releaseOffscreen(o);
    w = std::max<uint32_t>(1, w);
    h = std::max<uint32_t>(1, h);
    D3D11_TEXTURE2D_DESC td{};
    td.Width = w;
    td.Height = h;
    td.MipLevels = 1;
    td.ArraySize = 1;
    td.Format = DXGI_FORMAT_R8G8B8A8_UNORM;
    td.SampleDesc.Count = 1;
    td.Usage = D3D11_USAGE_DEFAULT;
    td.BindFlags = D3D11_BIND_RENDER_TARGET | D3D11_BIND_SHADER_RESOURCE;
    if (FAILED(device_->CreateTexture2D(&td, nullptr, &o.color)) ||
        FAILED(device_->CreateRenderTargetView(o.color, nullptr, &o.rtv)) ||
        FAILED(device_->CreateShaderResourceView(o.color, nullptr, &o.srv))) {
        releaseOffscreen(o);
        return false;
    }
    td.Format = DXGI_FORMAT_D32_FLOAT;
    td.BindFlags = D3D11_BIND_DEPTH_STENCIL;
    if (FAILED(device_->CreateTexture2D(&td, nullptr, &o.depth)) ||
        FAILED(device_->CreateDepthStencilView(o.depth, nullptr, &o.dsv))) {
        releaseOffscreen(o);
        return false;
    }
    o.w = w;
    o.h = h;
    return true;
}

int Renderer::createOffscreen(uint32_t width, uint32_t height) {
    if (!device_) return -1;
    Offscreen o;
    if (!buildOffscreen(o, width, height)) return -1;
    offscreens_.push_back(o);
    return (int)offscreens_.size() - 1;
}

void Renderer::resizeOffscreen(int id, uint32_t width, uint32_t height) {
    if (id < 0 || id >= (int)offscreens_.size()) return;
    width = std::max<uint32_t>(1, width);
    height = std::max<uint32_t>(1, height);
    Offscreen& o = offscreens_[id];
    if (o.w == width && o.h == height && o.rtv) return;
    context_->OMSetRenderTargets(0, nullptr, nullptr);  // the target may currently be bound
    ID3D11ShaderResourceView* nullSRV = nullptr;
    context_->PSSetShaderResources(0, 1, &nullSRV);
    buildOffscreen(o, width, height);
}

void Renderer::beginOffscreen(int id) {
    if (!context_ || id < 0 || id >= (int)offscreens_.size()) return;
    Offscreen& o = offscreens_[id];
    if (!o.rtv || !o.dsv) return;
    ID3D11ShaderResourceView* nullSRV = nullptr;  // avoid read/write hazard if ImGui left it bound
    context_->PSSetShaderResources(0, 1, &nullSRV);
    context_->OMSetRenderTargets(1, &o.rtv, o.dsv);
    D3D11_VIEWPORT vp{0.f, 0.f, (float)o.w, (float)o.h, 0.f, 1.f};
    context_->RSSetViewports(1, &vp);
    viewportW_ = (float)o.w;
    viewportH_ = (float)o.h;
    const float clear[4] = {0.1f, 0.11f, 0.13f, 1.f};
    context_->ClearRenderTargetView(o.rtv, clear);
    context_->ClearDepthStencilView(o.dsv, D3D11_CLEAR_DEPTH, 1.f, 0);
    drawSky();
}

ID3D11ShaderResourceView* Renderer::offscreenSRV(int id) const {
    if (id < 0 || id >= (int)offscreens_.size()) return nullptr;
    return offscreens_[id].srv;
}
