// Direct3D 11 renderer: particle impostors, solid editor primitives, lines,
// ground grid, sky, and offscreen viewports (used by the atomic lattice viewer).
//
// Conventions
//  - DirectXMath, left-handed, row-major matrices (XMFLOAT4X4). Shaders receive
//    transposed matrices and use mul(vector, matrix).
//  - All positions handed to the renderer are in "render space": the app scales
//    physical metres by a scene scale so typical scenes are a few units across.
//  - Colours are packed RGBA8 with R in the lowest byte (0xAABBGGRR), sRGB encoded.
#pragma once

#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <d3d11.h>
#include <DirectXMath.h>
#include <cstdint>
#include <string>
#include <vector>

struct GPUParticle {            // 24 bytes, mirrored by the HLSL StructuredBuffer element
    float x, y, z;              // render-space centre
    float radius;               // render-space radius
    uint32_t color;             // RGBA8 sRGB albedo; alpha == 0 hides the particle
    float glowT;                // temperature (K) driving incandescent emission; 0 = none
};

struct LineVertex {
    float x, y, z;
    uint32_t color;             // RGBA8 sRGB
};

// Unit primitives (local space, full extent 1 along each scaled axis):
//  Box      [-0.5,0.5]^3
//  Cylinder axis +Z, radius 0.5, z in [-0.5,0.5]
//  Sphere   radius 0.5
//  Tube     axis +Z, outer radius 0.5, inner radius 0.5*innerRatio, z in [-0.5,0.5]
//  Cone     axis +Z, base radius 0.5 at z=-0.5, apex at z=+0.5
//  Wedge    x in [-0.5,0.5]; triangular prism with cross-section (z,y) vertices
//           (-0.5,-0.5), (0.5,-0.5), (0.5,0.5): inside when y <= z
enum class PrimitiveKind : int { Box = 0, Cylinder, Sphere, Tube, Cone, Wedge, Count };

struct MeshVertex {
    float px, py, pz;
    float nx, ny, nz;
};

struct SolidInstance {
    DirectX::XMFLOAT4X4 world;  // row-major, maps the unit primitive / mesh into render space
    uint32_t color;             // RGBA8 sRGB; alpha < 255 draws translucent (no depth write)
    int meshId = -1;            // >= 0: handle from createMesh(); -1: use `kind`
    PrimitiveKind kind = PrimitiveKind::Box;
    float tubeInnerRatio = 0.5f;// Tube only
    bool selected = false;      // draws a highlighted wireframe overlay
    bool hovered = false;       // draws a subtle wireframe overlay
};

struct ViewParams {
    DirectX::XMFLOAT4X4 view;   // row-major LH
    DirectX::XMFLOAT4X4 proj;   // row-major LH perspective
    DirectX::XMFLOAT3 eye = {0, 0, -5};
    DirectX::XMFLOAT3 lightDir = {0.4f, 0.8f, -0.45f}; // world-space direction TOWARD the light (normalised by renderer)
    bool clipEnabled = false;   // cross-section: hide particles/solids where dot(p, plane.xyz) + plane.w > 0
    DirectX::XMFLOAT4 clipPlane = {0, 0, 1, 0};
    float glowScale = 1.0f;     // multiplier on incandescent emission
    float colormapUnlit = 0.0f; // 0 = fully lit albedo, 1 = albedo shown unlit (scalar colormaps)
    bool showGround = true;
    float groundY = 0.0f;
    float gridSpacing = 0.1f;   // render-space spacing of minor grid lines (major every 10)
    float groundExtent = 50.0f; // half size of the ground quad in render units
};

class Renderer {
public:
    bool init(HWND hwnd, std::string& error);
    void shutdown();
    void resize(uint32_t width, uint32_t height);
    uint32_t width() const { return width_; }
    uint32_t height() const { return height_; }
    ID3D11Device* device() const { return device_; }
    ID3D11DeviceContext* context() const { return context_; }

    // Binds the back buffer, clears colour/depth and draws the sky gradient.
    void beginFrame();
    // Constant buffers for subsequent draws (call after beginFrame/beginOffscreen).
    void setView(const ViewParams& v);
    void drawGround();
    void drawParticles(const GPUParticle* particles, uint32_t count);
    // Cubes (default) tile into solid-looking material; spheres suit individual atoms.
    void setParticleCubes(bool cubes) { particleCubes_ = cubes; }
    void drawSolids(const SolidInstance* solids, uint32_t count);
    void drawLines(const LineVertex* vertices, uint32_t vertexCount, bool depthTest); // line list
    // Re-binds the back buffer + full-window viewport (call before ImGui rendering).
    void bindBackBuffer();
    void present(bool vsync);
    // Copies the current back buffer (call before present) as tightly packed RGBA8.
    bool captureBackBuffer(std::vector<uint8_t>& rgba, uint32_t& width, uint32_t& height);

    // Custom triangle meshes (imported OBJ parts). Returns a handle >= 0 or -1 on failure.
    int createMesh(const std::vector<MeshVertex>& vertices, const std::vector<uint32_t>& indices);
    void destroyMesh(int id);

    // Offscreen render targets displayed through ImGui::Image.
    int createOffscreen(uint32_t width, uint32_t height);
    void resizeOffscreen(int id, uint32_t width, uint32_t height);
    // Binds the target, clears it (colour + depth), sets its viewport and draws the sky.
    void beginOffscreen(int id);
    ID3D11ShaderResourceView* offscreenSRV(int id) const;

    ~Renderer() { shutdown(); }

private:
    struct Mesh { ID3D11Buffer* vb = nullptr; ID3D11Buffer* ib = nullptr; uint32_t indexCount = 0; };
    struct Offscreen {
        ID3D11Texture2D* color = nullptr; ID3D11RenderTargetView* rtv = nullptr; ID3D11ShaderResourceView* srv = nullptr;
        ID3D11Texture2D* depth = nullptr; ID3D11DepthStencilView* dsv = nullptr; uint32_t w = 0, h = 0;
    };

    bool createBackBufferViews();
    void releaseBackBufferViews();
    bool compileShaders(std::string& error);
    bool createPrimitiveMeshes();
    int tubeMeshFor(float innerRatio);
    void drawSky();
    void ensureParticleCapacity(uint32_t count);
    void ensureLineCapacity(uint32_t count);
    void releaseOffscreen(Offscreen& o);
    bool buildOffscreen(Offscreen& o, uint32_t w, uint32_t h);

    HWND hwnd_ = nullptr;
    uint32_t width_ = 0, height_ = 0;
    ID3D11Device* device_ = nullptr;
    ID3D11DeviceContext* context_ = nullptr;
    IDXGISwapChain* swapChain_ = nullptr;
    bool flipModel_ = false;
    ID3D11RenderTargetView* backRTV_ = nullptr;
    ID3D11Texture2D* depthTex_ = nullptr;
    ID3D11DepthStencilView* depthDSV_ = nullptr;

    // Pipeline objects (implementation detail; see Renderer.cpp)
    ID3D11VertexShader* particleVS_ = nullptr; ID3D11PixelShader* particlePS_ = nullptr;
    ID3D11VertexShader* cubeVS_ = nullptr;     ID3D11PixelShader* cubePS_ = nullptr;
    bool particleCubes_ = true;
    ID3D11VertexShader* solidVS_ = nullptr;    ID3D11PixelShader* solidPS_ = nullptr; ID3D11PixelShader* wirePS_ = nullptr;
    ID3D11VertexShader* lineVS_ = nullptr;     ID3D11PixelShader* linePS_ = nullptr;
    ID3D11VertexShader* skyVS_ = nullptr;      ID3D11PixelShader* skyPS_ = nullptr;
    ID3D11VertexShader* groundVS_ = nullptr;   ID3D11PixelShader* groundPS_ = nullptr;
    ID3D11InputLayout* solidLayout_ = nullptr; ID3D11InputLayout* lineLayout_ = nullptr;
    ID3D11Buffer* frameCB_ = nullptr; ID3D11Buffer* objectCB_ = nullptr;
    ID3D11Buffer* particleBuf_ = nullptr; ID3D11ShaderResourceView* particleSRV_ = nullptr; uint32_t particleCap_ = 0;
    ID3D11Buffer* lineVB_ = nullptr; uint32_t lineCap_ = 0;
    ID3D11RasterizerState* rsSolid_ = nullptr; ID3D11RasterizerState* rsNoCull_ = nullptr; ID3D11RasterizerState* rsWire_ = nullptr;
    ID3D11DepthStencilState* dsDefault_ = nullptr; ID3D11DepthStencilState* dsNoWrite_ = nullptr; ID3D11DepthStencilState* dsOff_ = nullptr;
    ID3D11BlendState* bsOpaque_ = nullptr; ID3D11BlendState* bsAlpha_ = nullptr;

    Mesh primitives_[(int)PrimitiveKind::Count];
    std::vector<std::pair<int, Mesh>> tubeMeshes_;   // quantised inner ratio -> mesh
    std::vector<Mesh> meshes_;                        // custom meshes (slot reuse)
    std::vector<Offscreen> offscreens_;
    ViewParams view_;
    float viewportW_ = 1, viewportH_ = 1;
};
