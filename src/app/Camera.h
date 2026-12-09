#pragma once
#include <DirectXMath.h>
#include <algorithm>
#include <cmath>

// Orbit camera in render space (left-handed, Y up).
struct OrbitCamera {
    DirectX::XMFLOAT3 target{0, 0, 0};
    float yaw = -0.65f;     // radians around Y
    float pitch = 0.42f;    // radians above the horizon
    float distance = 3.0f;
    float fovY = 0.80f;

    DirectX::XMFLOAT3 eye() const {
        const float cp = std::cos(pitch);
        return {target.x - std::sin(yaw) * cp * distance, target.y + std::sin(pitch) * distance,
                target.z - std::cos(yaw) * cp * distance};
    }
    DirectX::XMMATRIX view() const {
        const DirectX::XMFLOAT3 e = eye();
        return DirectX::XMMatrixLookAtLH(DirectX::XMLoadFloat3(&e), DirectX::XMLoadFloat3(&target),
                                         DirectX::XMVectorSet(0, 1, 0, 0));
    }
    DirectX::XMMATRIX proj(float aspect) const {
        const float n = std::max(1e-4f, distance * 0.002f);
        return DirectX::XMMatrixPerspectiveFovLH(fovY, std::max(0.01f, aspect), n, distance * 400.f + 100.f);
    }
    void orbit(float dx, float dy) {
        yaw += dx;
        pitch = std::clamp(pitch + dy, -1.55f, 1.55f);
    }
    void zoom(float factor) { distance = std::clamp(distance * factor, 1e-3f, 1e5f); }
    // Pans in the camera plane by a fraction of the view height.
    void pan(float dx, float dy) {
        const float s = distance * std::tan(fovY * 0.5f) * 2.f;
        const float cy = std::cos(yaw), sy = std::sin(yaw);
        const float cp = std::cos(pitch), sp = std::sin(pitch);
        // forward = (sy cp, -sp, cy cp); right and up complete the LH camera frame
        const float right[3] = {cy, 0, -sy};
        const float up[3] = {sp * sy, cp, sp * cy};
        target.x += (-dx * right[0] + dy * up[0]) * s;
        target.y += (-dx * right[1] + dy * up[1]) * s;
        target.z += (-dx * right[2] + dy * up[2]) * s;
    }
    // World ray through a pixel (render space).
    void ray(float px, float py, float width, float height, DirectX::XMFLOAT3& origin, DirectX::XMFLOAT3& dir) const {
        using namespace DirectX;
        const XMMATRIX vp = XMMatrixMultiply(view(), proj(width / std::max(1.f, height)));
        const XMMATRIX inv = XMMatrixInverse(nullptr, vp);
        const float x = 2.f * px / width - 1.f, y = 1.f - 2.f * py / height;
        XMVECTOR a = XMVector3TransformCoord(XMVectorSet(x, y, 0.f, 1.f), inv);
        XMVECTOR b = XMVector3TransformCoord(XMVectorSet(x, y, 1.f, 1.f), inv);
        XMStoreFloat3(&origin, a);
        XMStoreFloat3(&dir, XMVector3Normalize(XMVectorSubtract(b, a)));
    }
};
