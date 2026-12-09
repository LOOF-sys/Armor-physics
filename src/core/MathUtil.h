#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

namespace ap {

constexpr double kPi = 3.14159265358979323846;
constexpr double kBoltzmann = 1.380649e-23;       // J/K
constexpr double kAvogadro = 6.02214076e23;       // 1/mol
constexpr double kElectronVolt = 1.602176634e-19; // J
constexpr double kAmu = 1.66053906660e-27;        // kg
constexpr double kStefanBoltzmann = 5.670374419e-8;
constexpr float kRoomTemp = 293.15f;
constexpr float kGravity = 9.80665f;

struct Vec3 {
    float x = 0.f, y = 0.f, z = 0.f;
    Vec3() = default;
    constexpr Vec3(float x_, float y_, float z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator-() const { return {-x, -y, -z}; }
    Vec3 operator*(float s) const { return {x * s, y * s, z * s}; }
    Vec3 operator/(float s) const { const float r = 1.f / s; return {x * r, y * r, z * r}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    Vec3& operator*=(float s) { x *= s; y *= s; z *= s; return *this; }
    float& operator[](int i) { return (&x)[i]; }
    float operator[](int i) const { return (&x)[i]; }
};
inline Vec3 operator*(float s, const Vec3& v) { return v * s; }
inline float dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline float length2(const Vec3& v) { return dot(v, v); }
inline float length(const Vec3& v) { return std::sqrt(dot(v, v)); }
inline Vec3 normalize(const Vec3& v) { const float l = length(v); return l > 0.f ? v / l : Vec3(0, 0, 0); }
inline Vec3 vmin(const Vec3& a, const Vec3& b) { return {std::min(a.x, b.x), std::min(a.y, b.y), std::min(a.z, b.z)}; }
inline Vec3 vmax(const Vec3& a, const Vec3& b) { return {std::max(a.x, b.x), std::max(a.y, b.y), std::max(a.z, b.z)}; }
inline Vec3 vabs(const Vec3& a) { return {std::fabs(a.x), std::fabs(a.y), std::fabs(a.z)}; }
inline Vec3 vmul(const Vec3& a, const Vec3& b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }

inline float degToRad(float d) { return d * float(kPi / 180.0); }
inline float radToDeg(float r) { return r * float(180.0 / kPi); }
inline float clampf(float v, float lo, float hi) { return v < lo ? lo : (v > hi ? hi : v); }

// True for NaN and +-Inf, independent of /fp:fast.
inline bool isBad(float f) {
    uint32_t u;
    std::memcpy(&u, &f, 4);
    return (u & 0x7f800000u) == 0x7f800000u;
}

// Row-major 3x3 rotation/linear map: out = M * v.
struct Mat3 {
    float m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};

    Vec3 operator*(const Vec3& v) const {
        return {m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
                m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
                m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z};
    }
    Mat3 operator*(const Mat3& b) const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                r.m[i][j] = m[i][0] * b.m[0][j] + m[i][1] * b.m[1][j] + m[i][2] * b.m[2][j];
        return r;
    }
    Mat3 transposed() const {
        Mat3 r;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) r.m[i][j] = m[j][i];
        return r;
    }
    Vec3 column(int c) const { return {m[0][c], m[1][c], m[2][c]}; }

    static Mat3 rotX(float a) {
        Mat3 r; const float c = std::cos(a), s = std::sin(a);
        r.m[1][1] = c; r.m[1][2] = -s; r.m[2][1] = s; r.m[2][2] = c;
        return r;
    }
    static Mat3 rotY(float a) {
        Mat3 r; const float c = std::cos(a), s = std::sin(a);
        r.m[0][0] = c; r.m[0][2] = s; r.m[2][0] = -s; r.m[2][2] = c;
        return r;
    }
    static Mat3 rotZ(float a) {
        Mat3 r; const float c = std::cos(a), s = std::sin(a);
        r.m[0][0] = c; r.m[0][1] = -s; r.m[1][0] = s; r.m[1][1] = c;
        return r;
    }
    // deg.x = pitch about X, deg.y = yaw about Y, deg.z = roll about Z; applied roll, pitch, then yaw.
    static Mat3 fromEulerDeg(const Vec3& deg) {
        return rotY(degToRad(deg.y)) * rotX(degToRad(deg.x)) * rotZ(degToRad(deg.z));
    }
    // Inverse of fromEulerDeg (R = Ry(yaw) Rx(pitch) Rz(roll)); returns (pitch, yaw, roll) in degrees.
    Vec3 toEulerDeg() const {
        const float sx = -m[1][2];
        const float pitch = std::asin(sx < -1.f ? -1.f : (sx > 1.f ? 1.f : sx));
        float yaw, roll;
        if (std::fabs(sx) < 0.9999f) {
            yaw = std::atan2(m[0][2], m[2][2]);
            roll = std::atan2(m[1][0], m[1][1]);
        } else {
            yaw = std::atan2(-m[2][0], m[0][0]);
            roll = 0.f;
        }
        return {radToDeg(pitch), radToDeg(yaw), radToDeg(roll)};
    }
    static Mat3 fromColumns(const Vec3& a, const Vec3& b, const Vec3& c) {
        Mat3 r;
        r.m[0][0] = a.x; r.m[1][0] = a.y; r.m[2][0] = a.z;
        r.m[0][1] = b.x; r.m[1][1] = b.y; r.m[2][1] = b.z;
        r.m[0][2] = c.x; r.m[1][2] = c.y; r.m[2][2] = c.z;
        return r;
    }
};

// Orthonormal frame whose +Z is `forward`.
inline Mat3 frameFromForward(const Vec3& forward) {
    const Vec3 z = normalize(forward);
    const Vec3 up = std::fabs(z.y) > 0.98f ? Vec3(1, 0, 0) : Vec3(0, 1, 0);
    const Vec3 x = normalize(cross(up, z));
    const Vec3 y = cross(z, x);
    return Mat3::fromColumns(x, y, z);
}

} // namespace ap
