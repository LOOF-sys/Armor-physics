// Compressible-gas core used by AirSolver (implemented in Air.cpp, no extra build entry):
//  - GasEos: air (ideal gas, gamma 1.4) mixed with TNT detonation products (JWL),
//    tracked by the products mass fraction Y.
//  - GasGrid: uniform Eulerian grid, conserved variables per cell, dimensionally split
//    MUSCL-Hancock + HLLC sweeps with staircase moving-wall faces.
// The grid can be used on its own (no particles) for verification (Sod tubes etc.).
#pragma once
#include "MathUtil.h"
#include <cstdint>
#include <vector>

namespace ap {

struct GasEos {
    // TNT detonation products, JWL (Dobratz & Crawford, LLNL Explosives Handbook UCRL-52997,
    // 1985, Table 8-7: rho0 1.630 g/cc, D 0.693 cm/us, Pcj 0.210 Mbar, A 3.712 Mbar,
    // B 0.03231 Mbar, R1 4.15, R2 0.95, omega 0.30, E0 0.07 Mbar cc/cc).
    static constexpr float kRho0 = 1630.f;
    static constexpr float kA = 371.2e9f, kB = 3.231e9f, kR1 = 4.15f, kR2 = 0.95f, kOmega = 0.30f;
    static constexpr float kE0 = 7.0e9f;               // J per m^3 of unreacted charge
    static constexpr float kQ = kE0 / kRho0;            // 4.29 MJ/kg
    static constexpr float kDetVel = 6930.f;            // m/s (programmed burn)
    // Air
    static constexpr float kGammaAir = 1.4f;
    static constexpr float kRAir = 287.05f;
    static constexpr float kCvAir = kRAir / (kGammaAir - 1.f);
    // Products as a gas at large expansion: Grueneisen omega, R ~ 275 J/(kg K) (mean molar mass ~30 g/mol)
    static constexpr float kCvProd = 917.f;
    static constexpr float kRProd = kOmega * kCvProd;

    // Mixture Grueneisen coefficient (Dalton mixing, common temperature).
    static inline float gruneisen(float Y) {
        return (Y * kRProd + (1.f - Y) * kRAir) / (Y * kCvProd + (1.f - Y) * kCvAir);
    }
    // JWL written in Mie-Grueneisen form about its lowest (C = 0) isentrope:
    //   p = p_cold(V) + omega rho (e - e_cold(V)),  V = rho0 / rho_p,
    //   p_cold = A e^-R1V + B e^-R2V,  e_cold = (A/R1 e^-R1V + B/R2 e^-R2V) / rho0,
    // which is algebraically identical to the standard JWL form. e - e_cold >= 0 is the
    // physical (thermal) energy; it is what positivity is enforced on. Products compressed
    // beyond the charge density only arise from crushed particles at impact: there the cold
    // curve is frozen at V = 1 (finite stiffness, still a valid EOS).
    struct Cold { float p = 0.f, e = 0.f, dp = 0.f; bool frozen = false; };
    static inline Cold cold(float rhoP) {
        Cold c;
        if (rhoP <= 0.f) return c;
        float V = kRho0 / rhoP;
        if (V > 40.f) return c;
        if (V < 1.f) { V = 1.f; c.frozen = true; }
        const float e1 = std::exp(-kR1 * V), e2 = std::exp(-kR2 * V);
        c.p = kA * e1 + kB * e2;
        c.e = (kA / kR1 * e1 + kB / kR2 * e2) / kRho0;
        c.dp = c.frozen ? 0.f : (kA * kR1 * e1 + kB * kR2 * e2) * V / rhoP; // d p_cold / d rho_p
        return c;
    }
    // p(rho, e, Y), optionally c^2 and the thermal energy e_th = e - Y e_cold.
    // Mixture: p = p_cold(Y rho) + Gamma(Y) rho e_th (Dalton: the products' cold pressure is a
    // partial pressure of their partial density; the thermal parts share one temperature).
    static inline float pressure(float rho, float e, float Y, float* c2 = nullptr, float* eth = nullptr) {
        if (Y <= 1e-6f) {
            const float p = (kGammaAir - 1.f) * rho * e;
            if (c2) *c2 = kGammaAir * p / rho;
            if (eth) *eth = e;
            return p;
        }
        const float G = gruneisen(Y);
        const Cold c = cold(Y * rho);
        const float et = e - Y * c.e;
        const float p = c.p + G * rho * et;
        if (c2) *c2 = std::max(1e-6f, Y * c.dp + G * (1.f + G) * et + (c.frozen ? G * c.p / rho : 0.f));
        if (eth) *eth = et;
        return p;
    }
    // e(rho, p, Y): inverse of pressure(); eth (optional) receives the thermal part.
    static inline float energy(float rho, float p, float Y, float* eth = nullptr) {
        if (Y <= 1e-6f) {
            const float e = p / ((kGammaAir - 1.f) * rho);
            if (eth) *eth = e;
            return e;
        }
        const Cold c = cold(Y * rho);
        const float et = (p - c.p) / (gruneisen(Y) * rho);
        if (eth) *eth = et;
        return Y * c.e + et;
    }
    static inline float thermal(float rho, float e, float Y) {
        if (Y <= 1e-6f) return e;
        return e - Y * cold(Y * rho).e;
    }
    static inline float coldEnergy(float rho, float Y) { return Y <= 1e-6f ? 0.f : Y * cold(Y * rho).e; }
};

// Conserved state indices
enum GasVar : int { GV_RHO = 0, GV_MX, GV_MY, GV_MZ, GV_E, GV_RY, GV_COUNT };

class GasGrid {
public:
    enum CellType : uint8_t { CELL_FLUID = 0, CELL_SOLID = 1, CELL_WALL = 2, CELL_VOID = 3 };
    static constexpr int kBrick = 4; // face-record / activity brick edge (cells)

    // ---- geometry / state ----
    int nx = 0, ny = 0, nz = 0;
    size_t n = 0;
    float dx = 0.f;
    Vec3 origin{0, 0, 0};             // corner of cell (0,0,0)
    float pAmb = 101325.f, rhoAmb = 1.2f, eAmb = 2.1e5f, tAmb = 293.15f;
    std::vector<float> q[GV_COUNT];   // conserved per unit volume: rho, rho u, rho v, rho w, E, rho Y
    std::vector<uint8_t> type;        // CellType
    std::vector<uint8_t> fblk;        // bit d: face between this cell and its +d neighbour is crossed by a solid
    // Low domain faces that reflect (symmetry planes) instead of outflow; bit d. Verification only.
    uint8_t reflectLow = 0;
    int limiter = 2;                  // slope limiter: 1 = van Leer (harmonic), 2 = monotonised central

    // ---- wall face records (allocated per brick of kBrick^3 cells near solids) ----
    // Side s = 2 d + h: h = 0 seen from the low cell (wall at its +d face), 1 from the high cell.
    int bx = 0, by = 0, bz = 0;
    std::vector<int32_t> brickSlot;   // per brick: record slot or -1
    std::vector<uint64_t> hit;        // per slot*64*6: packed (depth, particle) of the first solid along the segment
    std::vector<float> wsum, vsum;    // receiver weight sum, weighted wall normal velocity
    std::vector<float> imp, wrk;      // accumulated gauge-pressure impulse on the solid (N s, +d) and work (J)
    int slots = 0;

    // ---- activity (bricks that changed or neighbour a change) ----
    std::vector<uint8_t> brickActive, brickRaw, brickForce;
    bool useActivity = true;
    bool activityValid = false;       // false: next updateActivity scans every brick
    float activityTol = 1e-5f;        // relative deviation from ambient that marks a brick active

    // ---- per-update ledgers (doubles; reset by the caller) ----
    struct Ledger {
        double outMass = 0, outMom[3] = {0, 0, 0}, outEnergy = 0, outY = 0; // through the domain boundary
        double wallMom[3] = {0, 0, 0}, wallEnergy = 0;   // left the gas through wall faces (absolute pressure)
        double unassignedMom[3] = {0, 0, 0}, unassignedEnergy = 0; // part not handed to particles (ambient / no receiver)
        double floorMass = 0, floorEnergy = 0;           // created by positivity floors
        int firstOrderPencils = 0, flooredCells = 0;
    } led;

    // ---- API ----
    void allocate(int nx, int ny, int nz, float dx, const Vec3& origin, float pAmbient, float tAmbient);
    size_t index(int i, int j, int k) const { return size_t(i) + size_t(nx) * (size_t(j) + size_t(ny) * size_t(k)); }
    Vec3 center(int i, int j, int k) const {
        return {origin.x + (i + 0.5f) * dx, origin.y + (j + 0.5f) * dx, origin.z + (k + 0.5f) * dx};
    }
    void setPrimitive(size_t c, float rho, const Vec3& u, float p, float Y);
    void primitive(size_t c, float& rho, Vec3& u, float& p, float& Y) const;
    float pressureAt(size_t c) const;
    // Largest |u_d| + c over fluid cells (all three directions).
    float maxWaveSpeed() const;
    // Advances the gas by dt (no coupling bookkeeping beyond the ledger), CFL-substepped.
    int advance(double dt, float cfl = 0.5f, float extraSpeed = 0.f);
    // One directional sweep of length dt over all pencils.
    void sweep(int d, float dt);
    // Brick activity: recomputes which bricks differ from the ambient state (dilated by one brick).
    void updateActivity(bool all);
    void setAllActive();
    int recordIndex(size_t cell, int side) const {
        const int i = int(cell % size_t(nx)), j = int((cell / size_t(nx)) % size_t(ny)), k = int(cell / (size_t(nx) * ny));
        const int b = (i / kBrick) + bx * ((j / kBrick) + by * (k / kBrick));
        const int s = brickSlot[b];
        if (s < 0) return -1;
        const int local = (i % kBrick) + kBrick * ((j % kBrick) + kBrick * (k % kBrick));
        return (s * kBrick * kBrick * kBrick + local) * 6 + side;
    }
    int recordIndex(int i, int j, int k, int side) const {
        const int b = (i / kBrick) + bx * ((j / kBrick) + by * (k / kBrick));
        const int s = brickSlot[b];
        if (s < 0) return -1;
        const int local = (i % kBrick) + kBrick * ((j % kBrick) + kBrick * (k % kBrick));
        return (s * kBrick * kBrick * kBrick + local) * 6 + side;
    }
    // Totals (double): mass, momentum, total energy, products mass over all cells (fluid + dormant).
    void totals(double& mass, double mom[3], double& energy, double& prodMass) const;

    int substepCount = 0;             // sweeps-direction alternation counter
};

} // namespace ap
