// Quasi-static electrical conduction through the particle network.
//
// Every conducting particle is a node; intact bonds, touching (non-bonded)
// neighbours and dielectric-breakdown arcs are conductances. For each source a
// unit-voltage Dirichlet problem (terminal A = 1 V, B = 0 V) is solved with
// Jacobi-preconditioned conjugate gradients, warm-started from the previous
// solution. The network conductance G of each source then couples to its
// external circuit (voltage source, current source or capacitor bank with
// internal resistance), and the unit fields are scaled by the terminal voltage
// every step. Joule heating uses the same conductances as the solve, so the
// energy taken from the sources equals the heat deposited. Lorentz forces use the
// current density times the external field plus the self-field of the currents
// (clustered, regularised Biot-Savart).
#include "Electric.h"
#include "HashGrid.h"
#include "Parallel.h"
#include "Simulation.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>

namespace ap {

namespace {

constexpr double kMu0Over4Pi = 1e-7;    // T m / A
constexpr double kSigmaMin = 1e-6;      // S/m: below this a particle is an insulator
constexpr double kPlasmaSigma = 1e4;    // S/m: arc channel conductivity
constexpr double kGOpen = 1e-9;         // S: below this a source sees an open circuit
constexpr int kMaxArcs = 4096;
constexpr int kMaxClusters = 2000;
constexpr float kContactRange = 2.0f;   // electrical contact reach (x spacing): touching parts' lattices can sit up to ~2h apart
constexpr float kArcRange = 4.0f;       // breakdown search reach (x spacing)
constexpr double kContactFactor = 0.6;  // contact conductance = factor * sigma * h * weight
constexpr int kTopoInterval = 256;      // fallback steps between contact-topology refreshes
constexpr float kTopoMove = 0.25f;      // refresh once any network particle moved this far (x spacing)
constexpr int kMinTopoGap = 16;         // minimum steps between damage-triggered refreshes
constexpr int kFieldInterval = 32;      // steps between self-field recomputations
constexpr int kMaxCgIterations = 250;   // per solve; warm starts carry convergence forward

inline double nowSec() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
constexpr int kMaxSolveInterval = 128;

inline bool insideBox(const Vec3& p, const Vec3& c, const Vec3& size) {
    return std::fabs(p.x - c.x) <= 0.5f * size.x && std::fabs(p.y - c.y) <= 0.5f * size.y &&
           std::fabs(p.z - c.z) <= 0.5f * size.z;
}

inline double harmonicD(double a, double b) { return (a + b) > 0.0 ? 2.0 * a * b / (a + b) : 0.0; }

double sigmaOf(const Simulation& sim, uint32_t i) {
    const ParticleStore& s = sim.store();
    if (s.flags[i] & PF_DEAD) return 0.0;
    const Material& m = sim.materials()[s.mat[i]];
    const double rho0 = std::max(1e-10, (double)m.resistivity);
    double rho = rho0 * (1.0 + m.resistivityTempCoeff * (double(s.temp[i]) - 293.0));
    rho = std::max(rho, 0.05 * rho0);
    // Phase: melt 0..1 = melted fraction, 1..2 = 1 + vaporised fraction. Liquid metal
    // conducts about half as well; the vapour is treated as an insulating gas (arcs
    // are handled separately), which is what interrupts an exploding wire.
    const float ph = s.melt[i];
    if (ph >= 2.f) return 0.0;
    if (ph >= 1.f) rho *= 2.0 * (1.0 + 50.0 * (ph - 1.0));
    const double sigma = 1.0 / rho;
    return sigma >= kSigmaMin ? sigma : 0.0;
}

} // namespace

struct ElectricSolver::Impl {
    struct Comp {
        ElectricComponent def;
        std::vector<uint32_t> A, B;
        bool bound = false;
        double capV = 0;       // capacitor voltage
        double G = 0;          // network conductance between the terminals (S) at the last solve
        double Gest = 0;       // first-order (variational) update of G for the present temperatures
        double prevG = -1;
        double U = 0;          // terminal voltage this step
        double I = 0;          // effective (rms) current through the network this step
        double Istate = 0;     // loop current at the end of the step (inductor state)
        bool on = false;
        std::vector<float> phi;    // unit-voltage potential per particle
        std::vector<float> heat;   // Joule power per particle at 1 V (W)
        std::vector<Vec3> j;       // current density per particle at 1 V (A/m^2)
        std::vector<Vec3> b;       // self magnetic field per particle at 1 V (T)
        std::vector<uint32_t> reach;   // particles connected to this source's terminals
        std::vector<uint32_t> freeNodes;
        std::vector<uint32_t> activeRows; // free nodes + terminal nodes bordering another potential
        std::vector<uint8_t> role;     // 0 free / unreached, 1 terminal A, 2 terminal B
    };
    struct Arc { uint32_t a, b; float r; float g; float current; };

    std::vector<Comp> comps;
    ElectricSettings settings;
    std::vector<ElectricComponentState> states;
    std::vector<ArcSegment> arcSegs;
    std::vector<Arc> arcs;
    double joule = 0;
    bool anyBound = false;
    size_t n = 0;
    float h = 0;

    // Conductance network over all conducting particles (CSR by particle).
    std::vector<uint32_t> rowStart;
    std::vector<uint32_t> col;
    std::vector<float> geom;      // bond/contact: g = geom * sigma_h; arc: g = geom * plasma sigma
    std::vector<uint8_t> etype;   // 0 bond, 1 contact, 2 arc
    std::vector<float> g;
    std::vector<double> diag;
    std::vector<float> sigma;         // current sigma (refresh) per particle
    std::vector<float> sigmaSolved;   // sigma used in the last solve
    std::vector<float> ratio;         // sigma now / sigma solved (per particle)
    std::vector<float> rho0, tcoef;   // per particle resistivity at 293 K and its temperature coefficient
    std::vector<Vec3> posAtTopo;      // positions when the topology was built
    float maxMove2 = 0;               // largest squared displacement since then
    std::vector<uint8_t> inNet;
    std::vector<uint32_t> netNodes;   // union of reach sets
    std::vector<uint32_t> refreshRows; // union of active rows (only these need conductances)
    uint64_t checksum = 0;
    bool topoDirty = true, solveDirty = true;
    int sinceTopo = 0, sinceSolve = 0, solveInterval = 2;

    // PCG scratch (particle indexed)
    std::vector<double> x, r, z, p, q;
    bool fieldDirty = true;
    int sinceField = 0;
    // profiling (ELEC_PROFILE=1)
    double tTopo = 0, tSolve = 0, tField = 0, tApply = 0, tCheck = 0, tTotal = 0;
    long nTopo = 0, nSolve = 0, nField = 0, nIter = 0, nSteps = 0;
    ~Impl() {
        if (std::getenv("ELEC_PROFILE") && nSteps > 0)
            std::printf("[electric profile] steps=%ld topo=%ld (%.1f ms) solves=%ld (%.1f ms, %ld CG it) fields=%ld (%.1f ms) apply %.1f ms check %.1f ms total %.1f ms\n",
                        nSteps, nTopo, tTopo * 1e3, nSolve, tSolve * 1e3, nIter, nField, tField * 1e3, tApply * 1e3, tCheck * 1e3,
                        tTotal * 1e3);
    }

    void buildTopology(Simulation& sim);
    void refreshConductance(Simulation& sim);
    void solve(Simulation& sim, Comp& c);
    void computeField(Simulation& sim, Comp& c);
    void detectArcs(Simulation& sim);
    uint64_t topologyChecksum(const Simulation& sim, double& maxDrift);
};

// ---------------------------------------------------------------------------
// Topology: CSR adjacency over conducting particles, reach sets per source.
// ---------------------------------------------------------------------------
void ElectricSolver::Impl::buildTopology(Simulation& sim) {
    ParticleStore& s = sim.store();
    const int N = (int)n;
    sigma.assign(n, 0.f);
    rho0.resize(n);
    tcoef.resize(n);
    for (size_t i = 0; i < n; ++i) {
        const Material& m = sim.materials()[s.mat[i]];
        rho0[i] = std::max(1e-10f, m.resistivity);
        tcoef[i] = m.resistivityTempCoeff;
    }
    for (Comp& c : comps)
        if (c.bound) { std::fill(c.heat.begin(), c.heat.end(), 0.f); std::fill(c.j.begin(), c.j.end(), Vec3()); }
    parallelChunks(N, 4096, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) sigma[i] = (float)sigmaOf(sim, uint32_t(i));
    });
    // Terminal particles always take part (even if their material is a poor conductor).
    for (Comp& c : comps) {
        if (!c.bound) continue;
        for (uint32_t i : c.A) if (sigma[i] <= 0.f && !(s.flags[i] & PF_DEAD)) sigma[i] = (float)kSigmaMin;
        for (uint32_t i : c.B) if (sigma[i] <= 0.f && !(s.flags[i] & PF_DEAD)) sigma[i] = (float)kSigmaMin;
    }

    // Contact grid over conducting particles only.
    std::vector<uint8_t> skip(n);
    for (size_t i = 0; i < n; ++i) skip[i] = sigma[i] > 0.f ? 0 : 1;
    HashGrid grid;
    const float reach = kContactRange * h;
    grid.build(s.pos.data(), n, reach, skip.data(), 1);

    // Non-bonded contact pairs. Only particles on a free surface, with broken bonds or
    // without bonds can touch a non-bonded neighbour, so only they search. A pair found
    // from one side only is still recorded once and inserted in both rows (symmetric).
    std::vector<uint8_t> searcher(n, 0);
    parallelChunks(N, 8192, [&](int b, int e, int) {
        for (int i = b; i < e; ++i)
            searcher[i] = sigma[i] > 0.f && ((s.flags[i] & PF_NOBOND) || s.contact[i] || s.intact[i] < s.bCount[i] ||
                                             s.intact[i] < s.bulkBonds[i]);
    });
    struct CPair { uint32_t a, b; float gm; };
    const int nt = maxThreads() + 1;
    std::vector<std::vector<CPair>> tpairs(nt);
    parallelChunks(N, 1024, [&](int b, int e, int t) {
        std::vector<CPair>& out = tpairs[t];
        for (int ii = b; ii < e; ++ii) {
            const uint32_t i = uint32_t(ii);
            if (!searcher[i]) continue;
            const Vec3 pi = s.pos[i];
            grid.forEachNear(pi, [&](uint32_t j) {
                if (j == i || (searcher[j] && j < i)) return; // both search: keep the i < j copy
                const float r = length(s.pos[j] - pi);
                if (r >= reach) return;
                if (s.group[j] == s.group[i]) {
                    for (uint32_t k = s.bStart[i], k1 = k + s.bCount[i]; k < k1; ++k)
                        if (s.bJ[k] == j) return; // intact bond already conducts
                }
                const float w = clampf((reach - r) / (reach - h), 0.f, 1.f);
                if (w > 0.f) out.push_back({i, j, float(kContactFactor) * h * w});
            });
        }
    });
    std::vector<uint32_t> cStart(n + 1, 0);
    for (const auto& v : tpairs)
        for (const CPair& p : v) { ++cStart[p.a + 1]; ++cStart[p.b + 1]; }
    for (size_t i = 0; i < n; ++i) cStart[i + 1] += cStart[i];
    std::vector<uint32_t> cCol(cStart[n]);
    std::vector<float> cGeom(cStart[n]);
    {
        std::vector<uint32_t> cur(cStart.begin(), cStart.end() - 1);
        for (const auto& v : tpairs)
            for (const CPair& p : v) {
                cCol[cur[p.a]] = p.b; cGeom[cur[p.a]++] = p.gm;
                cCol[cur[p.b]] = p.a; cGeom[cur[p.b]++] = p.gm;
            }
    }

    // Arc adjacency (both directions).
    std::unordered_map<uint32_t, std::vector<uint32_t>> arcAdj;            // particle -> arc indices
    for (uint32_t a = 0; a < arcs.size(); ++a) {
        arcAdj[arcs[a].a].push_back(a);
        arcAdj[arcs[a].b].push_back(a);
    }

    auto gather = [&](uint32_t i, auto&& emit) {
        if (sigma[i] <= 0.f) return;
        const float Vi = s.vol[i];
        for (uint32_t k = s.bStart[i], k1 = k + s.bCount[i]; k < k1; ++k) {
            const uint32_t jb = s.bJ[k];
            if ((jb & kBondBroken) || (s.bJ[s.bTwin[k]] & kBondBroken)) continue; // keep the matrix symmetric
            if (sigma[jb] <= 0.f) continue;
            const float mw = std::max(s.mw[i], s.mw[jb]);
            if (mw <= 0.f) continue;
            emit(jb, 6.f * Vi * s.vol[jb] / mw, uint8_t(0));
        }
        for (uint32_t k = cStart[i]; k < cStart[i + 1]; ++k) emit(cCol[k], cGeom[k], uint8_t(1));
        auto it = arcAdj.find(i);
        if (it != arcAdj.end())
            for (uint32_t a : it->second) {
                const Arc& arc = arcs[a];
                const uint32_t j = arc.a == i ? arc.b : arc.a;
                const float rad = 0.5f * h;
                emit(j, float(kPi) * rad * rad / std::max(arc.r, 0.1f * h), uint8_t(2));
            }
    };

    rowStart.assign(n + 1, 0);
    parallelChunks(N, 1024, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            uint32_t cnt = 0;
            gather(uint32_t(i), [&](uint32_t, float, uint8_t) { ++cnt; });
            rowStart[size_t(i) + 1] = cnt;
        }
    });
    for (size_t i = 0; i < n; ++i) rowStart[i + 1] += rowStart[i];
    const size_t nnz = rowStart[n];
    col.resize(nnz);
    geom.resize(nnz);
    etype.resize(nnz);
    g.resize(nnz);
    parallelChunks(N, 1024, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            uint32_t w = rowStart[i];
            gather(uint32_t(i), [&](uint32_t j, float gm, uint8_t t) {
                col[w] = j; geom[w] = gm; etype[w] = t; ++w;
            });
        }
    });

    // Reach sets (BFS from each source's terminals).
    inNet.assign(n, 0);
    std::vector<uint8_t> seen(n);
    std::vector<uint32_t> queue;
    for (Comp& c : comps) {
        c.reach.clear();
        c.freeNodes.clear();
        if (!c.bound) continue;
        std::fill(seen.begin(), seen.end(), 0);
        queue.clear();
        for (uint32_t i : c.A) if (!seen[i] && sigma[i] > 0.f) { seen[i] = 1; queue.push_back(i); }
        for (uint32_t i : c.B) if (!seen[i] && sigma[i] > 0.f) { seen[i] = 1; queue.push_back(i); }
        for (size_t qh = 0; qh < queue.size(); ++qh) {
            const uint32_t i = queue[qh];
            for (uint32_t k = rowStart[i]; k < rowStart[i + 1]; ++k) {
                const uint32_t j = col[k];
                if (!seen[j]) { seen[j] = 1; queue.push_back(j); }
            }
        }
        c.reach = queue;
        std::sort(c.reach.begin(), c.reach.end());
        c.activeRows.clear();
        for (uint32_t i : c.reach) {
            inNet[i] = 1;
            if (c.role[i] == 0) { c.freeNodes.push_back(i); c.activeRows.push_back(i); continue; }
            // Terminal node: fixed at 1 V (A) or 0 V (B) for this source.
            c.phi[i] = c.role[i] == 1 ? 1.f : 0.f;
            for (uint32_t k = rowStart[i]; k < rowStart[i + 1]; ++k)
                if (c.role[col[k]] != c.role[i]) { c.activeRows.push_back(i); break; }
        }
    }
    {
        std::vector<uint8_t> mark(n, 0);
        refreshRows.clear();
        for (Comp& c : comps)
            for (uint32_t i : c.activeRows)
                if (!mark[i]) { mark[i] = 1; refreshRows.push_back(i); }
        std::sort(refreshRows.begin(), refreshRows.end());
    }
    netNodes.clear();
    for (size_t i = 0; i < n; ++i) {
        if (inNet[i]) netNodes.push_back(uint32_t(i));
        else { s.potential[i] = 0.f; s.currentDensity[i] = 0.f; }
    }
    posAtTopo = s.pos;
    double drift = 0;
    checksum = topologyChecksum(sim, drift);
    topoDirty = false;
    solveDirty = true;
    sinceTopo = 0;
}

// Per-step state check over the network nodes: a damage/phase checksum, the
// largest relative conductivity drift since the last solve, ratio[] = sigma now /
// sigma solved, and each source's variational conductance estimate
// Gest = sum_i heat_i * ratio_i.
uint64_t ElectricSolver::Impl::topologyChecksum(const Simulation& sim, double& maxDrift) {
    if (ratio.size() != n) ratio.assign(n, 1.f);
    const ParticleStore& s = sim.store();
    const int nn = (int)netNodes.size();
    const int nc = (int)comps.size();
    const int nt = maxThreads() + 1;
    struct alignas(64) Acc { uint64_t sum = 0; double drift = 0; float move2 = 0; double g[8] = {}; };
    std::vector<Acc> acc(nt);
    std::vector<double> extraG(nc > 8 ? size_t(nt) * nc : 0, 0.0);
    // Large chunks: this pass is light, so avoid parallel overhead on small networks.
    parallelChunks(nn, 16384, [&](int b, int e, int t) {
        Acc& a = acc[t];
        for (int k = b; k < e; ++k) {
            const uint32_t i = netNodes[k];
            const float ph = s.melt[i];
            a.sum += uint64_t(s.intact[i]) * 7u + ((s.flags[i] & PF_DEAD) ? 100003u : 0u) + (ph >= 1.f ? 31u : 0u) +
                     (ph >= 2.f ? 1009u : 0u);
            float w = 1.f;
            if (i < sigmaSolved.size() && sigmaSolved[i] > 0.f) {
                double rho = rho0[i] * (1.0 + tcoef[i] * (double(s.temp[i]) - 293.0));
                rho = std::max(rho, 0.05 * rho0[i]);
                double now = 0.0;
                if (!(s.flags[i] & PF_DEAD) && ph < 2.f) {
                    if (ph >= 1.f) rho *= 2.0 * (1.0 + 50.0 * (ph - 1.0));
                    now = 1.0 / rho;
                    if (now < kSigmaMin) now = 0.0;
                }
                const double rt = now / sigmaSolved[i];
                w = (float)std::min(rt, 10.0);
                a.drift = std::max(a.drift, std::fabs(rt - 1.0));
            }
            ratio[i] = w;
            if (i < posAtTopo.size()) a.move2 = std::max(a.move2, length2(s.pos[i] - posAtTopo[i]));
            for (int c = 0; c < nc; ++c) {
                const double hc = double(comps[c].bound ? comps[c].heat[i] : 0.f) * w;
                if (c < 8) a.g[c] += hc; else extraG[size_t(t) * nc + c] += hc;
            }
        }
    });
    uint64_t sum = 0;
    double drift = 0;
    for (int c = 0; c < nc; ++c) comps[c].Gest = 0;
    maxMove2 = 0;
    for (int t = 0; t < nt; ++t) {
        sum += acc[t].sum;
        drift = std::max(drift, acc[t].drift);
        maxMove2 = std::max(maxMove2, acc[t].move2);
        for (int c = 0; c < nc; ++c) comps[c].Gest += c < 8 ? acc[t].g[c] : extraG[size_t(t) * nc + c];
    }
    maxDrift = drift;
    return sum;
}

void ElectricSolver::Impl::refreshConductance(Simulation& sim) {
    const int N = (int)netNodes.size();
    parallelChunks(N, 2048, [&](int b, int e, int) {
        for (int k = b; k < e; ++k) {
            const uint32_t i = netNodes[k];
            sigma[i] = (float)sigmaOf(sim, i);
            if (sigma[i] <= 0.f) sigma[i] = (float)kSigmaMin; // terminal on an insulator
        }
    });
    if (diag.size() != n) diag.assign(n, 0.0);
    const int NR = (int)refreshRows.size();
    parallelChunks(NR, 1024, [&](int b, int e, int) {
        for (int k = b; k < e; ++k) {
            const uint32_t i = refreshRows[k];
            double d = 0;
            for (uint32_t m = rowStart[i]; m < rowStart[i + 1]; ++m) {
                const uint32_t j = col[m];
                double gm;
                if (etype[m] == 2) gm = geom[m] * kPlasmaSigma;
                else gm = geom[m] * harmonicD(sigma[i], std::max(sigma[j], (float)kSigmaMin));
                g[m] = (float)gm;
                d += gm;
            }
            diag[i] = d;
        }
    });
    sigmaSolved = sigma;
    // Arc conductances (for current bookkeeping)
    for (Arc& a : arcs) a.g = float(kPi * 0.25 * h * h / std::max(a.r, 0.1f * h) * kPlasmaSigma);
}

// ---------------------------------------------------------------------------
// Unit-voltage solve for one source: Jacobi-preconditioned CG on free nodes.
// ---------------------------------------------------------------------------
void ElectricSolver::Impl::solve(Simulation& sim, Comp& c) {
    const ParticleStore& s = sim.store();
    c.G = 0;
    if (!c.bound || c.reach.empty()) return;
    x.resize(n); r.resize(n); z.resize(n); p.resize(n); q.resize(n);
    const std::vector<uint32_t>& F = c.freeNodes;
    const int nf = (int)F.size();
    for (uint32_t i : c.reach) {
        x[i] = c.role[i] == 1 ? 1.0 : (c.role[i] == 2 ? 0.0 : (double)c.phi[i]);
        p[i] = 0.0;
    }
    const int nt = maxThreads() + 1;
    std::vector<double> red(nt), red2(nt);
    auto reduce = [&](std::vector<double>& v) { double t = 0; for (double a : v) t += a; std::fill(v.begin(), v.end(), 0.0); return t; };

    // r = b - A x  (computed as sum_j g (x_j - x_i) using Dirichlet values in x); b-norm for tolerance.
    std::fill(red.begin(), red.end(), 0.0);
    std::fill(red2.begin(), red2.end(), 0.0);
    parallelChunks(nf, 1024, [&](int b, int e, int t) {
        double lr = 0, lb = 0;
        for (int k = b; k < e; ++k) {
            const uint32_t i = F[k];
            double acc = 0, bb = 0;
            for (uint32_t m = rowStart[i]; m < rowStart[i + 1]; ++m) {
                const uint32_t j = col[m];
                acc += g[m] * (x[j] - x[i]);
                if (c.role[j] == 1) bb += g[m];
            }
            r[i] = acc;
            z[i] = diag[i] > 0 ? acc / diag[i] : 0.0;
            p[i] = z[i];
            lr += acc * z[i];
            lb += bb * bb;
        }
        red[t] += lr;
        red2[t] += lb;
    });
    double rz = reduce(red);
    const double bnorm = std::sqrt(reduce(red2));
    const double tol = 3e-5 * std::max(bnorm, 1e-300);
    const int maxIt = kMaxCgIterations;
    if (nf > 0 && bnorm > 0) {
        for (int it = 0; it < maxIt; ++it) {
            ++nIter;
            // q = A p ; pq = p.q
            parallelChunks(nf, 1024, [&](int b, int e, int t) {
                double lpq = 0;
                for (int k = b; k < e; ++k) {
                    const uint32_t i = F[k];
                    double acc = diag[i] * p[i];
                    for (uint32_t m = rowStart[i]; m < rowStart[i + 1]; ++m) acc -= g[m] * p[col[m]];
                    q[i] = acc;
                    lpq += p[i] * acc;
                }
                red[t] += lpq;
            });
            const double pq = reduce(red);
            if (!(pq > 0)) break;
            const double alpha = rz / pq;
            parallelChunks(nf, 2048, [&](int b, int e, int t) {
                double lrz = 0, lrr = 0;
                for (int k = b; k < e; ++k) {
                    const uint32_t i = F[k];
                    x[i] += alpha * p[i];
                    r[i] -= alpha * q[i];
                    z[i] = diag[i] > 0 ? r[i] / diag[i] : 0.0;
                    lrz += r[i] * z[i];
                    lrr += r[i] * r[i];
                }
                red[t] += lrz;
                red2[t] += lrr;
            });
            const double rzNew = reduce(red);
            const double rnorm = std::sqrt(reduce(red2));
            if (rnorm <= tol) break;
            const double beta = rzNew / rz;
            rz = rzNew;
            parallelChunks(nf, 2048, [&](int b, int e, int) {
                for (int k = b; k < e; ++k) { const uint32_t i = F[k]; p[i] = z[i] + beta * p[i]; }
            });
        }
    }

    // Unit fields: potential, Joule power, current density (terminal interiors carry none).
    const int nr = (int)c.activeRows.size();
    parallelChunks(nr, 1024, [&](int b, int e, int t) {
        double lg = 0;
        for (int k = b; k < e; ++k) {
            const uint32_t i = c.activeRows[k];
            const double xi = x[i];
            double hsum = 0;
            Vec3 jv(0, 0, 0);
            const Vec3 pi = s.pos[i];
            for (uint32_t m = rowStart[i]; m < rowStart[i + 1]; ++m) {
                const uint32_t j = col[m];
                const double dphi = xi - x[j];
                const double cur = g[m] * dphi; // current i -> j
                hsum += cur * dphi;
                jv += (s.pos[j] - pi) * float(cur);
            }
            c.phi[i] = (float)xi;
            c.heat[i] = float(0.5 * hsum);
            c.j[i] = jv * (0.5f / std::max(1e-30f, s.vol[i]));
            lg += 0.5 * hsum;
        }
        red[t] += lg;
    });
    c.G = reduce(red);
}

// ---------------------------------------------------------------------------
// Self magnetic field per volt: regularised Biot-Savart between clusters of
// current elements (J V), evaluated at cluster centres.
// ---------------------------------------------------------------------------
void ElectricSolver::Impl::computeField(Simulation& sim, Comp& c) {
    const ParticleStore& s = sim.store();
    for (uint32_t i : c.reach) c.b[i] = Vec3();
    float jmax = 0;
    for (uint32_t i : c.reach) jmax = std::max(jmax, length(c.j[i]));
    if (!(jmax > 0)) return;
    std::vector<uint32_t> el;
    for (uint32_t i : c.reach)
        if (length(c.j[i]) > 1e-6f * jmax) el.push_back(i);
    if (el.empty()) return;

    float cs = 2.f * h;
    std::vector<int> cl(el.size());
    std::unordered_map<uint64_t, int> map;
    for (int attempt = 0; attempt < 30; ++attempt) {
        map.clear();
        map.reserve(el.size() / 4 + 16);
        const float inv = 1.f / cs;
        bool overflow = false;
        for (size_t e = 0; e < el.size(); ++e) {
            const Vec3& pp = s.pos[el[e]];
            const int64_t ix = (int64_t)std::floor(pp.x * inv), iy = (int64_t)std::floor(pp.y * inv),
                          iz = (int64_t)std::floor(pp.z * inv);
            const uint64_t key = (uint64_t(ix + (1 << 20)) << 42) | (uint64_t(iy + (1 << 20)) << 21) | uint64_t(iz + (1 << 20));
            auto it = map.find(key);
            if (it == map.end()) {
                if ((int)map.size() >= kMaxClusters) { overflow = true; break; }
                it = map.emplace(key, (int)map.size()).first;
            }
            cl[e] = it->second;
        }
        if (!overflow) break;
        cs *= 1.35f;
    }
    const int nc = (int)map.size();
    std::vector<Vec3> cen(nc), mom(nc), field(nc);
    std::vector<int> cnt(nc, 0);
    std::vector<double> cx(nc, 0), cy(nc, 0), cz(nc, 0);
    for (size_t e = 0; e < el.size(); ++e) {
        const uint32_t i = el[e];
        const int k = cl[e];
        cx[k] += s.pos[i].x; cy[k] += s.pos[i].y; cz[k] += s.pos[i].z;
        ++cnt[k];
        mom[k] += c.j[i] * s.vol[i];
    }
    for (int k = 0; k < nc; ++k) cen[k] = Vec3(float(cx[k] / cnt[k]), float(cy[k] / cnt[k]), float(cz[k] / cnt[k]));
    const double eps2 = 0.25 * double(cs) * cs;
#pragma omp parallel for schedule(dynamic, 16)
    for (int a = 0; a < nc; ++a) {
        double bx = 0, by = 0, bz = 0;
        const Vec3 ca = cen[a];
        for (int b = 0; b < nc; ++b) {
            if (b == a) continue;
            const double dx = double(ca.x) - cen[b].x, dy = double(ca.y) - cen[b].y, dz = double(ca.z) - cen[b].z;
            const double d2 = dx * dx + dy * dy + dz * dz + eps2;
            const double inv3 = 1.0 / (d2 * std::sqrt(d2));
            const Vec3& m = mom[b];
            bx += (m.y * dz - m.z * dy) * inv3;
            by += (m.z * dx - m.x * dz) * inv3;
            bz += (m.x * dy - m.y * dx) * inv3;
        }
        field[a] = Vec3(float(bx * kMu0Over4Pi), float(by * kMu0Over4Pi), float(bz * kMu0Over4Pi));
    }
    for (size_t e = 0; e < el.size(); ++e) c.b[el[e]] = field[cl[e]];
}

// ---------------------------------------------------------------------------
// Dielectric breakdown: network surface particles facing a gap whose field
// exceeds the breakdown strength open a plasma channel. Channels carrying more
// than 1 A survive the next refresh.
// ---------------------------------------------------------------------------
void ElectricSolver::Impl::detectArcs(Simulation& sim) {
    const ParticleStore& s = sim.store();
    std::vector<Arc> keep;
    for (const Arc& a : arcs)
        if (std::fabs(a.current) > 1.f && !(s.flags[a.a] & PF_DEAD) && !(s.flags[a.b] & PF_DEAD)) {
            Arc k = a;
            k.r = length(s.pos[a.a] - s.pos[a.b]);
            if (k.r < kArcRange * 2.f * h) keep.push_back(k);
        }
    arcs.swap(keep);
    if (!settings.arcs || netNodes.empty()) return;

    // Candidates: network particles on a free surface.
    std::vector<uint8_t> skip(n, 1);
    size_t nCand = 0;
    for (uint32_t i : netNodes) {
        if (s.flags[i] & PF_DEAD) continue;
        const bool surface = (s.flags[i] & PF_NOBOND) || s.contact[i] || s.intact[i] < s.bulkBonds[i];
        if (surface) { skip[i] = 0; ++nCand; }
    }
    if (nCand == 0) return;
    HashGrid grid;
    const float range = kArcRange * h;
    grid.build(s.pos.data(), n, range, skip.data(), 1);
    const float contactReach = kContactRange * h;
    std::vector<uint8_t> hasArc(n, 0);
    for (const Arc& a : arcs) { hasArc[a.a] = 1; hasArc[a.b] = 1; }
    const float Ebd = std::max(1e3f, settings.airBreakdownField);
    for (uint32_t i : netNodes) {
        if (skip[i] || hasArc[i] || (int)arcs.size() >= kMaxArcs) continue;
        const float phiI = s.potential[i];
        uint32_t best = UINT32_MAX;
        float bestField = Ebd;
        float bestR = 0;
        grid.forEachNear(s.pos[i], [&](uint32_t j) {
            if (j <= i || hasArc[j]) return;
            const float rr = length(s.pos[j] - s.pos[i]);
            if (rr < contactReach || rr > range) return;
            const float field = std::fabs(phiI - s.potential[j]) / rr;
            if (field > bestField) { bestField = field; best = j; bestR = rr; }
        });
        if (best != UINT32_MAX) {
            arcs.push_back({i, best, bestR, 0.f, 2.f}); // seeded current keeps a fresh channel for one refresh
            hasArc[i] = 1;
            hasArc[best] = 1;
        }
    }
}

// ---------------------------------------------------------------------------
ElectricSolver::ElectricSolver() : impl_(std::make_unique<Impl>()) {}
ElectricSolver::~ElectricSolver() = default;

bool ElectricSolver::build(const Scene& scene, Simulation& sim, std::string& error) {
    Impl& im = *impl_;
    ParticleStore& s = sim.store();
    im = Impl{};
    im.n = s.size();
    im.h = sim.spacing();
    im.settings = scene.electric;
    im.states.assign(scene.electrics.size(), {});
    for (const ElectricComponent& def : scene.electrics) {
        Impl::Comp c;
        c.def = def;
        c.capV = def.kind == ElectricKind::CapacitorBank ? def.voltage : 0.0;
        im.comps.push_back(std::move(c));
    }
    for (size_t ci = 0; ci < im.comps.size(); ++ci) {
        Impl::Comp& c = im.comps[ci];
        if (!c.def.enabled) continue;
        c.role.assign(im.n, 0);
        for (size_t i = 0; i < im.n; ++i) {
            if (s.flags[i] & PF_DEAD) continue;
            const bool inA = insideBox(s.pos[i], c.def.posA, c.def.sizeA);
            const bool inB = insideBox(s.pos[i], c.def.posB, c.def.sizeB);
            if (inA && inB) {
                error = "Terminals of '" + c.def.name + "' overlap: a particle lies in both terminal boxes.";
                return false;
            }
            if (inA) { c.A.push_back(uint32_t(i)); c.role[i] = 1; s.flags[i] |= PF_TERMINAL; }
            if (inB) { c.B.push_back(uint32_t(i)); c.role[i] = 2; s.flags[i] |= PF_TERMINAL; }
        }
        if (c.A.empty() || c.B.empty()) {
            error = "Terminal " + std::string(c.A.empty() ? "A (+)" : "B (-)") + " of '" + c.def.name +
                    "' contains no particles. Move/enlarge the terminal box so it overlaps a part (spacing " +
                    formatLength(im.h) + ").";
            return false;
        }
        c.bound = true;
        c.phi.assign(im.n, 0.f);
        // Warm start: linear ramp from A to B.
        Vec3 ca(0, 0, 0), cb(0, 0, 0);
        for (uint32_t i : c.A) ca += s.pos[i];
        for (uint32_t i : c.B) cb += s.pos[i];
        ca = ca / float(c.A.size());
        cb = cb / float(c.B.size());
        const Vec3 ab = cb - ca;
        const float L2 = std::max(1e-30f, length2(ab));
        for (size_t i = 0; i < im.n; ++i) c.phi[i] = clampf(1.f - dot(s.pos[i] - ca, ab) / L2, 0.f, 1.f);
        c.heat.assign(im.n, 0.f);
        c.j.assign(im.n, Vec3());
        c.b.assign(im.n, Vec3());
        im.anyBound = true;
        im.states[ci].terminalParticlesA = (int)c.A.size();
        im.states[ci].terminalParticlesB = (int)c.B.size();
    }
    if (im.anyBound) {
        im.buildTopology(sim);
        im.refreshConductance(sim);
        for (Impl::Comp& c : im.comps) {
            im.solve(sim, c);
            if (im.settings.magneticForces) im.computeField(sim, c);
        }
        im.solveDirty = false;
        im.fieldDirty = false;
    }
    return true;
}

bool ElectricSolver::active() const { return impl_->anyBound; }
const std::vector<ElectricComponentState>& ElectricSolver::components() const { return impl_->states; }
const std::vector<ArcSegment>& ElectricSolver::arcs() const { return impl_->arcSegs; }
double ElectricSolver::totalJouleEnergy() const { return impl_->joule; }

void ElectricSolver::step(Simulation& sim, float dt) {
    Impl& im = *impl_;
    if (!im.anyBound) return;
    const double tEntry = nowSec();
    ParticleStore& s = sim.store();
    if (s.size() != im.n) { // particle set changed underneath us: rebind sizes
        im.n = s.size();
        for (Impl::Comp& c : im.comps) {
            if (!c.bound) continue;
            c.role.resize(im.n, 0); c.phi.resize(im.n, 0.f); c.heat.resize(im.n, 0.f);
            c.j.resize(im.n); c.b.resize(im.n);
        }
        im.topoDirty = true;
    }
    const double t = sim.time();
    ++im.sinceTopo;
    ++im.sinceSolve;
    ++im.sinceField;
    ++im.nSteps;

    // ---- refresh decisions ----
    double tc0 = nowSec();
    double drift = 0;
    const uint64_t cs = im.topologyChecksum(sim, drift);
    const bool topoChanged = cs != im.checksum;
    im.tCheck += nowSec() - tc0;
    bool rebuilt = false;
    const bool moved = im.maxMove2 > (kTopoMove * im.h) * (kTopoMove * im.h);
    if (im.topoDirty || im.sinceTopo >= kTopoInterval || ((topoChanged || moved) && im.sinceTopo >= kMinTopoGap)) {
        rebuilt = true;
        tc0 = nowSec();
        im.detectArcs(sim);
        im.buildTopology(sim);
        if (im.sinceField >= 4) im.fieldDirty = true;
        ++im.nTopo;
        im.tTopo += nowSec() - tc0;
    }
    if (im.solveDirty || im.sinceSolve >= im.solveInterval || drift > 0.9) {
        tc0 = nowSec();
        im.refreshConductance(sim);
        double maxRel = 0, maxErr = 0;
        for (Impl::Comp& c : im.comps) {
            if (!c.bound) continue;
            const double predicted = c.Gest;
            im.solve(sim, c);
            ++im.nSolve;
            if (c.prevG > 0) maxRel = std::max(maxRel, std::fabs(c.G - c.prevG) / c.prevG);
            else if (c.G > 0) maxRel = 1.0;
            if (predicted > 0 && c.G > 0) maxErr = std::max(maxErr, std::fabs(c.G - predicted) / c.G);
            else if ((predicted > 0) != (c.G > 0)) maxErr = 1.0;
            c.prevG = c.G;
            c.Gest = c.G;
        }
        // Interval grows while the variational estimate keeps predicting the full solve.
        if (!rebuilt) {
            if (maxErr > 0.05) im.solveInterval = std::max(1, im.solveInterval / 2);
            else if (maxErr < 0.02) im.solveInterval = std::min(kMaxSolveInterval, im.solveInterval * 2);
        }
        im.solveDirty = false;
        im.sinceSolve = 0;
        im.tSolve += nowSec() - tc0;
        // The self-field per volt depends on the shape of the current distribution, not its
        // magnitude, so it is refreshed less often than the potentials.
        if (im.settings.magneticForces && (im.fieldDirty || im.sinceField >= kFieldInterval || maxRel > 0.5)) {
            tc0 = nowSec();
            for (Impl::Comp& c : im.comps)
                if (c.bound) im.computeField(sim, c);
            im.fieldDirty = false;
            im.sinceField = 0;
            ++im.nField;
            im.tField += nowSec() - tc0;
        }
    }
    const double tApply0 = nowSec();

    // ---- variational conductance update between solves ----
    // G is stationary with respect to the potential field, so with the last unit
    // solution held fixed, G(T) ~ sum_i heat_i * sigma_i(T)/sigma_i(solved) is accurate to
    // second order in the conductivity change (Gest, computed in the state check). The
    // same weights scale the heating, so source energy and Joule heat stay identical.
    const int nt = maxThreads() + 1;
    if (im.sinceSolve == 0)
        for (Impl::Comp& c : im.comps)
            if (c.bound) for (uint32_t i : c.reach) im.ratio[i] = 1.f;

    // ---- circuits ----
    int activeCount = 0;
    Impl::Comp* single = nullptr;
    for (size_t ci = 0; ci < im.comps.size(); ++ci) {
        Impl::Comp& c = im.comps[ci];
        ElectricComponentState& st = im.states[ci];
        c.U = 0; c.I = 0;
        c.on = c.bound && c.def.enabled && t >= c.def.switchOnTime && t < c.def.switchOffTime;
        st.on = c.on;
        st.resistance = c.Gest > kGOpen ? float(1.0 / c.Gest) : 1e30f;
        double power = 0;
        if (c.on && c.Gest > kGOpen) {
            const double Rnet = 1.0 / c.Gest;
            const double Rint = std::max(0.0, (double)c.def.internalResistance);
            // Series R-L loop (R = Rint + Rnet) integrated exactly over the step, so it is
            // stable for L = 0 (stiff limit) and for large L (ringing). eNet is the energy
            // dissipated in the particle network this step; the network sees the rms
            // voltage U with U^2 G dt = eNet, which keeps source energy == Joule heat.
            const double Rt = Rint + Rnet;
            const double L = std::max(0.0, (double)c.def.inductance);
            const double h = dt;
            const double I0 = c.Istate;
            double eNet = 0, Iend = 0;
            switch (c.def.kind) {
            case ElectricKind::VoltageSource: {
                const double V = c.def.voltage, Iinf = V / Rt;
                if (L <= 0) {
                    Iend = Iinf;
                    eNet = Iinf * Iinf * Rnet * h;
                } else {
                    const double tau = L / Rt, e = std::exp(-h / tau);
                    Iend = Iinf + (I0 - Iinf) * e;
                    const double Q = Iinf * h + (I0 - Iinf) * tau * (1.0 - e); // charge delivered
                    const double eR = V * Q - 0.5 * L * (Iend * Iend - I0 * I0);
                    eNet = std::max(0.0, eR) * Rnet / Rt;
                }
                break;
            }
            case ElectricKind::CurrentSource:
                // An ideal current source forces the loop current; L only adds L dI/dt to
                // the source's own voltage, which does not reach the network.
                Iend = c.def.current;
                eNet = Iend * Iend * Rnet * h;
                break;
            case ElectricKind::CapacitorBank: {
                const double C = c.def.capacitance;
                if (C <= 0) break;
                const double V0 = c.capV;
                double V1;
                if (L <= 0) {
                    V1 = V0 * std::exp(-h / (Rt * C));
                    Iend = V1 / Rt;
                    eNet = 0.5 * C * (V0 * V0 - V1 * V1) * Rnet / Rt;
                } else {
                    // x' = A x, x = (Vc, I), A = [[0, -1/C], [1/L, -R/L]].
                    // exp(A h) = f1 I + f2 (A + alpha I), alpha = R / 2L.
                    const double alpha = Rt / (2.0 * L), w02 = 1.0 / (L * C);
                    const double b2 = alpha * alpha - w02;
                    double f1, f2;
                    if (b2 > 1e-12 * alpha * alpha) { // overdamped: only decaying exponentials
                        const double beta = std::sqrt(b2);
                        const double slow = std::exp(-w02 / (alpha + beta) * h); // e^{(beta - alpha) h}
                        const double fast = std::exp(-(alpha + beta) * h);
                        f1 = 0.5 * (slow + fast);
                        f2 = (slow - fast) / (2.0 * beta);
                    } else if (b2 < -1e-12 * alpha * alpha) { // underdamped: ringing
                        const double w = std::sqrt(-b2), ea = std::exp(-alpha * h);
                        f1 = ea * std::cos(w * h);
                        f2 = ea * std::sin(w * h) / w;
                    } else { // critically damped
                        const double ea = std::exp(-alpha * h);
                        f1 = ea;
                        f2 = h * ea;
                    }
                    V1 = f1 * V0 + f2 * (alpha * V0 - I0 / C);
                    Iend = f1 * I0 + f2 * (V0 / L - alpha * I0);
                    const double eR = 0.5 * C * (V0 * V0 - V1 * V1) - 0.5 * L * (Iend * Iend - I0 * I0);
                    eNet = std::max(0.0, eR) * Rnet / Rt;
                }
                c.capV = V1;
                break;
            }
            default: break;
            }
            const double dir = (I0 + Iend) >= 0 ? 1.0 : -1.0;
            c.U = std::sqrt(std::max(0.0, eNet / (c.Gest * h))) * dir;
            c.I = c.U * c.Gest;
            c.Istate = Iend;
            power = eNet / h;
            ++activeCount;
            single = &c;
        } else {
            c.Istate = 0; // open circuit or switched off: the loop current is interrupted
        }
        st.voltage = float(c.def.kind == ElectricKind::CapacitorBank ? c.capV : (c.on ? c.U : 0.0));
        st.current = float(c.I);
        st.power = float(power);
        st.energy += float(power * dt);
    }

    // ---- apply to particles ----
    const bool magnetic = im.settings.magneticForces;
    const Vec3 Bext = im.settings.externalField;
    std::vector<double> heatSum(nt, 0.0);
    if (activeCount == 0) {
        const int nn = (int)im.netNodes.size();
        parallelChunks(nn, 4096, [&](int b, int e, int) {
            for (int k = b; k < e; ++k) { const uint32_t i = im.netNodes[k]; s.potential[i] = 0.f; s.currentDensity[i] = 0.f; }
        });
    } else if (activeCount == 1) {
        Impl::Comp& c = *single;
        const float U = (float)c.U;
        const double U2dt = c.U * c.U * dt;
        const int nr = (int)c.reach.size();
        parallelChunks(nr, 2048, [&](int b, int e, int t) {
            double lh = 0;
            for (int k = b; k < e; ++k) {
                const uint32_t i = c.reach[k];
                if (s.flags[i] & PF_DEAD) continue;
                const float w = im.ratio[i];
                const double q = U2dt * c.heat[i] * w;
                s.heat[i] += (float)q;
                lh += q;
                const Vec3 J = c.j[i] * (U * w);
                if (magnetic) {
                    const Vec3 B = Bext + c.b[i] * U;
                    s.force[i] += cross(J, B) * s.vol[i];
                }
                s.potential[i] = c.phi[i] * U;
                s.currentDensity[i] = length(J);
            }
            heatSum[t] += lh;
        });
    } else {
        // Superposition of several sources: potentials and currents add; heat from total edge drops.
        const int nn = (int)im.netNodes.size();
        parallelChunks(nn, 2048, [&](int b, int e, int) {
            for (int k = b; k < e; ++k) {
                const uint32_t i = im.netNodes[k];
                float phi = 0;
                for (const Impl::Comp& c : im.comps)
                    if (c.on && c.Gest > kGOpen) phi += c.phi[i] * (float)c.U;
                s.potential[i] = phi;
            }
        });
        parallelChunks(nn, 1024, [&](int b, int e, int t) {
            double lh = 0;
            for (int k = b; k < e; ++k) {
                const uint32_t i = im.netNodes[k];
                if (s.flags[i] & PF_DEAD) continue;
                double hsum = 0;
                for (uint32_t m = im.rowStart[i]; m < im.rowStart[i + 1]; ++m) {
                    const double d = double(s.potential[i]) - s.potential[im.col[m]];
                    hsum += im.g[m] * d * d;
                }
                const double q = 0.5 * hsum * dt;
                s.heat[i] += (float)q;
                lh += q;
                Vec3 J(0, 0, 0), B = Bext;
                for (const Impl::Comp& c : im.comps)
                    if (c.on && c.Gest > kGOpen) { J += c.j[i] * (float)c.U; B += c.b[i] * (float)c.U; }
                if (magnetic) s.force[i] += cross(J, B) * s.vol[i];
                s.currentDensity[i] = length(J);
            }
            heatSum[t] += lh;
        });
    }
    for (double v : heatSum) im.joule += v;

    // ---- arcs for display / bookkeeping ----
    im.arcSegs.clear();
    for (Impl::Arc& a : im.arcs) {
        a.current = a.g * (s.potential[a.a] - s.potential[a.b]);
        im.arcSegs.push_back({s.pos[a.a], s.pos[a.b], a.current});
    }
    im.tApply += nowSec() - tApply0;
    im.tTotal += nowSec() - tEntry;
}

} // namespace ap
