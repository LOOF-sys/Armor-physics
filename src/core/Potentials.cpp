// Many-body interatomic potentials for the atomic level (precision level 0).
//
//  * Metals: generalised EAM of Zhou, Johnson & Wadley, PRB 69, 144113 (2004)
//    with its alloy rule for unlike metal pairs.
//  * Covalent crystals: Tersoff bond-order potential, C (PRB 37, 6991, 1988 /
//    PRB 39, 5566, 1989), Si and Si-C (PRB 39, 5566, 1989).
//  * Everything else, and every pair between a many-body material and a
//    material of another family, keeps the fitted Morse pair potential.
//
// The engine works in eV and Angstrom with double-precision positions; forces are
// exact derivatives of the evaluated energy (tabulated functions are cubic
// Hermite interpolants whose derivative is used for the force). EAM functions
// are smoothly tapered to zero where they are below 3e-6 of their scale, so the
// energy is C1 at every cutoff.
#include "Potentials.h"
#include "Parallel.h"
#include "PotentialsEngine.h"
#include "Simulation.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <mutex>

namespace ap {
namespace pot {

namespace {

constexpr double kEVJ = 1.602176634e-19;     // J per eV
constexpr double kEVperAtoN = 1.602176634e-9; // N per eV/A
constexpr double kPiD = 3.14159265358979323846;

// Zhou, Johnson & Wadley (2004). Generated from LAMMPS tools/eam_database/EAM_code and
// cross-checked against tools/eam_database/eamDatabase.py (identical).
// Columns: symbol, Z, mass, re, fe, rhoe, rhos, alpha, beta, A, B, kappa, lambda,
//          {Fn0..Fn3}, {F0..F3}, F3(rho >= rhoe), eta, Fe, beta1, lambda1, rhol, rhoh.
const ZhouElement kZhou[] = {
    {"Cu", 29, 63.546, 2.556162, 1.554485, 21.175871, 21.175395, 8.127620, 4.334731, 0.396620, 0.548085, 0.308782, 0.756515, {-2.170269, -0.263788, 1.088878, -0.817603}, {-2.19, 0.00, 0.561830, -2.100595}, -2.100595, 0.310490, -2.186568, 4.334731, 0.756515, 0.85, 1.15},
    {"Ag", 47, 107.8682, 2.891814, 1.106232, 14.604100, 14.604144, 9.132010, 4.870405, 0.277758, 0.419611, 0.339710, 0.750758, {-1.729364, -0.255882, 0.912050, -0.561432}, {-1.75, 0.00, 0.744561, -1.150650}, -1.150650, 0.783924, -1.748423, 4.870405, 0.750758, 0.85, 1.15},
    {"Au", 79, 196.96654, 2.885034, 1.529021, 19.991632, 19.991509, 9.516052, 5.075228, 0.229762, 0.356666, 0.356570, 0.748798, {-2.937772, -0.500288, 1.601954, -0.835530}, {-2.98, 0.00, 1.706587, -1.134778}, -1.134778, 1.021095, -2.978815, 5.075228, 0.748798, 0.85, 1.15},
    {"Ni", 28, 58.6934, 2.488746, 2.007018, 27.562015, 27.562031, 8.383453, 4.471175, 0.429046, 0.633531, 0.443599, 0.820658, {-2.693513, -0.076445, 0.241442, -2.375626}, {-2.70, 0.00, 0.265390, -0.152856}, -0.152856, 0.445470, -2.7, 4.471175, 0.820658, 0.85, 1.15},
    {"Pd", 46, 106.42, 2.750897, 1.595417, 21.335246, 21.940073, 8.697397, 4.638612, 0.406763, 0.598880, 0.397263, 0.754799, {-2.321006, -0.473983, 1.615343, -0.231681}, {-2.36, 0.00, 1.481742, -1.675615}, -1.675615, 1.130000, -2.352753, 4.638612, 0.754799, 0.85, 1.15},
    {"Pt", 78, 195.08, 2.771916, 2.336509, 33.367564, 35.205357, 7.105782, 3.789750, 0.556398, 0.696037, 0.385255, 0.770510, {-1.455568, -2.149952, 0.528491, 1.222875}, {-4.17, 0.00, 3.010561, -2.420128}, -2.420128, 1.450000, -4.145597, 3.789750, 0.770510, 0.25, 1.15},
    {"Al", 13, 26.981539, 2.863924, 1.403115, 20.418205, 23.195740, 6.613165, 3.527021, 0.314873, 0.365551, 0.379846, 0.759692, {-2.807602, -0.301435, 1.258562, -1.247604}, {-2.83, 0.00, 0.622245, -2.488244}, -2.488244, 0.785902, -2.824528, 3.527021, 0.759692, 0.85, 1.15},
    {"Pb", 82, 207.2, 3.499723, 0.647872, 8.450154, 8.450063, 9.121799, 5.212457, 0.161219, 0.236884, 0.250805, 0.764955, {-1.422370, -0.210107, 0.682886, -0.529378}, {-1.44, 0.00, 0.702726, -0.538766}, -0.538766, 0.935380, -1.439436, 5.212457, 0.764955, 0.85, 1.15},
    {"Fe", 26, 55.847, 2.481987, 1.885957, 20.041463, 20.041463, 9.818270, 5.236411, 0.392811, 0.646243, 0.170306, 0.340613, {-2.534992, -0.059605, 0.193065, -2.282322}, {-2.54, 0.00, 0.200269, -0.148770}, -0.148770, 0.391750, -2.539945, 5.236411, 0.340613, 0.85, 1.15},
    {"Mo", 42, 95.94, 2.728100, 2.723710, 29.354065, 29.354065, 8.393531, 4.476550, 0.708787, 1.120373, 0.137640, 0.275280, {-3.692913, -0.178812, 0.380450, -3.133650}, {-3.71, 0.00, 0.875874, 0.776222}, 0.776222, 0.790879, -3.712093, 4.476550, 0.275280, 0.85, 1.15},
    {"Ta", 73, 180.9479, 2.860082, 3.086341, 33.787168, 33.787168, 8.489528, 4.527748, 0.611679, 1.032101, 0.176977, 0.353954, {-5.103845, -0.405524, 1.112997, -3.585325}, {-5.14, 0.00, 1.640098, 0.221375}, 0.221375, 0.848843, -5.141526, 4.527748, 0.353954, 0.85, 1.15},
    {"W", 74, 183.84, 2.740840, 3.487340, 37.234847, 37.234847, 8.900114, 4.746728, 0.882435, 1.394592, 0.139209, 0.278417, {-4.946281, -0.148818, 0.365057, -4.432406}, {-4.96, 0.00, 0.661935, 0.348147}, 0.348147, 0.582714, -4.961306, 4.746728, 0.278417, 0.85, 1.15},
    {"Mg", 12, 24.305, 3.196291, 0.544323, 7.132600, 7.132600, 10.228708, 5.455311, 0.137518, 0.225930, 0.5, 1.0, {-0.896473, -0.044291, 0.162232, -0.689950}, {-0.90, 0.00, 0.122838, -0.226010}, -0.226010, 0.431425, -0.899702, 5.455311, 1.0, 0.85, 1.15},
    {"Co", 27, 58.9332, 2.505979, 1.975299, 27.206789, 27.206789, 8.679625, 4.629134, 0.421378, 0.640107, 0.5, 1.0, {-2.541799, -0.219415, 0.733381, -1.589003}, {-2.56, 0.00, 0.705845, -0.687140}, -0.687140, 0.694608, -2.559307, 4.629134, 1.0, 0.85, 1.15},
    {"Ti", 22, 47.88, 2.933872, 1.863200, 25.565138, 25.565138, 8.775431, 4.680230, 0.373601, 0.570968, 0.5, 1.0, {-3.203773, -0.198262, 0.683779, -2.321732}, {-3.22, 0.00, 0.608587, -0.750710}, -0.750710, 0.558572, -3.219176, 4.680230, 1.0, 0.85, 1.15},
    {"Zr", 40, 91.224, 3.199978, 2.230909, 30.879991, 30.879991, 8.559190, 4.564902, 0.424667, 0.640054, 0.5, 1.0, {-4.485793, -0.293129, 0.990148, -3.202516}, {-4.51, 0.00, 0.928602, -0.981870}, -0.981870, 0.597133, -4.509025, 4.564902, 1.0, 0.85, 1.15},
};
constexpr int kZhouCount = int(sizeof(kZhou) / sizeof(kZhou[0]));

// Tersoff, PRB 39, 5566 (1989), Table I (C identical to PRB 37, 6991, 1988).
// symbol, Z, A, B, lambda, mu, beta, n, c, d, h, R, S
const TersoffElement kTersoff[2] = {
    {"C", 6, 1393.6, 346.74, 3.4879, 2.2119, 1.5724e-7, 0.72751, 38049.0, 4.3484, -0.57058, 1.8, 2.1},
    {"Si", 14, 1830.8, 471.18, 2.4799, 1.7322, 1.1e-6, 0.78734, 100390.0, 16.217, -0.59825, 2.7, 3.0},
};

// ---------------------------------------------------------------------------
// Zhou functions
// ---------------------------------------------------------------------------
// A exp(-alpha (x - 1)) / (1 + (x - kappa)^20), x = r / re, and its r-derivative.
inline double zhouTerm(double A, double alpha, double kappa, double re, double r, double& d) {
    const double x = r / re, y = x - kappa;
    const double y2 = y * y, y4 = y2 * y2, y8 = y4 * y4, y16 = y8 * y8, y19 = y16 * y2 * y, y20 = y19 * y;
    const double den = 1.0 + y20;
    const double v = A * std::exp(-alpha * (x - 1.0)) / den;
    d = v * (-alpha - 20.0 * y19 / den) / re;
    return v;
}
inline double rawDensity(const ZhouElement& e, double r, double& d) {
    return zhouTerm(e.fe, e.beta1, e.lambda1, e.re, r, d);
}
inline double rawPair(const ZhouElement& e, double r, double& d) {
    double d1, d2;
    const double v = zhouTerm(e.A, e.alpha, e.kappa, e.re, r, d1) - zhouTerm(e.B, e.beta, e.lambda, e.re, r, d2);
    d = d1 - d2;
    return v;
}
double rawPairAB(const ZhouElement& a, const ZhouElement& b, double r, double& d) {
    if (&a == &b) return rawPair(a, r, d);
    double dfa, dfb, dpa, dpb;
    const double fa = rawDensity(a, r, dfa), fb = rawDensity(b, r, dfb);
    const double pa = rawPair(a, r, dpa), pb = rawPair(b, r, dpb);
    const double qa = fb / fa, qb = fa / fb;
    const double dqa = (dfb * fa - fb * dfa) / (fa * fa), dqb = (dfa * fb - fa * dfb) / (fb * fb);
    d = 0.5 * (dqa * pa + qa * dpa + dqb * pb + qb * dpb);
    return 0.5 * (qa * pa + qb * pb);
}
double embedding(const ZhouElement& e, double rho, double& dF) {
    const double rhon = e.rhol * e.rhoe, rho0 = e.rhoh * e.rhoe;
    if (rho < rhon) {
        const double y = rho / rhon - 1.0;
        dF = (e.Fn[1] + y * (2.0 * e.Fn[2] + 3.0 * y * e.Fn[3])) / rhon;
        return e.Fn[0] + y * (e.Fn[1] + y * (e.Fn[2] + y * e.Fn[3]));
    }
    if (rho < rho0) {
        const double y = rho / e.rhoe - 1.0;
        const double c3 = rho < e.rhoe ? e.Fm[3] : e.Fm4;
        dF = (e.Fm[1] + y * (2.0 * e.Fm[2] + 3.0 * y * c3)) / e.rhoe;
        return e.Fm[0] + y * (e.Fm[1] + y * (e.Fm[2] + y * c3));
    }
    const double u = rho / e.rhos, lu = std::log(u), ue = std::pow(u, e.eta);
    dF = -e.Fe * e.eta * e.eta * ue * lu / rho;
    return e.Fe * (1.0 - e.eta * lu) * ue;
}

// Quintic smoothstep taper: 1 below rin, 0 above rout, C2 in between.
inline double taper(double r, double rin, double rout, double& dS) {
    if (r <= rin) { dS = 0; return 1.0; }
    if (r >= rout) { dS = 0; return 0.0; }
    const double w = rout - rin, x = (r - rin) / w;
    dS = -30.0 * x * x * (1.0 - x) * (1.0 - x) / w;
    return 1.0 - x * x * x * (10.0 - 15.0 * x + 6.0 * x * x);
}

// Taper window of an element: starts where |f|/fe and |phi| (eV) have fallen below 3e-6 for good.
void zhouWindow(const ZhouElement& e, double& rin, double& rout) {
    const double tol = 3e-6;
    double x = 4.0;
    for (; x > 1.2; x -= 0.0025) {
        double d;
        const double r = x * e.re;
        if (std::fabs(rawDensity(e, r, d)) > tol * e.fe || std::fabs(rawPair(e, r, d)) > tol) break;
    }
    rin = (x + 0.0025) * e.re;
    rout = rin + 0.4;
}

// Cubic Hermite table on a uniform grid from r = 0. Values and exact derivatives at the
// nodes; eval returns the interpolant and its derivative (so the force is conservative).
struct Table {
    double h = 0, invh = 0;
    int n = 0;
    std::vector<double> c; // 4 per interval
    template <class G>
    void build(G&& g, double rc, double step) {
        h = step;
        invh = 1.0 / step;
        n = (int)std::ceil(rc / step);
        std::vector<double> y(size_t(n) + 1), m(size_t(n) + 1);
        for (int k = 0; k <= n; ++k) {
            const double r = k * step;
            double d = 0;
            y[k] = r < rc ? g(r, d) : 0.0;
            m[k] = r < rc ? d : 0.0;
        }
        c.resize(size_t(4) * n);
        for (int k = 0; k < n; ++k) {
            const double y0 = y[k], y1 = y[k + 1], m0 = m[k] * h, m1 = m[k + 1] * h;
            c[4 * k + 0] = y0;
            c[4 * k + 1] = m0;
            c[4 * k + 2] = 3.0 * (y1 - y0) - 2.0 * m0 - m1;
            c[4 * k + 3] = 2.0 * (y0 - y1) + m0 + m1;
        }
    }
    inline double eval(double r, double& d) const {
        const double s = r * invh;
        const int k = (int)s;
        if (k >= n) { d = 0; return 0; }
        const double t = s - k;
        const double* q = &c[size_t(4) * k];
        d = (q[1] + t * (2.0 * q[2] + 3.0 * t * q[3])) * invh;
        return q[0] + t * (q[1] + t * (q[2] + t * q[3]));
    }
};

constexpr double kTableStep = 0.002; // A

struct alignas(64) PaddedD { double v = 0, w = 0, w2 = 0; };

} // namespace

const ZhouElement* zhouElements(int& count) { count = kZhouCount; return kZhou; }
int zhouIndexForZ(int Z) {
    for (int i = 0; i < kZhouCount; ++i)
        if (kZhou[i].Z == Z) return i;
    return -1;
}
const TersoffElement& tersoffElement(int i) { return kTersoff[i == 1 ? 1 : 0]; }

double zhouDensity(int el, double r, double& d) {
    const ZhouElement& e = kZhou[el];
    double rin, rout, dS;
    zhouWindow(e, rin, rout);
    double df;
    const double f = rawDensity(e, r, df), S = taper(r, rin, rout, dS);
    d = df * S + f * dS;
    return f * S;
}
double zhouPair(int a, int b, double r, double& d) {
    const ZhouElement &A = kZhou[a], &B = kZhou[b];
    double ia, oa, ib, ob, dS, dp;
    zhouWindow(A, ia, oa);
    zhouWindow(B, ib, ob);
    const double p = rawPairAB(A, B, r, dp), S = taper(r, std::max(ia, ib), std::max(oa, ob), dS);
    d = dp * S + p * dS;
    return p * S;
}
double zhouEmbed(int el, double rho, double& dF) { return embedding(kZhou[el], rho, dF); }

// ---------------------------------------------------------------------------
// Engine
// ---------------------------------------------------------------------------
struct Engine::Impl {
    struct PairInfo {
        Model model = Model::Morse;
        bool active = false;   // this pair interacts at all
        double cut2 = 0;       // A^2
        double list2 = 0;      // (cut + skin)^2
        int eamTab = -1;       // pair table index
        int tab2 = -1;         // combined (phi, f_j, f_i) table index for this ordered pair
        int morse = -1;        // index into morse
    };
    struct MorsePair { double D, a, r0, rc, phic, dphic; };
    struct TPair { double A, B, lam, mu, R, S; };

    std::vector<SpeciesDef> sp;
    int ns = 0;
    std::vector<PairInfo> pairs;           // ns * ns
    std::vector<double> list2m;            // ns * ns: (cutoff + skin)^2, 0 = no interaction
    std::vector<MorsePair> morse;          // ns * ns
    // EAM
    std::vector<int> slotElem;             // slot -> Zhou element
    std::vector<int> spSlot;               // species -> slot (-1 = not EAM)
    std::vector<double> slotRin, slotRout;
    std::vector<Table> dens;               // per slot (tapered f)
    std::vector<Table> pairTab;            // per unordered slot pair
    std::vector<int> pairTabIdx;           // nslot * nslot -> pairTab index
    std::vector<std::array<double, 2>> pairWin; // per pairTab: rin, rout
    std::vector<std::array<int, 2>> pairSlots;  // per pairTab: slot a, slot b
    // Force-pass table per ordered slot pair (i of slot a, j of slot b), interleaved per
    // interval: phi_ab, f_b (density j puts at i) and, when a != b, f_a (density i puts at j).
    struct Tab2 { double invh = 0; int n = 0; int stride = 8; std::vector<double> c; };
    std::vector<Tab2> tab2;
    std::vector<int> tab2Idx;              // nslot * nslot
    // Tersoff
    std::vector<int> spTers;               // species -> 0 (C) / 1 (Si) / -1
    TPair tp[2][2];
    bool anyEam = false, anyTers = false;
    double rcMax = 0, skin = 0.5;
    bool useTables = true;

    // neighbour list (full, CSR over real atoms; entries index real atoms and images)
    std::vector<uint32_t> nStart, nList;
    std::vector<double> xList;
    int listReal = -1, listTotal = -1;
    bool dirty = true;
    int rebuilds = 0;
    double avgNeigh = 0;
    struct ListBuf {
        std::vector<uint32_t> data, cand;
        std::vector<int> csp;
        std::vector<double> cx;
        std::vector<std::pair<uint32_t, uint32_t>> owner; // (atom, offset into data)
    };
    std::vector<ListBuf> lbuf;                 // per thread
    std::vector<std::pair<uint64_t, uint32_t>> keys;
    std::vector<uint64_t> cellKey;
    std::vector<uint32_t> cellStart, order, count;
    std::vector<int> cellHash;

    // per step
    std::vector<uint8_t> act;
    std::vector<double> rho, Fp, Femb;
    std::vector<int> tIdx;                 // atom (real or image) -> compact Tersoff index of its owner
    std::vector<int> tAtoms;               // real active Tersoff atoms
    std::vector<std::vector<double>> tbuf; // per-thread Tersoff force buffers (3 per Tersoff atom)
    struct TNb { uint32_t j; int t; double ux, uy, uz, r, fc, dfc; };
    std::vector<std::vector<TNb>> tscratch; // per-thread Tersoff neighbour scratch
    std::vector<PaddedD> thr;

    // ---- function evaluation (tables or analytic) ----
    double densityAt(int slot, double r, double& d) const {
        if (useTables) return dens[slot].eval(r, d);
        const ZhouElement& e = kZhou[slotElem[slot]];
        double df, dS;
        const double f = rawDensity(e, r, df), S = taper(r, slotRin[slot], slotRout[slot], dS);
        d = df * S + f * dS;
        return f * S;
    }
    double pairAt(int tab, double r, double& d) const {
        if (useTables) return pairTab[tab].eval(r, d);
        const ZhouElement& a = kZhou[slotElem[pairSlots[tab][0]]];
        const ZhouElement& b = kZhou[slotElem[pairSlots[tab][1]]];
        double dp, dS;
        const double p = rawPairAB(a, b, r, dp), S = taper(r, pairWin[tab][0], pairWin[tab][1], dS);
        d = dp * S + p * dS;
        return p * S;
    }

    void buildTables() {
        const int nsl = (int)slotElem.size();
        dens.assign(nsl, Table{});
        for (int s = 0; s < nsl; ++s) {
            const ZhouElement& e = kZhou[slotElem[s]];
            const double rin = slotRin[s], rout = slotRout[s];
            dens[s].build([&](double r, double& d) {
                double df, dS;
                const double f = rawDensity(e, r, df), S = taper(r, rin, rout, dS);
                d = df * S + f * dS;
                return f * S;
            }, rout, kTableStep);
        }
        pairTab.clear(); pairWin.clear(); pairSlots.clear();
        pairTabIdx.assign(size_t(nsl) * nsl, -1);
        for (int a = 0; a < nsl; ++a)
            for (int b = a; b < nsl; ++b) {
                const ZhouElement& A = kZhou[slotElem[a]];
                const ZhouElement& B = kZhou[slotElem[b]];
                const double rin = std::max(slotRin[a], slotRin[b]), rout = std::max(slotRout[a], slotRout[b]);
                Table t;
                t.build([&](double r, double& d) {
                    double dp, dS;
                    const double p = rawPairAB(A, B, r, dp), S = taper(r, rin, rout, dS);
                    d = dp * S + p * dS;
                    return p * S;
                }, rout, kTableStep);
                pairTabIdx[size_t(a) * nsl + b] = pairTabIdx[size_t(b) * nsl + a] = (int)pairTab.size();
                pairTab.push_back(std::move(t));
                pairWin.push_back({rin, rout});
                pairSlots.push_back({a, b});
            }
        tab2.clear();
        tab2Idx.assign(size_t(nsl) * nsl, -1);
        for (int a = 0; a < nsl; ++a)
            for (int b = 0; b < nsl; ++b) {
                const ZhouElement& A = kZhou[slotElem[a]];
                const ZhouElement& B = kZhou[slotElem[b]];
                const double rin = std::max(slotRin[a], slotRin[b]), rout = std::max(slotRout[a], slotRout[b]);
                auto densFn = [](const ZhouElement& e, double ri, double ro) {
                    return [&e, ri, ro](double r, double& d) {
                        double df, dS;
                        const double f = rawDensity(e, r, df), S = taper(r, ri, ro, dS);
                        d = df * S + f * dS;
                        return f * S;
                    };
                };
                Table tp, tb, ta;
                tp.build([&](double r, double& d) {
                    double dp, dS;
                    const double p = rawPairAB(A, B, r, dp), S = taper(r, rin, rout, dS);
                    d = dp * S + p * dS;
                    return p * S;
                }, rout, kTableStep);
                tb.build(densFn(B, slotRin[b], slotRout[b]), rout, kTableStep);
                if (a != b) ta.build(densFn(A, slotRin[a], slotRout[a]), rout, kTableStep);
                Tab2 t;
                t.invh = tp.invh;
                t.n = tp.n;
                t.stride = a == b ? 8 : 12;
                t.c.resize(size_t(t.stride) * t.n);
                for (int k = 0; k < t.n; ++k)
                    for (int q = 0; q < 4; ++q) {
                        t.c[size_t(k) * t.stride + q] = tp.c[4 * k + q];
                        t.c[size_t(k) * t.stride + 4 + q] = tb.c[4 * k + q];
                        if (a != b) t.c[size_t(k) * t.stride + 8 + q] = ta.c[4 * k + q];
                    }
                tab2Idx[size_t(a) * nsl + b] = (int)tab2.size();
                tab2.push_back(std::move(t));
            }
    }

    // Neighbour list build: atoms are binned into cells of half the list radius and sorted by
    // cell; each occupied cell gathers the candidates of its 5x5x5 stencil once and tests its
    // own atoms against them, writing into per-thread buffers (single pass).
    void buildList(int nReal, int nTotal, const double* x, const int* spec) {
        const double rl = rcMax + skin;
        const double inv = 1.0 / (0.5 * rl * 1.0001);
        constexpr int64_t kBias = int64_t(1) << 20;
        auto cellOf = [&](double v) {
            const double c = std::floor(v * inv);
            return int64_t(std::min(std::max(c, double(-kBias + 3)), double(kBias - 3)));
        };
        auto pack = [&](int64_t ix, int64_t iy, int64_t iz) {
            return (uint64_t(ix + kBias) << 42) | (uint64_t(iy + kBias) << 21) | uint64_t(iz + kBias);
        };
        keys.resize(nTotal);
        parallelChunks(nTotal, 4096, [&](int b, int e, int) {
            for (int k = b; k < e; ++k)
                keys[k] = {act[k] ? pack(cellOf(x[3 * k]), cellOf(x[3 * k + 1]), cellOf(x[3 * k + 2])) : UINT64_MAX,
                           uint32_t(k)};
        });
        std::sort(keys.begin(), keys.end());
        cellKey.clear();
        cellStart.clear();
        order.resize(nTotal);
        int nAct = 0;
        for (; nAct < nTotal && keys[nAct].first != UINT64_MAX; ++nAct) {
            order[nAct] = keys[nAct].second;
            if (cellKey.empty() || cellKey.back() != keys[nAct].first) {
                cellKey.push_back(keys[nAct].first);
                cellStart.push_back(uint32_t(nAct));
            }
        }
        cellStart.push_back(uint32_t(nAct));
        const int ncell = (int)cellKey.size();
        uint32_t hsize = 64;
        while (hsize < 2u * uint32_t(ncell)) hsize <<= 1;
        const uint32_t hmask = hsize - 1;
        cellHash.assign(hsize, -1);
        auto hashOf = [](uint64_t k) { return uint32_t(((k ^ (k >> 29)) * 0x9E3779B97F4A7C15ull) >> 32); };
        for (int c = 0; c < ncell; ++c) {
            uint32_t h = hashOf(cellKey[c]) & hmask;
            while (cellHash[h] >= 0) h = (h + 1) & hmask;
            cellHash[h] = c;
        }
        auto findCell = [&](uint64_t k) {
            for (uint32_t h = hashOf(k) & hmask;; h = (h + 1) & hmask) {
                const int c = cellHash[h];
                if (c < 0) return -1;
                if (cellKey[c] == k) return c;
            }
        };
        const int nth = maxThreads() + 1;
        if ((int)lbuf.size() < nth) lbuf.resize(nth);
        for (ListBuf& L : lbuf) { L.data.clear(); L.owner.clear(); }
        count.assign(nReal, 0);
        parallelChunks(ncell, 8, [&](int cb, int ce, int t) {
            ListBuf& L = lbuf[t];
            for (int c = cb; c < ce; ++c) {
                const uint64_t k = cellKey[c];
                const int64_t ix = int64_t(k >> 42) - kBias, iy = int64_t((k >> 21) & 0x1FFFFF) - kBias,
                              iz = int64_t(k & 0x1FFFFF) - kBias;
                int stencil[125], nst = 0, nc = 0;
                for (int dz = -2; dz <= 2; ++dz)
                    for (int dy = -2; dy <= 2; ++dy)
                        for (int dx = -2; dx <= 2; ++dx) {
                            const int cc = findCell(pack(ix + dx, iy + dy, iz + dz));
                            if (cc < 0) continue;
                            stencil[nst++] = cc;
                            nc += int(cellStart[cc + 1] - cellStart[cc]);
                        }
                if ((int)L.cand.size() < nc) { L.cand.resize(nc); L.csp.resize(nc); L.cx.resize(size_t(3) * nc); }
                double* cxp = L.cx.data();
                double* cyp = cxp + nc;
                double* czp = cyp + nc;
                int a = 0;
                for (int s = 0; s < nst; ++s)
                    for (uint32_t q = cellStart[stencil[s]]; q < cellStart[stencil[s] + 1]; ++q, ++a) {
                        const uint32_t j = order[q];
                        L.cand[a] = j;
                        L.csp[a] = spec[j];
                        cxp[a] = x[3 * j]; cyp[a] = x[3 * j + 1]; czp[a] = x[3 * j + 2];
                    }
                for (uint32_t q = cellStart[c]; q < cellStart[c + 1]; ++q) {
                    const uint32_t i = order[q];
                    if (int(i) >= nReal) continue;
                    const double xi = x[3 * i], yi = x[3 * i + 1], zi = x[3 * i + 2];
                    const double* l2 = &list2m[size_t(spec[i]) * ns];
                    if (L.data.size() + size_t(nc) > L.data.capacity()) L.data.reserve(2 * (L.data.size() + size_t(nc)));
                    const uint32_t start = (uint32_t)L.data.size();
                    for (int b2 = 0; b2 < nc; ++b2) {
                        const double ddx = cxp[b2] - xi, ddy = cyp[b2] - yi, ddz = czp[b2] - zi;
                        if (ddx * ddx + ddy * ddy + ddz * ddz < l2[L.csp[b2]] && L.cand[b2] != i) L.data.push_back(L.cand[b2]);
                    }
                    count[i] = uint32_t(L.data.size()) - start;
                    L.owner.push_back({i, start});
                }
            }
        });
        nStart.resize(size_t(nReal) + 1);
        nStart[0] = 0;
        for (int i = 0; i < nReal; ++i) nStart[i + 1] = nStart[i] + count[i];
        nList.resize(nStart[nReal]);
        parallelChunks(nth, 1, [&](int b, int e, int) {
            for (int t = b; t < e; ++t) {
                const ListBuf& L = lbuf[t];
                for (const auto& o : L.owner)
                    if (count[o.first]) std::memcpy(&nList[nStart[o.first]], &L.data[o.second], sizeof(uint32_t) * count[o.first]);
            }
        });
        xList.assign(x, x + size_t(3) * nTotal);
        listReal = nReal;
        listTotal = nTotal;
        dirty = false;
        ++rebuilds;
        avgNeigh = nReal > 0 ? double(nStart[nReal]) / nReal : 0;
    }
};

Engine::Engine() : impl_(std::make_unique<Impl>()) {}
Engine::~Engine() = default;
double Engine::cutoff() const { return impl_->rcMax; }
double Engine::skin() const { return impl_->skin; }
void Engine::setSkin(double s) {
    impl_->skin = std::max(0.05, s);
    for (Impl::PairInfo& P : impl_->pairs) {
        const double c = std::sqrt(P.cut2) + impl_->skin;
        P.list2 = P.active ? c * c : 0.0;
    }
    for (size_t k = 0; k < impl_->pairs.size(); ++k) impl_->list2m[k] = impl_->pairs[k].list2;
    impl_->dirty = true;
}
void Engine::setUseTables(bool on) { impl_->useTables = on; }
void Engine::invalidate() { impl_->dirty = true; }
int Engine::listRebuilds() const { return impl_->rebuilds; }
double Engine::averageNeighbours() const { return impl_->avgNeigh; }

bool Engine::setup(const std::vector<SpeciesDef>& species, const std::vector<MorseDef>& morseIn, std::string& error) {
    Impl& m = *impl_;
    m.sp = species;
    m.ns = (int)species.size();
    const int ns = m.ns;
    if (ns == 0) { error = "no species"; return false; }
    if (!morseIn.empty() && (int)morseIn.size() != ns * ns) { error = "Morse table size mismatch"; return false; }

    // EAM slots (one per distinct element)
    m.slotElem.clear();
    m.spSlot.assign(ns, -1);
    m.spTers.assign(ns, -1);
    m.anyEam = m.anyTers = false;
    for (int s = 0; s < ns; ++s) {
        const SpeciesDef& d = species[s];
        if (d.model == Model::EAM) {
            if (d.element < 0 || d.element >= kZhouCount) { error = "bad EAM element"; return false; }
            auto it = std::find(m.slotElem.begin(), m.slotElem.end(), d.element);
            if (it == m.slotElem.end()) { m.slotElem.push_back(d.element); m.spSlot[s] = (int)m.slotElem.size() - 1; }
            else m.spSlot[s] = int(it - m.slotElem.begin());
            m.anyEam = true;
        } else if (d.model == Model::Tersoff) {
            if (d.element < 0 || d.element > 1) { error = "bad Tersoff element"; return false; }
            m.spTers[s] = d.element;
            m.anyTers = true;
        }
    }
    const int nsl = (int)m.slotElem.size();
    m.slotRin.resize(nsl);
    m.slotRout.resize(nsl);
    for (int s = 0; s < nsl; ++s) zhouWindow(kZhou[m.slotElem[s]], m.slotRin[s], m.slotRout[s]);
    m.buildTables();

    // Tersoff pair parameters (Tersoff 1989 mixing)
    for (int a = 0; a < 2; ++a)
        for (int b = 0; b < 2; ++b) {
            const TersoffElement &A = kTersoff[a], &B = kTersoff[b];
            Impl::TPair& P = m.tp[a][b];
            P.A = std::sqrt(A.A * B.A);
            P.B = (a == b ? 1.0 : kTersoffChiSiC) * std::sqrt(A.B * B.B);
            P.lam = 0.5 * (A.lambda + B.lambda);
            P.mu = 0.5 * (A.mu + B.mu);
            P.R = std::sqrt(A.R * B.R);
            P.S = std::sqrt(A.S * B.S);
        }

    // pair table
    m.pairs.assign(size_t(ns) * ns, Impl::PairInfo{});
    m.morse.assign(size_t(ns) * ns, Impl::MorsePair{});
    m.rcMax = 0;
    for (int a = 0; a < ns; ++a)
        for (int b = 0; b < ns; ++b) {
            Impl::PairInfo& P = m.pairs[size_t(a) * ns + b];
            double cut = 0;
            if (m.spSlot[a] >= 0 && m.spSlot[b] >= 0) {
                P.model = Model::EAM;
                const int sa = m.spSlot[a], sb = m.spSlot[b];
                P.eamTab = m.pairTabIdx[size_t(sa) * nsl + sb];
                P.tab2 = m.tab2Idx[size_t(sa) * nsl + sb];
                cut = std::max({m.pairWin[P.eamTab][1], m.slotRout[sa], m.slotRout[sb]});
            } else if (m.spTers[a] >= 0 && m.spTers[b] >= 0) {
                P.model = Model::Tersoff;
                cut = m.tp[m.spTers[a]][m.spTers[b]].S;
            } else {
                P.model = Model::Morse;
                if (!morseIn.empty()) {
                    const MorseDef& md = morseIn[size_t(a) * ns + b];
                    if (md.D > 0 && md.rc > 0) {
                        Impl::MorsePair& mp = m.morse[size_t(a) * ns + b];
                        mp.D = md.D; mp.a = md.a; mp.r0 = md.r0; mp.rc = md.rc;
                        const double e = std::exp(-md.a * (md.rc - md.r0));
                        mp.phic = md.D * (e * e - 2.0 * e);
                        mp.dphic = 2.0 * md.a * md.D * (e - e * e);
                        P.morse = int(size_t(a) * ns + b);
                        cut = md.rc;
                    }
                }
            }
            P.active = cut > 0;
            P.cut2 = cut * cut;
            const double c = cut + m.skin;
            P.list2 = cut > 0 ? c * c : 0;
            m.rcMax = std::max(m.rcMax, cut);
        }
    m.list2m.resize(m.pairs.size());
    for (size_t k = 0; k < m.pairs.size(); ++k) m.list2m[k] = m.pairs[k].list2;
    m.dirty = true;
    return true;
}

double Engine::compute(int nReal, int nTotal, const double* x, const int* owner, const int* spec,
                       const uint8_t* active, double* f, double* atomEnergy) {
    Impl& m = *impl_;
    const int ns = m.ns;
    if (nReal <= 0) return 0.0;
    m.act.resize(nTotal);
    for (int k = 0; k < nReal; ++k) m.act[k] = active ? (active[k] ? 1 : 0) : 1;
    for (int k = nReal; k < nTotal; ++k) m.act[k] = m.act[owner[k - nReal]];
    const uint8_t* act = m.act.data();

    const int nth = maxThreads() + 1;
    m.thr.assign(nth, PaddedD{});

    // ---- neighbour list ----
    bool rebuild = m.dirty || m.listReal != nReal || m.listTotal != nTotal;
    if (!rebuild) {
        // A pair outside the list radius can only have closed by d_i + d_j, so the list is
        // valid while the two largest displacements since the build sum to less than the skin.
        parallelChunks(nTotal, 4096, [&](int b, int e, int t) {
            double m1 = m.thr[t].w, m2 = m.thr[t].w2;
            for (int k = b; k < e; ++k) {
                if (!act[k]) continue;
                const double dx = x[3 * k] - m.xList[3 * k], dy = x[3 * k + 1] - m.xList[3 * k + 1],
                             dz = x[3 * k + 2] - m.xList[3 * k + 2];
                const double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 > m1) { m2 = m1; m1 = d2; }
                else if (d2 > m2) m2 = d2;
            }
            m.thr[t].w = m1;
            m.thr[t].w2 = m2;
        });
        double m1 = 0, m2 = 0;
        for (const PaddedD& p : m.thr)
            for (double d2 : {p.w, p.w2}) {
                if (d2 > m1) { m2 = m1; m1 = d2; }
                else if (d2 > m2) m2 = d2;
            }
        if (std::sqrt(m1) + std::sqrt(m2) >= m.skin) rebuild = true;
        for (PaddedD& p : m.thr) p.w = p.w2 = 0;
    }
    if (rebuild) m.buildList(nReal, nTotal, x, spec);
    const uint32_t* nStart = m.nStart.data();
    const uint32_t* nList = m.nList.data();
    const Impl::PairInfo* pairs = m.pairs.data();

    // ---- EAM: electron density and embedding ----
    if (m.anyEam) {
        m.rho.resize(nTotal);
        m.Fp.resize(nTotal);
        m.Femb.resize(nReal);
        const int* spSlotD = m.spSlot.data();
        const Table* dens = m.dens.data();
        const bool tablesD = m.useTables;
        double* rho = m.rho.data();
        double* Fp = m.Fp.data();
        double* Femb = m.Femb.data();
        const int* slotElem = m.slotElem.data();
        parallelChunks(nReal, 256, [&](int b, int e, int) {
            for (int i = b; i < e; ++i) {
                const int si = spSlotD[spec[i]];
                if (!act[i] || si < 0) { rho[i] = 0; Fp[i] = 0; Femb[i] = 0; continue; }
                const double xi = x[3 * i], yi = x[3 * i + 1], zi = x[3 * i + 2];
                const Impl::PairInfo* row = &pairs[size_t(spec[i]) * ns];
                double s = 0;
                for (uint32_t q = nStart[i], q1 = nStart[i + 1]; q < q1; ++q) {
                    const uint32_t j = nList[q];
                    if (!act[j]) continue;
                    const int sj = spSlotD[spec[j]];
                    if (sj < 0) continue;
                    const double dx = x[3 * j] - xi, dy = x[3 * j + 1] - yi, dz = x[3 * j + 2] - zi;
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 >= row[spec[j]].cut2) continue;
                    const double r = std::sqrt(r2);
                    if (tablesD) {
                        const Table& T = dens[sj];
                        const double u = r * T.invh;
                        const int k = (int)u;
                        if (k >= T.n) continue;
                        const double t = u - k;
                        const double* c = &T.c[size_t(4) * k];
                        s += c[0] + t * (c[1] + t * (c[2] + t * c[3]));
                    } else {
                        double d;
                        s += m.densityAt(sj, r, d);
                    }
                }
                rho[i] = s;
                double dF;
                Femb[i] = embedding(kZhou[slotElem[si]], s, dF);
                Fp[i] = dF;
            }
        });
        for (int k = nReal; k < nTotal; ++k) m.Fp[k] = m.Fp[owner[k - nReal]];
    }

    // ---- pair pass: EAM pair + embedding forces, Morse (gather, race free) ----
    const int* spSlot = m.spSlot.data();
    const double* Fp = m.anyEam ? m.Fp.data() : nullptr;
    const double* Femb = m.anyEam ? m.Femb.data() : nullptr;
    const Impl::Tab2* tab2 = m.tab2.data();
    const Impl::MorsePair* morse = m.morse.data();
    const bool tables = m.useTables;
    parallelChunks(nReal, 128, [&](int b, int e, int t) {
        double esum = 0;
        for (int i = b; i < e; ++i) {
            if (!act[i]) {
                f[3 * i] = f[3 * i + 1] = f[3 * i + 2] = 0;
                if (atomEnergy) atomEnergy[i] = 0;
                continue;
            }
            const int spi = spec[i];
            const Impl::PairInfo* row = &pairs[size_t(spi) * ns];
            const int sloti = spSlot[spi];
            const double Fpi = sloti >= 0 ? Fp[i] : 0.0;
            const double xi = x[3 * i], yi = x[3 * i + 1], zi = x[3 * i + 2];
            double fx = 0, fy = 0, fz = 0;
            double ei = sloti >= 0 ? Femb[i] : 0.0;
            for (uint32_t q = nStart[i], q1 = nStart[i + 1]; q < q1; ++q) {
                const uint32_t j = nList[q];
                if (!act[j]) continue;
                const int spj = spec[j];
                const Impl::PairInfo& P = row[spj];
                if (P.model == Model::Tersoff) continue;
                const double dx = x[3 * j] - xi, dy = x[3 * j + 1] - yi, dz = x[3 * j + 2] - zi;
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 >= P.cut2 || r2 <= 0) continue;
                const double r = std::sqrt(r2);
                double dE;
                if (P.model == Model::EAM) {
                    double phi, dphi, dfj, dfi;
                    if (tables) {
                        const Impl::Tab2& T = tab2[P.tab2];
                        const double u = r * T.invh;
                        const int k = (int)u;
                        if (k >= T.n) continue;
                        const double t = u - k;
                        const double* c = &T.c[size_t(T.stride) * k];
                        phi = c[0] + t * (c[1] + t * (c[2] + t * c[3]));
                        dphi = (c[1] + t * (2.0 * c[2] + 3.0 * t * c[3])) * T.invh;
                        dfj = (c[5] + t * (2.0 * c[6] + 3.0 * t * c[7])) * T.invh;
                        dfi = T.stride == 12 ? (c[9] + t * (2.0 * c[10] + 3.0 * t * c[11])) * T.invh : dfj;
                    } else {
                        phi = m.pairAt(P.eamTab, r, dphi);
                        const int slotj = spSlot[spj];
                        m.densityAt(slotj, r, dfj);
                        if (slotj == sloti) dfi = dfj;
                        else m.densityAt(sloti, r, dfi);
                    }
                    dE = dphi + Fpi * dfj + Fp[j] * dfi;
                    ei += 0.5 * phi;
                } else {
                    const Impl::MorsePair& M = morse[P.morse];
                    const double ex = std::exp(-M.a * (r - M.r0));
                    const double phi = M.D * (ex * ex - 2.0 * ex) - M.phic - (r - M.rc) * M.dphic;
                    dE = 2.0 * M.a * M.D * (ex - ex * ex) - M.dphic;
                    ei += 0.5 * phi;
                }
                const double s = dE / r;
                fx += dx * s; fy += dy * s; fz += dz * s;
            }
            f[3 * i] = fx; f[3 * i + 1] = fy; f[3 * i + 2] = fz;
            if (atomEnergy) atomEnergy[i] = ei;
            esum += ei;
        }
        m.thr[t].v += esum;
    });

    // ---- Tersoff (scatter into per-thread buffers) ----
    if (m.anyTers) {
        m.tIdx.assign(nTotal, -1);
        m.tAtoms.clear();
        for (int i = 0; i < nReal; ++i)
            if (act[i] && m.spTers[spec[i]] >= 0) { m.tIdx[i] = (int)m.tAtoms.size(); m.tAtoms.push_back(i); }
        for (int k = nReal; k < nTotal; ++k) m.tIdx[k] = m.tIdx[owner[k - nReal]];
        const int nT = (int)m.tAtoms.size();
        if ((int)m.tbuf.size() < nth) m.tbuf.resize(nth);
        for (auto& v : m.tbuf) v.assign(size_t(3) * nT, 0.0);
        if ((int)m.tscratch.size() < nth) m.tscratch.resize(nth);
        using Nb = Impl::TNb;
        parallelChunks(nT, 64, [&](int b, int e, int t) {
            std::vector<Nb>& L = m.tscratch[t];
            double* buf = m.tbuf[t].data();
            auto add = [&](uint32_t k, double vx, double vy, double vz) {
                const int c = m.tIdx[k];
                buf[3 * c] += vx; buf[3 * c + 1] += vy; buf[3 * c + 2] += vz;
            };
            double esum = 0;
            for (int idx = b; idx < e; ++idx) {
                const int i = m.tAtoms[idx];
                const int ti = m.spTers[spec[i]];
                const TersoffElement& E = kTersoff[ti];
                const double xi = x[3 * i], yi = x[3 * i + 1], zi = x[3 * i + 2];
                L.clear();
                for (uint32_t q = nStart[i]; q < nStart[i + 1]; ++q) {
                    const uint32_t j = nList[q];
                    if (!act[j]) continue;
                    const int tj = m.spTers[spec[j]];
                    if (tj < 0) continue;
                    const Impl::TPair& P = m.tp[ti][tj];
                    const double dx = x[3 * j] - xi, dy = x[3 * j + 1] - yi, dz = x[3 * j + 2] - zi;
                    const double r2 = dx * dx + dy * dy + dz * dz;
                    if (r2 >= P.S * P.S || r2 <= 0) continue;
                    const double r = std::sqrt(r2);
                    Nb nb{j, tj, dx / r, dy / r, dz / r, r, 1.0, 0.0};
                    if (r > P.R) {
                        const double w = kPiD / (P.S - P.R), arg = w * (r - P.R);
                        nb.fc = 0.5 + 0.5 * std::cos(arg);
                        nb.dfc = -0.5 * w * std::sin(arg);
                    }
                    L.push_back(nb);
                }
                const int nl = (int)L.size();
                const double c2 = E.c * E.c, d2 = E.d * E.d, c2d2 = c2 / d2;
                double ei = 0;
                for (int a = 0; a < nl; ++a) {
                    const Nb& A = L[a];
                    const Impl::TPair& P = m.tp[ti][A.t];
                    double zeta = 0;
                    for (int k = 0; k < nl; ++k) {
                        if (k == a) continue;
                        const Nb& K = L[k];
                        const double cs = A.ux * K.ux + A.uy * K.uy + A.uz * K.uz;
                        const double u = E.h - cs, den = d2 + u * u;
                        zeta += K.fc * (1.0 + c2d2 * u * u / den);
                    }
                    double bij = 1.0, dbij = 0.0;
                    if (zeta > 0) {
                        const double z = E.beta * zeta, zn = std::pow(z, E.n);
                        bij = std::pow(1.0 + zn, -0.5 / E.n);
                        dbij = -0.5 * bij / (1.0 + zn) * zn / zeta;
                    }
                    const double fR = P.A * std::exp(-P.lam * A.r), fA = -P.B * std::exp(-P.mu * A.r);
                    ei += 0.5 * A.fc * (fR + bij * fA);
                    const double dEdr = 0.5 * (A.dfc * (fR + bij * fA) + A.fc * (-P.lam * fR - bij * P.mu * fA));
                    add(uint32_t(i), dEdr * A.ux, dEdr * A.uy, dEdr * A.uz);
                    add(A.j, -dEdr * A.ux, -dEdr * A.uy, -dEdr * A.uz);
                    const double pref = 0.5 * A.fc * fA * dbij;
                    if (pref == 0.0) continue;
                    for (int k = 0; k < nl; ++k) {
                        if (k == a) continue;
                        const Nb& K = L[k];
                        const double cs = A.ux * K.ux + A.uy * K.uy + A.uz * K.uz;
                        const double u = E.h - cs, den = d2 + u * u;
                        const double g = 1.0 + c2d2 * u * u / den;
                        const double dg = -2.0 * c2 * u / (den * den); // dg/dcos
                        const double cj = K.fc * dg / A.r, ck = K.fc * dg / K.r;
                        const double djx = cj * (K.ux - cs * A.ux), djy = cj * (K.uy - cs * A.uy),
                                     djz = cj * (K.uz - cs * A.uz);
                        const double dkx = K.dfc * g * K.ux + ck * (A.ux - cs * K.ux),
                                     dky = K.dfc * g * K.uy + ck * (A.uy - cs * K.uy),
                                     dkz = K.dfc * g * K.uz + ck * (A.uz - cs * K.uz);
                        add(A.j, -pref * djx, -pref * djy, -pref * djz);
                        add(K.j, -pref * dkx, -pref * dky, -pref * dkz);
                        add(uint32_t(i), pref * (djx + dkx), pref * (djy + dky), pref * (djz + dkz));
                    }
                }
                if (atomEnergy) atomEnergy[i] += ei;
                esum += ei;
            }
            m.thr[t].v += esum;
        });
        parallelChunks(nT, 2048, [&](int b, int e, int) {
            for (int c = b; c < e; ++c) {
                const int i = m.tAtoms[c];
                double sx = 0, sy = 0, sz = 0;
                for (const auto& v : m.tbuf) {
                    if (v.empty()) continue;
                    sx += v[3 * c]; sy += v[3 * c + 1]; sz += v[3 * c + 2];
                }
                f[3 * i] += sx; f[3 * i + 1] += sy; f[3 * i + 2] += sz;
            }
        });
    }

    double E = 0;
    for (const PaddedD& p : m.thr) E += p.v;
    return E;
}

} // namespace pot

// ---------------------------------------------------------------------------
// Material classification and equilibrium spacing
// ---------------------------------------------------------------------------
bool manyBodySpecies(const Material& mt, pot::SpeciesDef ss[2]) {
    ss[0] = ss[1] = pot::SpeciesDef{};
    if (mt.useCustomPotential) return false;
    const int zi = mt.category == "Metal" ? pot::zhouIndexForZ(mt.atomicNumber) : -1;
    if (zi >= 0) {
        ss[0] = ss[1] = {pot::Model::EAM, zi};
        return true;
    }
    if (mt.crystal != LatticeKind::Diamond) return false;
    if (mt.atomicNumber == 6) {
        ss[0] = ss[1] = {pot::Model::Tersoff, 0};
        return true;
    }
    if (mt.atomicNumber == 14) {
        // Mean atomic mass tells silicon (28.09) from silicon carbide (20.05).
        if (std::fabs(mt.atomicMass - 20.05f) < std::fabs(mt.atomicMass - 28.0855f)) {
            ss[0] = {pot::Model::Tersoff, 1};
            ss[1] = {pot::Model::Tersoff, 0};
        } else {
            ss[0] = ss[1] = {pot::Model::Tersoff, 1};
        }
        return true;
    }
    return false;
}

namespace {

// A material's crystal as a periodic supercell (all 26 neighbouring images), evaluated
// with the material's many-body potential. Atom b of the first cell is basis site b.
struct PeriodicCrystal {
    const LatticeDef& lat;
    pot::Engine eng;
    bool two = false, ok = false;
    double need = 0;

    PeriodicCrystal(const pot::SpeciesDef ss[2], const LatticeDef& l) : lat(l) {
        std::vector<pot::SpeciesDef> sp{ss[0]};
        two = ss[1].model != ss[0].model || ss[1].element != ss[0].element;
        if (two) sp.push_back(ss[1]);
        std::string err;
        ok = eng.setup(sp, {}, err);
        need = eng.cutoff() + eng.skin() + 0.2;
    }
    // Energy per atom (eV) at nearest-neighbour distance d (A), with atom `moved` displaced by dv;
    // forces (eV/A) of the real atoms optionally returned.
    double eval(double d, int moved = -1, const double* dv = nullptr, std::vector<double>* forces = nullptr) {
        const double cx = lat.cell.x * d, cy = lat.cell.y * d, cz = lat.cell.z * d;
        const int nx = std::max(1, (int)std::ceil(need / cx)), ny = std::max(1, (int)std::ceil(need / cy)),
                  nz = std::max(1, (int)std::ceil(need / cz));
        std::vector<double> x;
        std::vector<int> spec;
        for (int k = 0; k < nz; ++k)
            for (int j = 0; j < ny; ++j)
                for (int i = 0; i < nx; ++i)
                    for (size_t b = 0; b < lat.basis.size(); ++b) {
                        x.push_back((i + lat.basis[b].x) * cx);
                        x.push_back((j + lat.basis[b].y) * cy);
                        x.push_back((k + lat.basis[b].z) * cz);
                        spec.push_back(two && b >= 4 ? 1 : 0);
                    }
        const int N = (int)spec.size();
        if (moved >= 0 && moved < N)
            for (int c = 0; c < 3; ++c) x[3 * moved + c] += dv[c];
        std::vector<int> owner;
        for (int a = -1; a <= 1; ++a)
            for (int b = -1; b <= 1; ++b)
                for (int c = -1; c <= 1; ++c) {
                    if (!a && !b && !c) continue;
                    for (int i = 0; i < N; ++i) {
                        x.push_back(x[3 * i] + a * nx * cx);
                        x.push_back(x[3 * i + 1] + b * ny * cy);
                        x.push_back(x[3 * i + 2] + c * nz * cz);
                        spec.push_back(spec[i]);
                        owner.push_back(i);
                    }
                }
        std::vector<double> f(size_t(3) * N);
        eng.invalidate();
        const double E = eng.compute(N, (int)spec.size(), x.data(), owner.data(), spec.data(), nullptr, f.data()) / N;
        if (forces) *forces = std::move(f);
        return E;
    }
};

std::string cacheKey(const Material& m, const LatticeDef& lat, const pot::SpeciesDef ss[2]) {
    char key[512];
    std::snprintf(key, sizeof key, "%s|%d|%d|%d|%d|%d|%.4f %.4f %.4f|%zu|%.4f", m.name.c_str(), int(lat.kind),
                  ss[0].element, int(ss[0].model), ss[1].element, int(ss[1].model), lat.cell.x, lat.cell.y, lat.cell.z,
                  lat.basis.size(), m.atomicMass);
    return key;
}

std::mutex gCacheMutex;
std::map<std::string, double> gSpacingCache, gDtCache;

} // namespace

double manyBodySpacing(const Material& m, const LatticeDef& lat) {
    pot::SpeciesDef ss[2];
    if (!lat.valid || lat.basis.empty() || !manyBodySpecies(m, ss)) return 0.0;
    const std::string key = cacheKey(m, lat, ss);
    {
        std::lock_guard<std::mutex> lk(gCacheMutex);
        auto it = gSpacingCache.find(key);
        if (it != gSpacingCache.end()) return it->second;
    }
    PeriodicCrystal pc(ss, lat);
    if (!pc.ok) return 0.0;
    const double d0 = std::cbrt(m.atomVolume() / lat.volumePerSite) * 1e10;
    double lo = 0.85 * d0, hi = 1.15 * d0;
    const double g = 0.5 * (std::sqrt(5.0) - 1.0);
    double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo), f1 = pc.eval(x1), f2 = pc.eval(x2);
    for (int it = 0; it < 32; ++it) { // bracket 0.3 d0 -> ~1e-7 d0
        if (f1 < f2) { hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); f1 = pc.eval(x1); }
        else { lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); f2 = pc.eval(x2); }
    }
    const double d = 0.5 * (lo + hi) * 1e-10;
    std::lock_guard<std::mutex> lk(gCacheMutex);
    gSpacingCache[key] = d;
    return d;
}

double manyBodyStableDt(const Material& m, const LatticeDef& lat) {
    pot::SpeciesDef ss[2];
    if (!lat.valid || lat.basis.empty() || !manyBodySpecies(m, ss)) return 0.0;
    const std::string key = cacheKey(m, lat, ss);
    {
        std::lock_guard<std::mutex> lk(gCacheMutex);
        auto it = gDtCache.find(key);
        if (it != gDtCache.end()) return it->second;
    }
    const double d = manyBodySpacing(m, lat) * 1e10;
    PeriodicCrystal pc(ss, lat);
    if (!pc.ok || !(d > 0)) return 0.0;
    // Trace of the on-site force-constant matrix of each distinct site (the many-body analogue of
    // sum |phi''| that fitMorse uses), by central differences of the force on the displaced atom.
    const double h = 1e-4;
    double trMax = 0;
    for (int site : {0, pc.two && lat.basis.size() > 4 ? 4 : -1}) {
        if (site < 0) continue;
        double tr = 0;
        for (int c = 0; c < 3; ++c) {
            double dv[3] = {0, 0, 0};
            std::vector<double> fp, fm;
            dv[c] = h;
            pc.eval(d, site, dv, &fp);
            dv[c] = -h;
            pc.eval(d, site, dv, &fm);
            tr += -(fp[3 * site + c] - fm[3 * site + c]) / (2 * h);
        }
        trMax = std::max(trMax, tr);
    }
    const double k = trMax * pot::kEVJ * 1e20;  // N/m
    const double mass = double(m.atomicMass) * kAmu;
    // Tersoff: neighbours passing through the steep R..S cutoff are much stiffer than the
    // equilibrium curvature (SiC's Si-Si second shell sits just outside S), so halve the step.
    const double safety = ss[0].model == pot::Model::Tersoff ? 0.5 : 1.0;
    const double dt = k > 0 ? safety * 0.2 / std::sqrt(k / mass) : 0.0;
    std::lock_guard<std::mutex> lk(gCacheMutex);
    gDtCache[key] = dt;
    return dt;
}

// ---------------------------------------------------------------------------
// AtomicPotential: maps sim materials onto the engine
// ---------------------------------------------------------------------------
struct AtomicPotential::Impl {
    pot::Engine engine;
    std::vector<std::string> desc;              // per sim material
    std::vector<std::array<int, 2>> matSpecies; // per sim material: species on sites 0-3 / 4-7
    std::vector<int> spec;                      // per atom
    std::vector<double> x, f;
    std::vector<uint8_t> active;
    size_t nAtoms = 0;
    double energyJ = 0;
    float cutoffM = 0;

    void assignSpecies(const ParticleStore& s) {
        const size_t n = s.size();
        spec.resize(n);
        for (size_t i = 0; i < n; ++i) {
            const auto& ms = matSpecies[s.mat[i]];
            spec[i] = ms[s.site[i] >= 4 ? 1 : 0];
        }
        nAtoms = n;
    }
};

AtomicPotential::AtomicPotential() : impl_(std::make_unique<Impl>()) {}
AtomicPotential::~AtomicPotential() = default;

bool AtomicPotential::build(Simulation& sim, std::string& error) {
    Impl& m = *impl_;
    const std::vector<Material>& mats = sim.materials();
    const int nm = (int)mats.size();
    std::vector<pot::SpeciesDef> species;
    std::vector<int> spMat;
    m.desc.assign(nm, "Morse pair (fitted to cohesive energy, bulk modulus and density)");
    m.matSpecies.assign(nm, {0, 0});
    bool any = false;
    auto addSpecies = [&](pot::Model model, int el, int mat) {
        species.push_back({model, el});
        spMat.push_back(mat);
        return (int)species.size() - 1;
    };
    for (int a = 0; a < nm; ++a) {
        pot::SpeciesDef ss[2];
        if (!manyBodySpecies(mats[a], ss)) {
            const int s = addSpecies(pot::Model::Morse, -1, a);
            m.matSpecies[a] = {s, s};
            continue;
        }
        any = true;
        if (ss[0].model == pot::Model::EAM) {
            int cnt;
            const pot::ZhouElement* el = pot::zhouElements(cnt);
            const int s = addSpecies(pot::Model::EAM, ss[0].element, a);
            m.matSpecies[a] = {s, s};
            m.desc[a] = std::string("EAM (Zhou, Johnson & Wadley 2004), ") + el[ss[0].element].symbol;
        } else if (ss[0].element == ss[1].element) {
            const int s = addSpecies(pot::Model::Tersoff, ss[0].element, a);
            m.matSpecies[a] = {s, s};
            m.desc[a] = ss[0].element == 0 ? "Tersoff (1988/1989), C" : "Tersoff (1989), Si";
        } else {
            const int sA = addSpecies(pot::Model::Tersoff, ss[0].element, a);
            const int sB = addSpecies(pot::Model::Tersoff, ss[1].element, a);
            m.matSpecies[a] = {sA, sB};
            m.desc[a] = "Tersoff (1989) Si-C, zincblende: lattice sites 0-3 Si, 4-7 C";
        }
    }
    if (!any) { error = "No material has an EAM or Tersoff potential."; return false; }

    const int ns = (int)species.size();
    std::vector<pot::MorseDef> morse(size_t(ns) * ns);
    for (int a = 0; a < ns; ++a)
        for (int b = 0; b < ns; ++b) {
            const Simulation::PairPot& pp = sim.morsePair(spMat[a], spMat[b]);
            pot::MorseDef& d = morse[size_t(a) * ns + b];
            d.D = double(pp.D) / pot::kEVJ;
            d.a = double(pp.a) * 1e-10;
            d.r0 = double(pp.r0) * 1e10;
            d.rc = std::sqrt(double(pp.rc2)) * 1e10;
        }
    if (!m.engine.setup(species, morse, error)) return false;
    m.cutoffM = float(m.engine.cutoff() * 1e-10);
    m.assignSpecies(sim.store());
    return true;
}

void AtomicPotential::computeForces(Simulation& sim) {
    Impl& m = *impl_;
    ParticleStore& s = sim.store();
    const int n = (int)s.size();
    if (size_t(n) != m.nAtoms) m.assignSpecies(s);
    m.x.resize(size_t(3) * n);
    m.f.resize(size_t(3) * n);
    m.active.resize(n);
    parallelChunks(n, 4096, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            m.x[3 * i] = double(s.pos[i].x) * 1e10;
            m.x[3 * i + 1] = double(s.pos[i].y) * 1e10;
            m.x[3 * i + 2] = double(s.pos[i].z) * 1e10;
            m.active[i] = (s.flags[i] & PF_DEAD) ? 0 : 1;
        }
    });
    const double E = m.engine.compute(n, n, m.x.data(), nullptr, m.spec.data(), m.active.data(), m.f.data());
    m.energyJ = E * pot::kEVJ;
    parallelChunks(n, 4096, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            if (s.flags[i] & (PF_DEAD | PF_FIXED)) { s.force[i] = Vec3(); continue; }
            s.force[i] = Vec3(float(m.f[3 * i] * pot::kEVperAtoN), float(m.f[3 * i + 1] * pot::kEVperAtoN),
                              float(m.f[3 * i + 2] * pot::kEVperAtoN));
        }
    });
}

float AtomicPotential::cutoff() const { return impl_->cutoffM; }
double AtomicPotential::potentialEnergy() const { return impl_->energyJ; }
std::string AtomicPotential::describe(int simMaterial) const {
    if (simMaterial < 0 || simMaterial >= (int)impl_->desc.size()) return "Morse pair (fitted)";
    return impl_->desc[simMaterial];
}

} // namespace ap
