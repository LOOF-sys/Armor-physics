// Scene construction, time stepping and measurement for each validation category.
//
// Resolution: every case has a characteristic length (rod diameter, plate thickness)
// that is resolved by N particles ("particles across"). Precision levels are powers
// of two apart, so by default the experiment is replica-scaled by a factor in
// [0.71, 1.41] to make that length exactly N spacings. Replica scaling leaves
// stresses, velocities, strains and P/L unchanged; only the log strain-rate term of
// Johnson-Cook (~0.5% for C = 0.014) and conduction/gravity (negligible over
// microseconds; gravity is off) break it. All reported lengths are converted back to
// experiment scale. --no-scale runs the true size at the nearest level instead.
#include "Analysis.h"
#include "Cases.h"
#include "Simulation.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <regex>

namespace val {
using namespace ap;

namespace {

using Clock = std::chrono::steady_clock;
double secondsSince(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

std::string fmt(const char* f, ...) {
    char buf[1024];
    va_list ap;
    va_start(ap, f);
    std::vsnprintf(buf, sizeof buf, f, ap);
    va_end(ap);
    return buf;
}

// Nearest odd integer >= lo (odd layer counts centre the lattice inside a slab).
int oddAtLeast(double x, int lo) {
    int n = std::max(lo, (int)std::lround(x));
    if (n % 2 == 0) n += (x > n ? 1 : -1);
    return std::max(lo | 1, n);
}

struct Resolution {
    int level = 0;
    double h = 0, scale = 1, across = 0;
};

Resolution chooseResolution(double charLength, int N, bool exact) {
    Resolution r;
    const double want = charLength / std::max(1, N);
    r.level = std::clamp((int)std::lround(std::log2(want / kLevelBaseSpacing)), 1, kMaxLevel);
    r.h = Simulation::levelSpacing(r.level);
    r.scale = exact ? N * r.h / charLength : 1.0;
    r.across = charLength * r.scale / r.h;
    return r;
}

// Maps a material description from the CSVs to a built-in material.
std::string dbNameFor(const std::string& desc) {
    const std::string d = lower(trim(desc));
    if (d.empty()) return "";
    if (d == "sic" || contains(d, "silicon carbide")) return "Silicon Carbide";
    if (d == "b4c" || contains(d, "boron carbide")) return "Boron Carbide";
    if (d == "al2o3" || contains(d, "alumina") || contains(d, "ad995") || contains(d, "ad-995")) return "Alumina Ceramic";
    if (d == "wha" || contains(d, "heavy alloy") || contains(d, "tungsten alloy") || contains(d, "w alloy") ||
        contains(d, "w-ni") || contains(d, "wni") || contains(d, "sinter") || contains(d, "93w") || contains(d, "90w") ||
        contains(d, "97w") || contains(d, "91w") || contains(d, "95w"))
        return "Tungsten Heavy Alloy";
    if (d == "du" || contains(d, "uranium") || contains(d, "u-0.75") || contains(d, "u-3/4")) return "Depleted Uranium";
    if (d == "w" || contains(d, "tungsten")) return "Tungsten (pure)";
    if (d == "cu" || contains(d, "copper")) return "Copper (OFHC)";
    if (contains(d, "quartz") || contains(d, "pmma") || contains(d, "sapphire")) return ""; // no built-in
    if (contains(d, "armco") || contains(d, "iron")) return "Mild Steel";
    if (contains(d, "mild") || contains(d, "1020") || contains(d, "1018") || contains(d, "1006") || contains(d, "a36"))
        return "Mild Steel";
    if (contains(d, "high-hardness") || contains(d, "high hardness") || contains(d, "hha") || contains(d, "maraging"))
        return "High-Hardness Steel";
    if (d == "rha" || contains(d, "4340") || contains(d, "armo") || contains(d, "steel") || contains(d, "hzb") ||
        contains(d, "st52") || contains(d, "304"))
        return "RHA Steel";
    if (contains(d, "7039")) return "Aluminium 7039";
    if (contains(d, "alumin") || contains(d, "6061") || contains(d, "2024") || d == "al") return "Aluminium 6061-T6";
    if (contains(d, "concrete") || contains(d, "grout")) return "Concrete (C40)";
    if (contains(d, "lead")) return "Lead";
    if (contains(d, "titanium") || contains(d, "ti-6")) return "Titanium Ti-6Al-4V";
    return "";
}

// All "dia A mm x B mm" pairs in a text (m).
std::vector<std::pair<double, double>> diaByLength(const std::string& text) {
    std::vector<std::pair<double, double>> out;
    const std::regex re(R"(dia\s*([0-9.]+)\s*mm\s*x\s*([0-9.]+)\s*mm)", std::regex::icase);
    for (auto it = std::sregex_iterator(text.begin(), text.end(), re); it != std::sregex_iterator(); ++it)
        out.push_back({std::stod((*it)[1].str()) * 1e-3, std::stod((*it)[2].str()) * 1e-3});
    return out;
}

// Registers a modified copy of a built-in material and returns its name.
std::string variant(MaterialDB& db, const std::string& base, const std::string& tag,
                    const std::function<void(Material&)>& mod) {
    const int bi = db.find(base);
    if (bi < 0) return "";
    Material m = db[bi];
    m.name = base + " [" + tag + "]";
    m.builtin = false;
    mod(m);
    db.add(m);
    return m.name;
}

double longitudinalSpeed(const Material& m) { return std::sqrt((m.bulkModulus + 4.0 / 3.0 * m.shearModulus) / m.density); }
double bulkSpeed(const Material& m) { return std::sqrt(m.bulkModulus / m.density); }

Scene baseScene(const std::string& name) {
    Scene s;
    s.name = name;
    s.autoGround = false;
    s.groundY = -1e3f;
    s.settings.gravity = false;
    s.settings.groundPlane = false;
    s.hasProjectile = false;
    return s;
}

SimSettings baseSettings(int level, const RunOptions& o) {
    SimSettings s;
    s.level = level;
    s.threads = o.threads;
    s.gravity = false;
    s.groundPlane = false;
    s.mode = TestMode::Structure;
    if (o.advanced >= 0) s.advancedMaterials = o.advanced != 0;
    return s;
}

// Max temperature and broken-bond fraction: flags runs where bonds failed in compression.
std::string damageSummary(const SimStats& s) {
    return fmt("max T %.0f K, %.1f%% of bonds broken, %zu molten; ", s.maxTemp,
               s.bonds ? 100.0 * double(s.brokenBonds) / double(s.bonds) : 0.0, s.molten);
}

// Energy closure (%) of the run: everything booked against the initial kinetic energy.
double energyClosure(const SimStats& s) {
    const double booked = s.kineticEnergy + s.elasticEnergy + s.heatEnergy + s.coldWork + s.escapedEnergy;
    return s.initialEnergy > 0 ? 100.0 * (booked / s.initialEnergy - 1.0) : kNaN;
}

Metric* findMetric(std::vector<Metric>& v, const std::string& name) {
    for (Metric& m : v)
        if (m.name == name) return &m;
    return nullptr;
}

void setSim(CaseResult& r, const std::string& name, double sim) {
    if (Metric* m = findMetric(r.metrics, name)) m->sim = sim;
}

// Time history written to <historyDir>/<id>.csv.
struct History {
    std::vector<std::string> cols;
    std::vector<std::vector<double>> rows;
    void add(std::vector<double> r) { rows.push_back(std::move(r)); }
    void write(const RunOptions& o, const std::string& id) const {
        if (o.historyDir.empty() || rows.empty()) return;
        std::error_code ec;
        std::filesystem::create_directories(o.historyDir, ec);
        std::ofstream f(o.historyDir + "/" + id + ".csv");
        for (size_t i = 0; i < cols.size(); ++i) f << (i ? "," : "") << cols[i];
        f << "\n";
        // Thin to at most ~4000 rows.
        const size_t stride = std::max<size_t>(1, rows.size() / 4000);
        for (size_t k = 0; k < rows.size(); k += stride) {
            for (size_t i = 0; i < rows[k].size(); ++i) f << (i ? "," : "") << rows[k][i];
            f << "\n";
        }
    }
};

// Periodic console progress.
struct Progress {
    Clock::time_point t0 = Clock::now();
    double next = 20.0;
    bool quiet = false;
    void tick(const std::string& id, const std::string& line) {
        if (quiet) return;
        const double el = secondsSince(t0);
        if (el < next) return;
        next = el + 30.0;
        std::printf("    [%s] %6.0f s  %s\n", id.c_str(), el, line.c_str());
        std::fflush(stdout);
    }
};

bool buildSim(Simulation& sim, const Scene& s, const MaterialDB& db, const SimSettings& set, CaseResult& res,
              const Resolution& r) {
    std::string err;
    const auto t0 = Clock::now();
    res.level = r.level;
    res.spacing = r.h;
    res.scale = r.scale;
    res.across = r.across;
    if (!sim.build(s, db, set, err)) {
        res.status = "failed: build: " + err;
        return false;
    }
    res.buildSeconds = secondsSince(t0);
    res.particles = sim.store().size();
    res.advanced = set.advancedMaterials;
    return true;
}

// =====================================================================================
// Penetration into a semi-infinite target (long rods, ceramics, concrete)
// =====================================================================================
struct PenSetup {
    std::string projMat, targetMat;
    ProjectileKind kind = ProjectileKind::Cylinder;
    double D = 0, L = 0, v = 0, noseLen = 0, refMass = 0; // experiment scale (m, m/s, kg)
    double targetRadius = 0, targetDepth = 0;           // m
    double Pref = 0;                                    // m
    // Optional layered target: a free (unconfined) front tile of frontMat on top of the main target.
    std::string frontMat;
    double frontRadius = 0, frontThickness = 0;         // m
    bool rigid = false;                                 // non-eroding projectile (concrete)
    std::string metric = "P";
    std::string err;
};

void runPenetration(const CaseSpec& c, const RunOptions& o, MaterialDB& db, const PenSetup& ps, CaseResult& res) {
    const int N = resolvedAcross(c, o);
    const Resolution r = chooseResolution(ps.D, N, o.exactScale);
    const double sc = r.scale, h = r.h;
    Scene s = baseScene(c.id);
    double z0 = 0; // front face of the main target
    if (!ps.frontMat.empty()) {
        // Odd layer counts put particle centres h/2 inside each face, so the tile and the
        // backing sit exactly one spacing apart (no overlap, no gap).
        const int nl = oddAtLeast(ps.frontThickness * sc / h, 3);
        Part f;
        f.name = "Front tile";
        f.shape = ShapeKind::Cylinder;
        f.material = ps.frontMat;
        f.size = {float(2 * ps.frontRadius * sc), float(2 * ps.frontRadius * sc), float(nl * h)};
        f.position = {0, 0, float(0.5 * nl * h)};
        f.welded = false; // glued tile: separate body, contact only
        f.sleepUntilHit = true;
        s.parts.push_back(f);
        z0 = nl * h;
        res.notes += fmt("front %s tile %.1f mm thick (%d layers), radius %.1f D, free lateral surface; ",
                         ps.frontMat.c_str(), nl * h / sc * 1e3, nl, ps.frontRadius / ps.D);
    }
    const int nt = oddAtLeast(ps.targetDepth * sc / h, 3);
    Part t;
    t.name = "Target";
    t.shape = ShapeKind::Cylinder;
    t.material = ps.targetMat;
    t.size = {float(2 * ps.targetRadius * sc), float(2 * ps.targetRadius * sc), float(nt * h)};
    t.position = {0, 0, float(z0 + 0.5 * nt * h)};
    t.anchor = AnchorKind::Edges; // lateral boundary fixed: stands in for the surrounding semi-infinite material
    t.sleepUntilHit = true;
    t.welded = ps.frontMat.empty();
    s.parts.push_back(t);
    s.hasProjectile = true;
    ProjectileDef& p = s.projectile;
    p.name = c.id;
    p.source = c.source;
    p.kind = ps.kind;
    p.material = ps.projMat;
    p.secondaryMaterial = ps.projMat;
    p.diameter = float(ps.D * sc);
    p.length = float(ps.L * sc);
    p.noseLength = float(ps.noseLen * sc);
    p.finCount = 0;
    p.velocity = float(ps.v);
    p.referenceMass = ps.refMass > 0 ? float(ps.refMass * sc * sc * sc) : 0.f;

    Simulation sim;
    if (!buildSim(sim, s, db, baseSettings(r.level, o), res, r)) return;
    res.notes += fmt("target %.0f mm dia x %.0f mm (radius %.1f D, depth %.2f x P_exp), lateral edge fixed; ",
                     2e3 * ps.targetRadius, 1e3 * ps.targetDepth, ps.targetRadius / ps.D, ps.targetDepth / ps.Pref);
    if (!sim.shot().hit) { res.status = "failed: projectile misses the target"; return; }
    if (o.dryRun) { res.status = "dry run"; return; }

    const double Ls = ps.L * sc, Ps = ps.Pref * sc, v = ps.v;
    const double scaleLen = ps.rigid ? Ps : std::max(Ls, 0.5 * Ps);
    const double tCap = o.timeFactor * (ps.rigid ? 5.0 * Ps / v : 4.0 * std::max(Ls, Ps) / v);
    const double tMin = ps.rigid ? Ps / v : Ls / v;
    const double W = 0.2 * scaleLen / v;
    const double tol = std::max(0.003 * scaleLen, 0.25 * h);

    History hist;
    hist.cols = {"t_us", "P_mm", "v_rod_ms", "mass_frac", "awake", "broken_bonds"};
    std::vector<std::pair<double, double>> Pt;
    Progress prog;
    prog.quiet = o.quiet;
    const auto t0 = Clock::now();
    uint64_t n = 0;
    double Pmax = 0;
    std::string stop = "stopped at time cap";
    for (;;) {
        sim.step();
        ++n;
        if (n % 10 && sim.time() < tCap) continue;
        sim.computeStats();
        const SimStats& st = sim.stats();
        if (!std::isfinite(st.penetration)) { stop = "failed: non-finite state"; break; }
        Pt.push_back({sim.time(), st.penetration});
        Pmax = std::max(Pmax, (double)st.penetration);
        hist.add({sim.time() * 1e6 / sc, st.penetration / sc * 1e3, st.projectileVelocity, st.projectileMassFraction,
                  (double)st.awake, (double)st.brokenBonds});
        if (st.perforated) { stop = "perforated"; break; }
        if (sim.time() >= tCap) break;
        if (sim.time() > tMin) {
            const double tOld = sim.time() - W;
            auto it = std::upper_bound(Pt.begin(), Pt.end(), tOld,
                                       [](double tv, const std::pair<double, double>& e) { return tv < e.first; });
            if (it != Pt.begin()) {
                --it;
                if (st.penetration - it->second < tol) { stop = "ok"; break; }
            }
        }
        prog.tick(c.id, fmt("t %.1f/%.1f us  P %.1f mm  v %.0f m/s  mass %.0f%%  awake %zu  %.1f ms/step",
                            sim.time() * 1e6 / sc, tCap * 1e6 / sc, st.penetration / sc * 1e3, st.projectileVelocity,
                            100.0 * st.projectileMassFraction, st.awake, 1e3 * secondsSince(t0) / n));
    }
    sim.computeStats();
    const SimStats& st = sim.stats();
    res.wallSeconds = secondsSince(t0);
    res.steps = n;
    res.simTimeUs = sim.time() * 1e6 / sc;
    res.status = stop;
    res.energyErrPct = energyClosure(st);
    res.notes += damageSummary(st);
    const double Pmm = st.penetration / sc * 1e3;
    setSim(res, ps.metric, Pmm);
    setSim(res, "P/L", st.penetration / Ls);
    res.notes += fmt("max P %.1f mm, residual intact projectile %.0f%% at %.0f m/s; ", Pmax / sc * 1e3,
                     100.0 * st.projectileMassFraction, st.projectileVelocity);
    if (Metric* m = findMetric(res.metrics, "P_Tate")) {
        const int pi = db.find(ps.projMat), ti = db.find(ps.targetMat);
        if (pi >= 0 && ti >= 0) {
            const PenetrationEstimate pe = estimatePenetration(db[pi], db[ti], ps.v, ps.L);
            m->sim = pe.depth * 1e3;
        }
    }
    hist.write(o, c.id);
}

void runLongRod(const CaseSpec& c, const RunOptions& o, MaterialDB& db, CaseResult& res) {
    const Row& r = c.row;
    PenSetup ps;
    const double P = findMetric(res.metrics, "P")->exp * 1e-3;
    const double PL = findMetric(res.metrics, "P/L")->exp;
    ps.L = P / PL;
    ps.D = c.charLength;
    ps.v = num(r, "v_ms");
    ps.Pref = P;
    const std::string rodBase = dbNameFor(cell(r, "rod_material"));
    if (rodBase.empty()) { res.status = "failed: unknown rod material '" + cell(r, "rod_material") + "'"; return; }
    const double rho = num(r, "rod_density_kgm3");
    ps.projMat = has(rho) ? variant(db, rodBase, fmt("rho %.0f", rho), [&](Material& m) { m.density = (float)rho; })
                          : rodBase;
    const std::string tdesc = c.cat == Category::Ceramic ? cell(r, "ceramic") : cell(r, "target");
    std::string tBase = dbNameFor(tdesc.empty() ? "RHA" : tdesc);
    if (tBase.empty()) { res.status = "failed: no built-in material for target '" + tdesc + "'"; return; }
    ps.targetMat = tBase;
    if (c.cat == Category::Ceramic) {
        const double rc = num(r, "ceramic_density_kgm3");
        if (has(rc)) ps.targetMat = variant(db, tBase, fmt("rho %.0f", rc), [&](Material& m) { m.density = (float)rc; });
    } else {
        const double bhn = num(r, "target_BHN");
        if (o.hardnessScaling && has(bhn) && bhn > 0) {
            const double f = bhn / 300.0;
            ps.targetMat = variant(db, tBase, fmt("BHN %.0f", bhn), [&](Material& m) {
                m.yieldA = float(m.yieldA * f);
                m.hardenB = float(m.hardenB * f);
            });
            res.notes += fmt("target JC A,B scaled by BHN/300 = %.2f; ", f);
        }
    }
    ps.kind = ProjectileKind::Cylinder; // flat-faced rod (nose shape is a minor effect at L/D >= 10)
    ps.targetRadius = o.targetRadiusD * ps.D;
    ps.targetDepth = 1.3 * P + 4.0 * ps.D;
    if (c.cat == Category::Ceramic) {
        // "dia A mm x B mm ... backing dia C mm x E mm": a ceramic tile on a steel backing.
        const auto dims = diaByLength(cell(r, "confinement"));
        if (dims.size() >= 2 && contains(cell(r, "confinement"), "backing")) {
            ps.frontMat = ps.targetMat;
            ps.frontRadius = 0.5 * dims[0].first;
            ps.frontThickness = dims[0].second;
            ps.targetMat = "RHA Steel";
            ps.targetRadius = std::min(0.5 * dims[1].first, o.targetRadiusD * ps.D);
            ps.targetDepth = std::min(dims[1].second, 1.3 * std::max(0.0, P - ps.frontThickness) + 4.0 * ps.D);
            res.notes += "steel backing as built-in RHA (truncated to the semi-infinite radius); ";
        } else {
            res.notes += "ceramic modelled as a semi-infinite cylinder with fixed lateral edge (confinement); ";
        }
    }
    runPenetration(c, o, db, ps, res);
}

void runConcrete(const CaseSpec& c, const RunOptions& o, MaterialDB& db, CaseResult& res) {
    const Row& r = c.row;
    PenSetup ps;
    ps.metric = "DOP";
    ps.rigid = true;
    ps.D = num(r, "D_mm") * 1e-3;
    ps.L = num(r, "L_mm") * 1e-3;
    ps.v = num(r, "v_ms");
    ps.Pref = num(r, "DOP_mm") * 1e-3;
    const double crh = num(r, "CRH");
    // Tangent-ogive nose length for caliber-radius-head psi: l = D sqrt(psi - 1/4). The solver's
    // nose is a cone of that length (nose factor 0.083 vs 0.106 for a CRH-3 ogive).
    ps.noseLen = has(crh) && crh > 0.25 ? ps.D * std::sqrt(crh - 0.25) : 1.5 * ps.D;
    ps.noseLen = std::min(ps.noseLen, 0.6 * ps.L);
    ps.kind = ProjectileKind::LongRod;
    const double mass = num(r, "mass_kg");
    ps.refMass = has(mass) ? mass : 0;
    ps.projMat = "High-Hardness Steel"; // 4340 at Rc 43-53: hard steel, essentially rigid here
    const double fc = num(r, "concrete_fc_MPa"), rho = num(r, "concrete_density_kgm3");
    ps.targetMat = variant(db, "Concrete (C40)", fmt("fc %.0f", has(fc) ? fc : 40.0), [&](Material& m) {
        if (has(fc) && fc > 0) {
            // Built-in C40: yieldA = fc and tensile = fc / 10; keep those ratios.
            const double f = fc * 1e6 / m.yieldA;
            m.yieldA = float(fc * 1e6);
            m.tensileStrength = float(m.tensileStrength * f);
        }
        if (has(rho) && rho > 0) m.density = (float)rho;
    });
    const double tdia = num(r, "target_diameter_mm") * 1e-3, tlen = num(r, "target_length_mm") * 1e-3;
    ps.targetRadius = 6.0 * ps.D;
    if (has(tdia) && tdia > 0) ps.targetRadius = std::min(ps.targetRadius, 0.5 * tdia);
    ps.targetDepth = 1.4 * ps.Pref + 4.0 * ps.D;
    if (has(tlen) && tlen > 0) ps.targetDepth = std::min(ps.targetDepth, tlen);
    res.notes += "conical nose of the ogive's length; ";
    runPenetration(c, o, db, ps, res);
}

// =====================================================================================
// Taylor impact
// =====================================================================================
void runTaylor(const CaseSpec& c, const RunOptions& o, MaterialDB& db, CaseResult& res) {
    const Row& r = c.row;
    const std::string base = dbNameFor(cell(r, "material"));
    if (base.empty()) { res.status = "failed: no built-in material for '" + cell(r, "material") + "'"; return; }
    const double rho = num(r, "density_kgm3");
    const Row* jc = c.extra.empty() ? nullptr : &c.extra[0];
    const std::string mat = variant(db, base, "Taylor " + c.id, [&](Material& m) {
        if (jc) {
            const double A = num(*jc, "A_MPa"), B = num(*jc, "B_MPa"), n = num(*jc, "n"), C = num(*jc, "C"),
                         mm = num(*jc, "m"), Tm = num(*jc, "Tmelt_K"), cp = num(*jc, "cp_JkgK"),
                         rj = num(*jc, "density_kgm3");
            if (has(A)) m.yieldA = float(A * 1e6);
            if (has(B)) m.hardenB = float(B * 1e6);
            if (has(n)) m.hardenN = (float)n;
            if (has(C)) m.rateC = (float)C;
            if (has(mm)) m.thermalM = (float)mm;
            if (has(Tm)) m.meltTemp = (float)Tm;
            if (has(cp)) m.specificHeat = (float)cp;
            if (has(rj)) m.density = (float)rj;
        }
        if (has(rho)) m.density = (float)rho;
    });
    if (jc) res.notes += "JC constants from " + cell(*jc, "source") + "; ";
    else res.notes += "built-in JC constants (no jc_materials.csv match); ";
    const double L0 = num(r, "L0_mm") * 1e-3, D0 = num(r, "D0_mm") * 1e-3, v0 = num(r, "v_ms");
    const int N = resolvedAcross(c, o);
    const Resolution rs = chooseResolution(D0, N, o.exactScale);
    const double sc = rs.scale, h = rs.h;
    Scene s = baseScene(c.id);
    Part anvil;
    anvil.shape = ShapeKind::Box;
    anvil.material = "High-Hardness Steel";
    if (o.anvil == "elastic") {
        // Thick hard-steel block, lateral edges fixed: an elastic anvil (contact with a deformable body).
        anvil.name = "Elastic anvil";
        anvil.size = {float(6 * D0 * sc), float(6 * D0 * sc), float(3 * D0 * sc)};
        anvil.position = {0, 0, float(1.5 * D0 * sc)};
        anvil.anchor = AnchorKind::Edges;
        anvil.sleepUntilHit = true;
        res.notes += "elastic hard-steel anvil; ";
    } else {
        anvil.name = "Rigid anvil";
        anvil.size = {float(6 * D0 * sc), float(6 * D0 * sc), float(3 * h)};
        anvil.position = {0, 0, float(1.5 * h)};
        anvil.anchor = AnchorKind::Rigid;
    }
    s.parts.push_back(anvil);
    s.hasProjectile = true;
    ProjectileDef& p = s.projectile;
    p.name = c.id;
    p.kind = ProjectileKind::Cylinder;
    p.material = mat;
    p.secondaryMaterial = mat;
    p.diameter = float(D0 * sc);
    p.length = float(L0 * sc);
    p.velocity = float(v0);
    Simulation sim;
    if (!buildSim(sim, s, db, baseSettings(rs.level, o), res, rs)) return;
    if (!sim.shot().hit) { res.status = "failed: rod misses the anvil"; return; }
    if (o.dryRun) { res.status = "dry run"; return; }

    // Geometry of the rod's particle cloud. Extents of particle centres plus one spacing
    // (each particle stands for a cube of side h); final/initial ratios cancel the
    // lattice sampling of the original surface.
    struct Geo { double length = 0, footprint = 0, maxRadius = 0; size_t n = 0; };
    auto measure = [&](bool attachedOnly) {
        const ParticleStore& ps = sim.store();
        Geo g;
        double zmin = 1e30, zmax = -1e30, cx = 0, cy = 0;
        size_t cnt = 0;
        auto use = [&](size_t i) {
            if (!(ps.flags[i] & PF_PROJECTILE) || (ps.flags[i] & PF_DEAD)) return false;
            if (attachedOnly && ps.bCount[i] > 0 && ps.intact[i] == 0) return false;
            return true;
        };
        for (size_t i = 0; i < ps.size(); ++i) {
            if (!use(i)) continue;
            zmin = std::min(zmin, (double)ps.pos[i].z);
            zmax = std::max(zmax, (double)ps.pos[i].z);
            cx += ps.pos[i].x; cy += ps.pos[i].y; ++cnt;
        }
        if (!cnt) return g;
        cx /= cnt; cy /= cnt;
        double rFace = 0, rAll = 0;
        for (size_t i = 0; i < ps.size(); ++i) {
            if (!use(i)) continue;
            const double rr = std::hypot(ps.pos[i].x - cx, ps.pos[i].y - cy);
            rAll = std::max(rAll, rr);
            if (ps.pos[i].z > zmax - h) rFace = std::max(rFace, rr); // impact face (nose at +z)
        }
        g.length = zmax - zmin + h;
        g.footprint = 2 * rFace + h;
        g.maxRadius = 2 * rAll + h;
        g.n = cnt;
        return g;
    };
    const Geo g0 = measure(false);

    const double cRod = longitudinalSpeed(db[db.find(mat)]);
    const double tCap = o.timeFactor * 5.0 * L0 * sc / v0;
    const double settle = 3.0 * L0 * sc / cRod;
    double tStopped = -1;
    History hist;
    hist.cols = {"t_us", "v_rod_ms", "length_mm", "footprint_mm"};
    Progress prog;
    prog.quiet = o.quiet;
    const auto t0 = Clock::now();
    uint64_t n = 0;
    std::string stop = "stopped at time cap";
    for (;;) {
        sim.step();
        ++n;
        if (n % 10 && sim.time() < tCap) continue;
        sim.computeStats();
        const SimStats& st = sim.stats();
        if (n % 100 == 0) {
            const Geo g = measure(true);
            hist.add({sim.time() * 1e6 / sc, st.projectileVelocity, L0 * 1e3 * g.length / g0.length,
                      D0 * 1e3 * g.footprint / g0.footprint});
        }
        if (tStopped < 0 && st.projectileVelocity < 0.02 * v0) tStopped = sim.time();
        if (tStopped >= 0 && sim.time() > tStopped + settle) { stop = "ok"; break; }
        if (sim.time() >= tCap) break;
        prog.tick(c.id, fmt("t %.1f us  v %.1f m/s  %.1f ms/step", sim.time() * 1e6 / sc, st.projectileVelocity,
                            1e3 * secondsSince(t0) / n));
    }
    const Geo g = measure(true);
    sim.computeStats();
    res.energyErrPct = energyClosure(sim.stats());
    res.notes += damageSummary(sim.stats());
    res.wallSeconds = secondsSince(t0);
    res.steps = n;
    res.simTimeUs = sim.time() * 1e6 / sc;
    res.status = stop;
    setSim(res, "Lf", L0 * 1e3 * g.length / g0.length);
    setSim(res, "Df", D0 * 1e3 * g.footprint / g0.footprint);
    res.notes += fmt("Lf/L0 %.3f, Df/D0 %.3f, max diameter/D0 %.3f, rod stopped at %.1f us; ", g.length / g0.length,
                     g.footprint / g0.footprint, g.maxRadius / g0.maxRadius,
                     tStopped >= 0 ? tStopped * 1e6 / sc : -1.0);
    hist.write(o, c.id);
}

// =====================================================================================
// Flyer-plate impacts (Hugoniot, spall)
// =====================================================================================
struct Plate {
    Simulation sim;
    Resolution r;
    int nf = 0, nt = 0;     // layers in flyer / target
    double R = 0;           // plate radius (scaled)
    double gap = 0;
    int targetPart = 1;
    bool bonded = false;    // flyer bonded to the target at t = 0 (ideal impact plane, no contact model)
};

// Builds a flyer (z < 0) moving at +v into a target occupying z in [0, nt h].
bool buildPlate(Plate& P, const CaseSpec& c, const RunOptions& o, const MaterialDB& db, const std::string& flyerMat,
                const std::string& targetMat, double v, CaseResult& res) {
    const double h = P.r.h;
    Scene s = baseScene(c.id);
    P.gap = P.bonded ? 0.0 : 0.05 * h;
    Part f;
    f.name = "Flyer";
    f.shape = ShapeKind::Cylinder;
    f.material = flyerMat;
    f.size = {float(2 * P.R), float(2 * P.R), float(P.nf * h)};
    f.position = {0, 0, float(-0.5 * P.nf * h - P.gap)};
    f.initialVelocity = {0, 0, float(v)};
    f.welded = P.bonded; // bonded: both parts welded, one spacing apart, so bonds span the impact plane
    Part t = f;
    t.name = "Target";
    t.material = targetMat;
    t.size.z = float(P.nt * h);
    t.position = {0, 0, float(0.5 * P.nt * h)};
    t.initialVelocity = {0, 0, 0};
    s.parts.push_back(f);
    s.parts.push_back(t);
    return buildSim(P.sim, s, db, baseSettings(P.r.level, o), res, P.r);
}

// Particles of target layer k (0 = impact face) within radius rc of the axis.
std::vector<uint32_t> layerProbe(const Plate& P, int k, double rc) {
    const ParticleStore& ps = P.sim.store();
    const double h = P.r.h;
    std::vector<uint32_t> out;
    for (size_t i = 0; i < ps.size(); ++i) {
        if (ps.part[i] != P.targetPart) continue;
        const int layer = (int)std::floor(ps.pos[i].z / h);
        if (layer != k) continue;
        if (std::hypot(ps.pos[i].x, ps.pos[i].y) > rc) continue;
        out.push_back(uint32_t(i));
    }
    return out;
}

double meanVz(const Simulation& sim, const std::vector<uint32_t>& idx) {
    const ParticleStore& ps = sim.store();
    double s = 0;
    for (uint32_t i : idx) s += ps.vel[i].z;
    return idx.empty() ? 0.0 : s / idx.size();
}

// Linear-interpolated first time u(t) crosses thr upward; -1 if never.
double crossing(const std::vector<double>& t, const std::vector<double>& u, double thr, size_t from = 0) {
    for (size_t k = std::max<size_t>(1, from); k < u.size(); ++k)
        if (u[k - 1] < thr && u[k] >= thr) return t[k - 1] + (thr - u[k - 1]) / (u[k] - u[k - 1]) * (t[k] - t[k - 1]);
    return -1;
}

void runHugoniot(const CaseSpec& c, const RunOptions& o, MaterialDB& db, CaseResult& res) {
    const Row& r = c.row;
    const std::string base = dbNameFor(cell(r, "material"));
    if (base.empty()) { res.status = "failed: no built-in material for '" + cell(r, "material") + "'"; return; }
    const double rho = num(r, "rho0_kgm3");
    const std::string mat =
        has(rho) ? variant(db, base, fmt("rho %.0f", rho), [&](Material& m) { m.density = (float)rho; }) : base;
    const double up = findMetric(res.metrics, "up")->exp, v = 2 * up;
    int N = resolvedAcross(c, o);
    if (N % 2 == 0) ++N;
    Plate P;
    P.r = chooseResolution(c.charLength, N, o.exactScale);
    const double h = P.r.h, sc = P.r.scale;
    P.nf = o.exactScale ? N : oddAtLeast(c.charLength / h, 5);
    const int g1 = std::max(2, (int)std::lround(0.2 * P.nf)), g2 = P.nf - 1;
    P.nt = oddAtLeast(g2 + 6, 7);
    P.R = std::max(2.5 * (g2 + 1), 16.0) * h;
    P.bonded = true;
    if (!buildPlate(P, c, o, db, mat, mat, v, res)) return;
    res.notes += fmt("flyer %d layers bonded to target %d (ideal impact plane), gauges at layers %d and %d, plate "
                     "radius %.0f h; ", P.nf, P.nt, g1, g2, P.R / h);
    if (o.dryRun) { res.status = "dry run"; return; }
    const double rc = 0.3 * P.R;
    const auto p1 = layerProbe(P, g1, rc), p2 = layerProbe(P, g2, rc);
    if (p1.empty() || p2.empty()) { res.status = "failed: empty gauge"; return; }
    const Material& M = db[db.find(mat)];
    const double cb = bulkSpeed(M);
    const double tCap = o.timeFactor * (3.0 * (g2 + 1) * h / cb + P.gap / v);
    const double thr = 0.5 * up;
    std::vector<double> tt, u1, u2;
    const auto t0 = Clock::now();
    uint64_t n = 0;
    std::string stop = "stopped at time cap";
    double tArr2 = -1;
    while (P.sim.time() < tCap) {
        P.sim.step();
        ++n;
        tt.push_back(P.sim.time());
        u1.push_back(meanVz(P.sim, p1));
        u2.push_back(meanVz(P.sim, p2));
        if (tArr2 < 0 && u2.back() >= thr) tArr2 = P.sim.time();
        if (tArr2 > 0 && P.sim.time() > 1.2 * tArr2) { stop = "ok"; break; }
    }
    res.wallSeconds = secondsSince(t0);
    res.steps = n;
    res.simTimeUs = P.sim.time() * 1e6 / sc;
    P.sim.computeStats();
    res.energyErrPct = energyClosure(P.sim.stats());
    res.notes += damageSummary(P.sim.stats());
    const double t1 = crossing(tt, u1, thr), t2 = crossing(tt, u2, thr);
    if (t1 < 0 || t2 <= t1) { res.status = "failed: shock did not reach both gauges"; return; }
    res.status = stop;
    const double Us = (g2 - g1) * h / (t2 - t1);
    double upSum = 0;
    int upN = 0;
    for (size_t k = 0; k < tt.size(); ++k)
        if (tt[k] >= t1 + 0.5 * (t2 - t1) && tt[k] <= t2) { upSum += u1[k]; ++upN; }
    setSim(res, "Us", Us);
    setSim(res, "up", upN ? upSum / upN : kNaN);
    res.notes += fmt("model c_bulk %.0f m/s, c_L %.0f m/s, P = rho0 Us up = %.1f GPa (exp %.1f GPa); ", cb,
                     longitudinalSpeed(M), M.density * Us * up * 1e-9,
                     M.density * findMetric(res.metrics, "Us")->exp * up * 1e-9);
    if (!o.historyDir.empty()) {
        History hist;
        hist.cols = {"t_us", "u_gauge1_ms", "u_gauge2_ms"};
        for (size_t k = 0; k < tt.size(); ++k) hist.add({tt[k] * 1e6 / sc, u1[k], u2[k]});
        hist.write(o, c.id);
    }
}

void runSpall(const CaseSpec& c, const RunOptions& o, MaterialDB& db, CaseResult& res) {
    const Row& r = c.row;
    const std::string tBase = dbNameFor(cell(r, "material"));
    const std::string fdesc = cell(r, "flyer_material").empty() ? cell(r, "material") : cell(r, "flyer_material");
    const std::string fBase = dbNameFor(fdesc);
    if (tBase.empty() || fBase.empty()) {
        res.status = "failed: no built-in material for '" + cell(r, "material") + "' / '" + fdesc + "'";
        return;
    }
    const double Tt = num(r, "target_thickness_mm") * 1e-3, Tf = num(r, "flyer_thickness_mm") * 1e-3,
                 v = num(r, "v_ms");
    int N = resolvedAcross(c, o);
    if (N % 2 == 0) ++N;
    Plate P;
    P.r = chooseResolution(Tt, N, o.exactScale);
    const double h = P.r.h, sc = P.r.scale;
    P.nt = o.exactScale ? N : oddAtLeast(Tt / h, 5);
    P.nf = oddAtLeast(Tf * sc / h, 3);
    if (std::fabs(P.nf * h - Tf * sc) > 0.25 * Tf * sc) {
        res.level = P.r.level; res.spacing = h; res.scale = sc; res.across = P.r.across;
        res.status = fmt("failed: flyer under-resolved (%.1f layers needed, %d used); raise --particles-across",
                         Tf * sc / h, P.nf);
        return;
    }
    P.R = std::max(3.0 * P.nt, 6.0 * P.nf) * h;
    if (!buildPlate(P, c, o, db, fBase, tBase, v, res)) return;
    res.notes += fmt("target %d layers, flyer %d layers (%.2f mm at experiment scale), plate radius %.0f h; ", P.nt,
                     P.nf, P.nf * h / sc * 1e3, P.R / h);
    if (o.dryRun) { res.status = "dry run"; return; }
    const auto probe = layerProbe(P, P.nt - 1, 0.25 * P.R);
    if (probe.empty()) { res.status = "failed: empty free-surface probe"; return; }
    const Material& Mt = db[db.find(tBase)];
    const Material& Mf = db[db.find(fBase)];
    const double cb = bulkSpeed(Mt), cl = longitudinalSpeed(Mt);
    const double pulse = 2.0 * P.nf * h / bulkSpeed(Mf);
    const double tCap = o.timeFactor * ((P.nt + 6.0 * P.nf) * h / cb + P.gap / v);
    std::vector<double> tt, u;
    const auto t0 = Clock::now();
    uint64_t n = 0;
    while (P.sim.time() < tCap) {
        P.sim.step();
        ++n;
        tt.push_back(P.sim.time());
        u.push_back(meanVz(P.sim, probe));
    }
    res.wallSeconds = secondsSince(t0);
    res.steps = n;
    res.simTimeUs = P.sim.time() * 1e6 / sc;
    P.sim.computeStats();
    res.energyErrPct = energyClosure(P.sim.stats());
    res.notes += damageSummary(P.sim.stats());
    // Pullback: first peak of the free-surface velocity, then the minimum before the spall signal.
    const double ta = crossing(tt, u, 0.1 * 0.5 * v);
    if (ta < 0) { res.status = "failed: shock never reached the free surface"; return; }
    size_t k0 = 0;
    while (k0 < tt.size() && tt[k0] < ta) ++k0;
    size_t kp = k0;
    for (size_t k = k0; k < tt.size() && tt[k] <= ta + 1.2 * pulse; ++k)
        if (u[k] > u[kp]) kp = k;
    size_t km = kp;
    for (size_t k = kp; k < tt.size() && tt[k] <= tt[kp] + 1.5 * pulse; ++k)
        if (u[k] < u[km]) km = k;
    double after = u[km];
    for (size_t k = km; k < tt.size(); ++k) after = std::max(after, u[k]);
    const double du = u[kp] - u[km];
    const bool signal = after - u[km] > 0.1 * du;
    // Same reduction as the experiment: sigma = 1/2 rho0 c_eff du_pullback. When the reference gives both its
    // spall strength and its pullback, c_eff = 2 sigma / (rho0 du) reproduces the authors' formula (including any
    // elastic-plastic correction); otherwise c_eff comes from the CSV (the speed the authors used), else the
    // model's bulk sound speed.
    double rho0 = num(r, "rho0_kgm3");
    if (!has(rho0)) rho0 = Mt.density;
    const Metric* mSig = findMetric(res.metrics, "spall");
    const Metric* mDu = findMetric(res.metrics, "pullback");
    double c0 = kNaN;
    std::string c0Name;
    if (mSig && mDu && has(mSig->exp) && has(mDu->exp) && mDu->exp > 0) {
        c0 = 2.0 * mSig->exp * 1e9 / (rho0 * mDu->exp);
        c0Name = "c_eff = 2 sigma/(rho0 du) of the reference";
    } else if (has(num(r, "c_eff_ms"))) {
        c0 = num(r, "c_eff_ms");
        c0Name = "c_eff from the CSV";
    } else {
        c0 = cb;
        c0Name = "model bulk sound speed";
    }
    const double sigma = 0.5 * rho0 * c0 * du * 1e-9;
    setSim(res, "spall", sigma);
    setSim(res, "pullback", du);
    // Spall plane: target layer with the most broken bonds (away from the impact face).
    const ParticleStore& ps = P.sim.store();
    std::vector<double> broken(P.nt, 0.0);
    for (size_t i = 0; i < ps.size(); ++i) {
        if (ps.part[i] != P.targetPart || (ps.flags[i] & PF_DEAD)) continue;
        if (std::hypot(ps.pos[i].x, ps.pos[i].y) > 0.5 * P.R) continue;
        const int layer = std::clamp((int)std::floor(ps.pos[i].z / h), 0, P.nt - 1);
        broken[layer] += ps.bCount[i] - ps.intact[i];
    }
    int kb = -1;
    for (int k = 2; k < P.nt - 1; ++k)
        if (broken[k] > 0 && (kb < 0 || broken[k] > broken[kb])) kb = k;
    res.status = signal ? "ok" : "no spall signal (pullback = full release; lower bound)";
    res.notes += fmt("u_fs peak %.0f m/s (impact v %.0f), pullback %.0f m/s, %s; sigma with %s %.0f m/s (model c_L %.0f); ",
                     u[kp], v, du, signal ? "spall signal seen" : "no re-acceleration", c0Name.c_str(), c0, cl);
    if (kb >= 0)
        res.notes += fmt("spall plane %.2f mm from the free surface (flyer %.2f mm); ",
                         (P.nt - kb - 0.5) * h / sc * 1e3, P.nf * h / sc * 1e3);
    else
        res.notes += "no interior bond failure; ";
    if (!o.historyDir.empty()) {
        History hist;
        hist.cols = {"t_us", "u_free_surface_ms"};
        for (size_t k = 0; k < tt.size(); ++k) hist.add({tt[k] * 1e6 / sc, u[k]});
        hist.write(o, c.id);
    }
}

// =====================================================================================
// Full-calibre AP shot against an oblique plate
// =====================================================================================
struct ShotResult {
    bool ok = false, perforated = false, ricochet = false, lineFlag = false;
    double behindFrac = 0;     // projectile mass fraction behind the plate's rear face at the end
    double vr = 0;             // residual velocity along the shot line (intact projectile), m/s
    double massFrac = 0, energy = kNaN, simUs = 0, wall = 0, build = 0;
    uint64_t steps = 0;
    size_t particles = 0;
    std::string status, damage;
};

void runOblique(const CaseSpec& c, const RunOptions& o, MaterialDB& db, CaseResult& res) {
    const Row& r = c.row;
    const double D = num(r, "D_mm") * 1e-3, T = num(r, "plate_thickness_mm") * 1e-3;
    const double theta = num(r, "obliquity_deg");
    const double mass = num(r, "mass_kg");
    const std::string type = lower(cell(r, "projectile_type")), nose = lower(cell(r, "nose")),
                      cap = lower(cell(r, "cap"));
    // Nose: tangent ogive of CRH psi has length D sqrt(psi - 1/4); the solver's nose is a cone of that length.
    double noseLen = 1.2 * D;
    double crh = kNaN;
    if (contains(nose, "ogive")) {
        const size_t p = nose.find_first_of("0123456789");
        if (p != std::string::npos) crh = std::atof(nose.c_str() + p);
        if (has(crh) && crh > 0.25) noseLen = D * std::sqrt(crh - 0.25);
    }
    const bool blunt = contains(nose, "blunt") || type == "fsp";
    if (blunt) noseLen = 0;
    if (contains(nose, "hemisph")) noseLen = 0.5 * D;
    double L = num(r, "L_mm") * 1e-3;
    if (!has(L)) {
        // Solid steel body + cone nose of the given mass: m = rho pi D^2/4 (L - 2/3 nose).
        L = mass / (7850.0 * kPi * 0.25 * D * D) + 2.0 / 3.0 * noseLen;
        res.notes += fmt("L not given: %.0f mm from the mass (solid steel); ", L * 1e3);
    }
    noseLen = std::min(noseLen, 0.6 * L);
    const bool capped = contains(cap, "ap cap") || type == "apc" || type == "apcbc";
    // Ballistic-limit criterion of the reference: Army = the tip gets through (light through the plate);
    // Navy = the projectile passes through; otherwise a 30%-of-mass compromise.
    const std::string idl = lower(c.id), notesL = lower(c.notes);
    const bool army = (idl.size() > 2 && idl.compare(idl.size() - 2, 2, "-a") == 0) || contains(notesL, "army limit") ||
                      contains(notesL, "army ballistic") || contains(notesL, "army criterion");
    const bool navy = !army && ((idl.size() > 2 && idl.compare(idl.size() - 2, 2, "-n") == 0) ||
                                contains(notesL, "navy limit") || contains(notesL, "navy ballistic") ||
                                contains(notesL, "navy criterion") || contains(c.source, "NPG"));
    const double needBehind = army ? 0.02 : (navy ? 0.5 : 0.3);
    res.notes += army ? "Army criterion (tip through); " : (navy ? "Navy criterion (>= 50% of the shot through); "
                                                                : "criterion: >= 30% of the shot through; ");
    std::string plateMat = dbNameFor(cell(r, "plate_material").empty() ? "RHA" : cell(r, "plate_material"));
    if (plateMat.empty()) plateMat = "RHA Steel";
    const double bhn = num(r, "plate_BHN");
    if (o.hardnessScaling && has(bhn) && bhn > 0 && plateMat == "RHA Steel") {
        const double f = bhn / 300.0;
        plateMat = variant(db, "RHA Steel", fmt("BHN %.0f", bhn), [&](Material& m) {
            m.yieldA = float(m.yieldA * f);
            m.hardenB = float(m.hardenB * f);
        });
    }
    const int N = resolvedAcross(c, o);
    const Resolution rs = chooseResolution(D, N, o.exactScale);
    const double sc = rs.scale, h = rs.h;
    const double cth = std::cos(theta * kPi / 180.0);
    const double W = std::max(5.0 * D, 3.0 * T);
    const double Hh = std::min(W / std::max(0.2, cth), 3.0 * W);
    const double los = T / std::max(0.2, cth);
    res.notes += fmt("plate %.0f x %.0f x %.0f mm %s, edges clamped, LOS %.0f mm; projectile %s, nose %.0f mm%s; ",
                     W * 1e3, Hh * 1e3, T * 1e3, plateMat.c_str(), los * 1e3,
                     blunt ? "flat cylinder" : "body + cone nose", noseLen * 1e3, capped ? " with AP cap" : "");

    auto shoot = [&](double v) {
        ShotResult out;
        Scene s = baseScene(c.id);
        Part p;
        p.name = "Plate";
        p.shape = ShapeKind::Box;
        p.material = plateMat;
        // Exact thickness: the lattice quantises it to whole layers, and the per-part mass correction then
        // restores the true areal density (what a ballistic limit depends on).
        p.size = {float(W * sc), float(Hh * sc), float(T * sc)};
        p.rotationDeg = {float(theta), 0, 0};
        p.anchor = AnchorKind::Edges;
        p.sleepUntilHit = true;
        s.parts.push_back(p);
        s.hasProjectile = true;
        ProjectileDef& d = s.projectile;
        d.name = c.id;
        d.kind = blunt ? ProjectileKind::Cylinder : ProjectileKind::APCBC;
        d.material = "High-Hardness Steel"; // hardened AP steel (Rc 50-60)
        d.secondaryMaterial = "RHA Steel";  // AP cap
        d.diameter = float(D * sc);
        d.length = float(L * sc);
        d.noseLength = float(noseLen * sc);
        d.capLength = capped ? float(0.4 * noseLen * sc) : 0.f;
        d.velocity = float(v);
        d.referenceMass = has(mass) ? float(mass * sc * sc * sc) : 0.f;
        Simulation sim;
        CaseResult tmp;
        if (!buildSim(sim, s, db, baseSettings(rs.level, o), tmp, rs)) { out.status = tmp.status; return out; }
        out.particles = tmp.particles;
        out.build = tmp.buildSeconds;
        if (!sim.shot().hit) { out.status = "failed: projectile misses the plate"; return out; }
        if (o.dryRun) { out.ok = true; out.status = "dry run"; return out; }
        const double Ls = L * sc, losS = los * sc;
        const double tCap = o.timeFactor * 8.0 * (losS + Ls) / v;
        // Perforation is judged against the plate: the projectile has perforated when needBehind of its mass
        // (Army 2%, Navy 50%, else 30%) is behind the rear face (signed distance along the plate normal) and moving away from it. The core's
        // own stats().perforated (armour columns along the shot line, latched) is recorded as a cross-check;
        // before the column change it fired whenever a ricochet slid past the plate's furthest point.
        const Vec3 nrm = normalize(partRotation(p) * Vec3(0, 0, 1));
        const double halfT = 0.5 * p.size.z;
        double m0 = 0;
        {
            const ParticleStore& ps = sim.store();
            for (size_t i = 0; i < ps.size(); ++i)
                if (ps.flags[i] & PF_PROJECTILE) m0 += ps.mass[i];
        }
        struct Split { double behind = 0, front = 0, total = 0; Vec3 pBehind{0, 0, 0}, pAll{0, 0, 0}; bool anyInFront = false; };
        auto split = [&]() {
            const ParticleStore& ps = sim.store();
            Split sp;
            for (size_t i = 0; i < ps.size(); ++i) {
                if (!(ps.flags[i] & PF_PROJECTILE) || (ps.flags[i] & PF_DEAD)) continue;
                const double m = ps.mass[i];
                const double dn = dot(ps.pos[i], nrm);
                sp.total += m;
                sp.pAll += ps.vel[i] * float(m);
                if (dn > halfT + h) { sp.behind += m; sp.pBehind += ps.vel[i] * float(m); }
                if (dn < -halfT - h) sp.front += m;
            }
            return sp;
        };
        double tPerf = -1;
        int slow = 0;
        const auto t0 = Clock::now();
        uint64_t n = 0;
        out.status = "stopped at time cap";
        for (;;) {
            sim.step();
            ++n;
            if (n % 10 && sim.time() < tCap) continue;
            sim.computeStats();
            const SimStats& st = sim.stats();
            out.lineFlag = out.lineFlag || st.perforated;
            const Split sp = split();
            const bool through = (sp.behind > needBehind * m0 && dot(sp.pBehind, nrm) > 0) || (army && st.perforated);
            if (through && tPerf < 0) tPerf = sim.time();
            if (tPerf >= 0 && sim.time() > tPerf + 1.5 * Ls / v) { out.status = "ok"; break; }
            const double speed = sp.total > 0 ? length(sp.pAll) / sp.total : 0.0;
            const bool late = sim.time() > 0.5 * (losS + Ls) / v;
            // stopped in the plate, or ricocheted: everything left is in front of the plate moving away
            const bool away = sp.front > 0.95 * sp.total && dot(sp.pAll, nrm) < 0;
            if (tPerf < 0 && late && (speed < 0.02 * v || away)) {
                if (++slow >= 5) { out.status = "ok"; out.ricochet = away; break; }
            } else slow = 0;
            if (sim.time() >= tCap) break;
        }
        sim.computeStats();
        const SimStats& st = sim.stats();
        const Split sp = split();
        out.ok = true;
        out.behindFrac = m0 > 0 ? sp.behind / m0 : 0.0;
        out.perforated = (sp.behind > needBehind * m0 && dot(sp.pBehind, nrm) > 0) || (army && out.lineFlag);
        out.vr = out.perforated && sp.behind > 0 ? length(sp.pBehind) / sp.behind : 0.0;
        out.massFrac = st.projectileMassFraction;
        out.energy = energyClosure(st);
        out.simUs = sim.time() * 1e6 / sc;
        out.steps = n;
        out.wall = secondsSince(t0);
        out.damage = damageSummary(st);
        return out;
    };
    auto account = [&](const ShotResult& s, double v) {
        res.particles = s.particles;
        res.steps += s.steps;
        res.wallSeconds += s.wall;
        res.buildSeconds += s.build;
        res.simTimeUs = std::max(res.simTimeUs, s.simUs);
        if (has(s.energy) && (!has(res.energyErrPct) || std::fabs(s.energy) > std::fabs(res.energyErrPct)))
            res.energyErrPct = s.energy; // worst run
        res.notes += fmt("%.0f m/s -> %s (Vr %.0f m/s, %.0f%% of the shot behind the plate, intact %.0f%%, energy "
                         "%+.1f%%%s); ", v, s.perforated ? "perforated" : (s.ricochet ? "ricochet" : "stopped"), s.vr,
                         100.0 * s.behindFrac, 100.0 * s.massFrac, s.energy,
                         s.lineFlag == s.perforated ? ", core stats().perforated agrees"
                                                    : (s.lineFlag ? ", core stats().perforated says perforated"
                                                                  : ", core stats().perforated says not perforated"));
        if (!o.quiet) {
            std::printf("    [%s] %.0f m/s -> %s, Vr %.0f m/s, %.0f%% behind plate%s, %.0f s\n", c.id.c_str(), v,
                        s.perforated ? "perforated" : (s.ricochet ? "ricochet" : "not perforated"), s.vr,
                        100.0 * s.behindFrac, s.lineFlag ? ", core flag: perforated" : ", core flag: not perforated",
                        s.wall);
            std::fflush(stdout);
        }
    };
    res.level = rs.level; res.spacing = h; res.scale = sc; res.across = rs.across;
    if (Metric* m = findMetric(res.metrics, "V50")) {
        // Ballistic limit by bisection on [0.6, 1.4] x V50_exp (4 shots: +-5% resolution).
        double lo = 0.6 * m->exp, hi = 1.4 * m->exp;
        bool anyPerf = false, anyStop = false;
        const int shots = o.dryRun ? 1 : 4;
        for (int k = 0; k < shots; ++k) {
            const double v = 0.5 * (lo + hi);
            const ShotResult s = shoot(v);
            if (!s.ok) { res.status = s.status; return; }
            if (o.dryRun) { res.particles = s.particles; res.status = "dry run"; return; }
            account(s, v);
            (s.perforated ? hi : lo) = v;
            anyPerf |= s.perforated;
            anyStop |= !s.perforated;
        }
        m->sim = 0.5 * (lo + hi);
        res.status = anyPerf && anyStop ? "ok" : (anyPerf ? "ok (V50 below the bracket)" : "ok (V50 above the bracket)");
        res.notes += fmt("V50 bracket [%.0f, %.0f] m/s; ", lo, hi);
    } else {
        const double v = num(r, "v_ms");
        const ShotResult s = shoot(v);
        if (!s.ok) { res.status = s.status; return; }
        if (o.dryRun) { res.particles = s.particles; res.status = "dry run"; return; }
        account(s, v);
        res.notes += s.damage;
        setSim(res, "perforated", s.perforated ? 1.0 : 0.0);
        if (Metric* q = findMetric(res.metrics, "Vr")) q->sim = s.vr;
        res.status = s.status;
    }
}

} // namespace

CaseResult runCase(const CaseSpec& c, const RunOptions& o, MaterialDB& db) {
    CaseResult res;
    res.metrics = c.refs;
    try {
        switch (c.cat) {
        case Category::LongRod:
        case Category::Ceramic: runLongRod(c, o, db, res); break;
        case Category::Taylor: runTaylor(c, o, db, res); break;
        case Category::Hugoniot: runHugoniot(c, o, db, res); break;
        case Category::Spall: runSpall(c, o, db, res); break;
        case Category::Concrete: runConcrete(c, o, db, res); break;
        case Category::Oblique: runOblique(c, o, db, res); break;
        default: res.status = "failed: unknown category"; break;
        }
    } catch (const std::exception& e) {
        res.status = std::string("failed: exception: ") + e.what();
    }
    return res;
}

} // namespace val
