// ArmorValidate: runs ArmorSim's solver against published experiments and reports the
// signed error of each case, per-category statistics, and runtimes.
//
//   ArmorValidate --list
//   ArmorValidate --quick --threads 4                 (every case at its quick resolution)
//   ArmorValidate --case taylor,longrod --quick
//   ArmorValidate --case HS-LD10 --particles-across 10
//   ArmorValidate --fine --case hugoniot
//
// Reference data: assets/validation/*.csv (see VALIDATION.md). Output: validation_results/.
#include "Cases.h"
#include "Simulation.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <map>
#include <sstream>

using namespace val;

namespace {

struct Args {
    RunOptions run;
    std::string dataDir = "assets/validation";
    std::string outDir = "validation_results";
    std::string label;
    std::vector<std::string> select;
    bool core = false;
    std::vector<std::string> matOverrides; // "Material name:key=value,key=value" (material-editor keys and units)
    std::vector<std::string> compareA, compareB;
    std::string labelA = "base", labelB = "new";
    bool list = false;
    bool help = false;
    std::string commandLine;
};

void usage() {
    std::printf(
        "ArmorValidate: ArmorSim vs published experiments\n\n"
        "  --list                     list the cases (and data warnings) and exit\n"
        "  --case <a,b,...>           case ids, categories (taylor, longrod, hugoniot, spall, concrete,\n"
        "                             ceramic, oblique) or id substrings; default all\n"
        "  --core                     only the representative subset in <data>/core_cases.txt\n"
        "  --advanced / --legacy      SimSettings::advancedMaterials on / off (default: the core default)\n"
        "  --quick                    per-case quick resolution (default; ~6 particles across a rod)\n"
        "  --fine                     per-case fine resolution (~2x quick, ~16x the cost)\n"
        "  --particles-across N       override: N particles across the case's characteristic length\n"
        "                             (rod diameter; Hugoniot flyer / spall target thickness)\n"
        "  --threads N                OpenMP threads (default 4)\n"
        "  --no-scale                 run the true experiment size at the nearest precision level\n"
        "                             (default: replica-scale by <= 1.41x so N is exact)\n"
        "  --target-radius-d R        semi-infinite targets: radius in rod diameters (default 5)\n"
        "  --hardness-scaling         scale RHA JC A, B by (target BHN / 300)\n"
        "  --anvil rigid|elastic      Taylor anvil: fixed particles (default) or a thick hard-steel block\n"
        "  --mat \"Name:key=v,...\"     override built-in material fields before the run (sensitivity\n"
        "                             studies); keys and units as in the material editor, e.g.\n"
        "                             --mat \"Copper (OFHC):failStrain=5,A=120\"  (repeatable)\n"
        "  --time-factor F            multiply the end-time caps (default 1)\n"
        "  --dry-run                  build each scene and report particle counts only\n"
        "  --data DIR                 reference data folder (default assets/validation)\n"
        "  --out DIR                  output folder (default validation_results)\n"
        "  --label TEXT               appended to the output file names\n"
        "  --quiet                    no progress lines while a case runs\n"
        "  --compare A.csv[,..] B.csv[,..]  side-by-side report of two result sets (no simulation);\n"
        "                             --label-a / --label-b name the columns (default base / new)\n");
}

bool parseArgs(int argc, char** argv, Args& a) {
    for (int i = 0; i < argc; ++i) a.commandLine += (i ? " " : "") + std::string(argv[i]);
    for (int i = 1; i < argc; ++i) {
        const std::string k = argv[i];
        auto next = [&]() -> std::string { return i + 1 < argc ? argv[++i] : ""; };
        if (k == "--list") a.list = true;
        else if (k == "--help" || k == "-h") a.help = true;
        else if (k == "--case" || k == "--cases") {
            std::stringstream ss(next());
            std::string t;
            while (std::getline(ss, t, ',')) if (!trim(t).empty()) a.select.push_back(trim(t));
        }
        else if (k == "--quick") a.run.fine = false;
        else if (k == "--fine") a.run.fine = true;
        else if (k == "--particles-across") a.run.particlesAcross = std::atoi(next().c_str());
        else if (k == "--threads") a.run.threads = std::atoi(next().c_str());
        else if (k == "--no-scale") a.run.exactScale = false;
        else if (k == "--target-radius-d") a.run.targetRadiusD = std::atof(next().c_str());
        else if (k == "--hardness-scaling") a.run.hardnessScaling = true;
        else if (k == "--time-factor") a.run.timeFactor = std::atof(next().c_str());
        else if (k == "--dry-run") a.run.dryRun = true;
        else if (k == "--data") a.dataDir = next();
        else if (k == "--out") a.outDir = next();
        else if (k == "--label") a.label = next();
        else if (k == "--quiet") a.run.quiet = true;
        else if (k == "--core") a.core = true;
        else if (k == "--anvil") a.run.anvil = next();
        else if (k == "--mat") a.matOverrides.push_back(next());
        else if (k == "--advanced") a.run.advanced = 1;
        else if (k == "--legacy") a.run.advanced = 0;
        else if (k == "--label-a") a.labelA = next();
        else if (k == "--label-b") a.labelB = next();
        else if (k == "--compare") {
            auto split = [](const std::string& x) {
                std::vector<std::string> v;
                std::stringstream ss(x);
                std::string t;
                while (std::getline(ss, t, ',')) if (!trim(t).empty()) v.push_back(trim(t));
                return v;
            };
            a.compareA = split(next());
            a.compareB = split(next());
        }
        else { std::printf("Unknown option %s\n\n", k.c_str()); return false; }
    }
    return true;
}

bool selected(const CaseSpec& c, const std::vector<std::string>& sel) {
    if (sel.empty()) return true;
    for (const std::string& s : sel) {
        if (lower(s) == "all") return true;
        if (s == c.id) return true;
        Category cat;
        if (parseCategory(s, cat) && cat == c.cat) return true;
        if (contains(c.id, s)) return true;
    }
    return false;
}

std::string fmtNum(double v, int prec = 1) {
    if (!has(v)) return "-";
    char b[64];
    std::snprintf(b, sizeof b, "%.*f", prec, v);
    return b;
}

std::string fmtErr(double e) {
    if (!has(e)) return "-";
    char b[64];
    std::snprintf(b, sizeof b, "%+.1f", e);
    return b;
}

std::string fmtTime(double s) {
    char b[64];
    if (s < 120) std::snprintf(b, sizeof b, "%.0f s", s);
    else if (s < 7200) std::snprintf(b, sizeof b, "%.1f min", s / 60);
    else std::snprintf(b, sizeof b, "%.2f h", s / 3600);
    return b;
}

int precisionFor(const std::string& unit) {
    if (unit == "GPa") return 2;
    if (unit == "m/s") return 0;
    if (unit.empty()) return 3;
    return 1;
}

const Metric* headline(const CaseSpec& c, const CaseResult& r) {
    for (const Metric& m : r.metrics) if (m.primary) return &m;
    for (const Metric& m : r.metrics) if (has(m.exp) && m.name != "P_Tate") return &m;
    (void)c;
    return r.metrics.empty() ? nullptr : &r.metrics[0];
}

bool usable(const CaseResult& r) {
    return r.status.rfind("failed", 0) != 0 && r.status != "dry run" && r.status != "not run";
}

struct Stats {
    int n = 0;
    double mean = 0, rms = 0, meanAbs = 0, minE = 1e30, maxE = -1e30;
};

Stats stats(const std::vector<double>& e) {
    Stats s;
    for (double x : e) {
        if (!has(x)) continue;
        ++s.n; s.mean += x; s.rms += x * x; s.meanAbs += std::fabs(x);
        s.minE = std::min(s.minE, x); s.maxE = std::max(s.maxE, x);
    }
    if (s.n) { s.mean /= s.n; s.rms = std::sqrt(s.rms / s.n); s.meanAbs /= s.n; }
    return s;
}

// Least-squares slope of y on x.
bool slope(const std::vector<double>& x, const std::vector<double>& y, double& b, double& a) {
    double sx = 0, sy = 0, sxx = 0, sxy = 0;
    int n = 0;
    for (size_t i = 0; i < x.size(); ++i) {
        if (!has(x[i]) || !has(y[i])) continue;
        sx += x[i]; sy += y[i]; sxx += x[i] * x[i]; sxy += x[i] * y[i]; ++n;
    }
    const double d = n * sxx - sx * sx;
    if (n < 3 || std::fabs(d) < 1e-12) return false;
    b = (n * sxy - sx * sy) / d;
    a = (sy - b * sx) / n;
    return true;
}

std::string stampNow() {
    std::time_t t = std::time(nullptr);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    char b[32];
    std::strftime(b, sizeof b, "%Y%m%d-%H%M%S", &tm);
    return b;
}

std::string humanNow() {
    std::time_t t = std::time(nullptr);
    std::tm tm{};
#ifdef _WIN32
    localtime_s(&tm, &t);
#else
    localtime_r(&t, &tm);
#endif
    char b[64];
    std::strftime(b, sizeof b, "%Y-%m-%d %H:%M", &tm);
    return b;
}

struct Done {
    const CaseSpec* spec;
    CaseResult res;
};

void writeCsv(const std::string& path, const std::string& runName, const std::vector<Done>& done, int /*unused*/) {
    std::ofstream f(path);
    f << "run,case_id,category,metric,unit,exp,sim,err_pct,primary,data_type,N_across,level,spacing_mm,scale,"
         "particles,steps,sim_time_us,wall_s,energy_err_pct,advanced,status,source,title,notes\n";
    for (const Done& d : done)
        for (const Metric& m : d.res.metrics) {
            f << runName << "," << csvEscape(d.spec->id) << "," << categoryName(d.spec->cat) << "," << m.name << ","
              << m.unit << "," << (has(m.exp) ? fmtNum(m.exp, 4) : "") << "," << (has(m.sim) ? fmtNum(m.sim, 4) : "")
              << "," << (has(m.errPct()) ? fmtNum(m.errPct(), 2) : "") << "," << (m.primary ? 1 : 0) << ","
              << d.spec->dataType << "," << fmtNum(d.res.across, 2) << "," << d.res.level << ","
              << fmtNum(d.res.spacing * 1e3, 4) << "," << fmtNum(d.res.scale, 4) << "," << d.res.particles << ","
              << d.res.steps << "," << fmtNum(d.res.simTimeUs, 2) << "," << fmtNum(d.res.wallSeconds + d.res.buildSeconds, 1)
              << "," << (has(d.res.energyErrPct) ? fmtNum(d.res.energyErrPct, 2) : "") << "," << (d.res.advanced ? 1 : 0)
              << "," << csvEscape(d.res.status) << "," << csvEscape(d.spec->source) << "," << csvEscape(d.spec->title)
              << "," << csvEscape(d.res.notes) << "\n";
        }
}

void writeMarkdown(const std::string& path, const Args& a, const std::string& runName, const std::vector<Done>& done,
                   double totalWall, bool finished) {
    std::ofstream f(path);
    f << "# ArmorSim validation run " << runName << "\n\n";
    f << "- Date: " << humanNow() << (finished ? "" : " (in progress: partial results)") << "\n";
    f << "- Command: `" << a.commandLine << "`\n";
    f << "- Resolution: "
      << (a.run.particlesAcross > 0 ? "N = " + std::to_string(a.run.particlesAcross) + " particles across"
                                    : std::string(a.run.fine ? "fine" : "quick") + " (per-case default)")
      << ", " << (a.run.exactScale ? "replica-scaled to exact N" : "true size, nearest level") << ", threads "
      << a.run.threads << ", material models "
      << (done.empty() ? "?" : (done.front().res.advanced ? "advanced (SimSettings::advancedMaterials = true)"
                                                          : "legacy (SimSettings::advancedMaterials = false)"))
      << "\n";
    for (const std::string& ov : a.matOverrides) f << "- Material override: `" << ov << "`\n";
    f << "- Cases run: " << done.size() << ", total wall time " << fmtTime(totalWall) << "\n\n";
    f << "Error = (simulation - experiment) / experiment. Statistics use the headline metric of cases that ran "
         "(perforations count, as lower bounds); `fit` reference rows are reported but excluded from the headline "
         "statistics. Energy % = (kinetic + elastic + heat + cold work + escaped) / initial kinetic energy - 1: "
         "values beyond about +-10% mean the run created or lost energy and its result is suspect.\n\n";

    // ---- summary per category and metric ----
    f << "## Summary\n\n| Category | Metric | n | mean error % | RMS error % | mean abs % | min % | max % | "
         "n energy-valid | mean % valid | RMS % valid |\n|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n";
    for (int ci = 0; ci < (int)Category::Count; ++ci) {
        std::map<std::string, std::vector<double>> byMetric, byMetricValid;
        std::vector<std::string> order;
        for (const Done& d : done) {
            if ((int)d.spec->cat != ci || !usable(d.res)) continue;
            for (const Metric& m : d.res.metrics) {
                const bool head = m.primary;
                const bool sec = !m.primary && d.spec->dataType != "fit";
                if (!head && !sec) continue;
                const std::string key = m.name + (head ? "" : " (secondary)");
                if (!byMetric.count(key)) order.push_back(key);
                byMetric[key].push_back(m.errPct());
                if (has(d.res.energyErrPct) && std::fabs(d.res.energyErrPct) <= 10.0) byMetricValid[key].push_back(m.errPct());
            }
        }
        {
            int nOut = 0, agree = 0;
            for (const Done& d : done) {
                if ((int)d.spec->cat != ci || !usable(d.res)) continue;
                for (const Metric& m : d.res.metrics)
                    if (m.isOutcome() && has(m.exp) && has(m.sim) && d.spec->dataType != "fit") { ++nOut; agree += m.agrees(); }
            }
            if (nOut)
                f << "| " << categoryTitle((Category)ci) << " | outcome agreement | " << nOut << " | " << agree << " of "
                  << nOut << " agree | | | | | | | |\n";
        }
        for (const std::string& k : order) {
            const Stats s = stats(byMetric[k]), sv = stats(byMetricValid[k]);
            if (!s.n) continue;
            f << "| " << categoryTitle((Category)ci) << " | " << k << " | " << s.n << " | " << fmtErr(s.mean) << " | "
              << fmtNum(s.rms) << " | " << fmtNum(s.meanAbs) << " | " << fmtErr(s.minE) << " | " << fmtErr(s.maxE)
              << " | " << sv.n << " | " << (sv.n ? fmtErr(sv.mean) : "-") << " | " << (sv.n ? fmtNum(sv.rms) : "-")
              << " |\n";
        }
    }

    // ---- long-rod trends ----
    {
        std::vector<double> v, ld, e;
        for (const Done& d : done)
            if (d.spec->cat == Category::LongRod && usable(d.res) && d.spec->dataType != "fit") {
                const Metric* m = headline(*d.spec, d.res);
                if (!m) continue;
                v.push_back(d.spec->sortKey * 1e-3);
                ld.push_back(d.spec->ld);
                e.push_back(m->errPct());
            }
        double b, a0;
        if (v.size() >= 3) {
            f << "\n### Long-rod error trends (least squares)\n\n";
            if (slope(v, e, b, a0)) f << "- vs impact velocity: " << fmtErr(b) << " % per km/s\n";
            if (slope(ld, e, b, a0)) f << "- vs L/D: " << fmtErr(b) << " % per unit L/D\n";
        }
    }

    // ---- per-case tables ----
    for (int ci = 0; ci < (int)Category::Count; ++ci) {
        bool any = false;
        for (const Done& d : done) any = any || (int)d.spec->cat == ci;
        if (!any) continue;
        f << "\n## " << categoryTitle((Category)ci) << "\n\n";
        f << "| Case | Data | Metric | Experiment | Simulation | Error % | Other metrics | N | Particles | Energy % | "
             "Runtime | Status |\n|---|---|---|---:|---:|---:|---|---:|---:|---:|---:|---|\n";
        for (const Done& d : done) {
            if ((int)d.spec->cat != ci) continue;
            const Metric* m = headline(*d.spec, d.res);
            std::string other;
            for (const Metric& o : d.res.metrics) {
                if (&o == m) continue;
                if (!other.empty()) other += "; ";
                other += o.name + " " + fmtNum(o.exp, precisionFor(o.unit)) + " / " +
                         fmtNum(o.sim, precisionFor(o.unit)) + " (" + fmtErr(o.errPct()) + "%)";
            }
            f << "| " << d.spec->id << " | " << d.spec->dataType << " | " << (m ? m->name + " (" + m->unit + ")" : "-")
              << " | " << (m ? fmtNum(m->exp, precisionFor(m->unit)) : "-") << " | "
              << (m ? fmtNum(m->sim, precisionFor(m->unit)) : "-") << " | " << (m ? fmtErr(m->errPct()) : "-") << " | "
              << other << " | " << fmtNum(d.res.across, 1) << " | " << d.res.particles << " | "
              << fmtErr(d.res.energyErrPct) << " | " << fmtTime(d.res.wallSeconds + d.res.buildSeconds) << " | "
              << d.res.status << " |\n";
        }
    }

    // ---- details ----
    f << "\n## Case details\n\n";
    for (const Done& d : done) {
        f << "- **" << d.spec->id << "** (" << d.spec->source << "): " << d.spec->title << ". Level " << d.res.level
          << ", spacing " << fmtNum(d.res.spacing * 1e3, 3) << " mm at scale " << fmtNum(d.res.scale, 3) << " ("
          << fmtNum(d.res.across, 1) << " across the " << d.spec->charName << "), " << d.res.steps << " steps, "
          << fmtNum(d.res.simTimeUs, 1) << " us simulated, energy closure "
          << (has(d.res.energyErrPct) ? fmtErr(d.res.energyErrPct) + "%" : "-") << ". " << d.res.notes << "\n";
    }
}

// ---- --compare: side-by-side of two sets of result CSVs ----
struct CmpRow {
    std::string cat, metric, unit, exp, sim, err, status, dataType, wall, energy;
    bool primary = false;
};

bool loadResults(const std::vector<std::string>& files, std::map<std::string, std::map<std::string, CmpRow>>& out,
                 std::vector<std::string>& order) {
    for (const std::string& path : files) {
        std::vector<Row> rows;
        std::string err;
        if (!readCsv(path, rows, &err)) { std::printf("%s\n", err.c_str()); return false; }
        for (const Row& r : rows) {
            const std::string id = cell(r, "case_id");
            if (!out.count(id)) order.push_back(id);
            CmpRow c;
            c.cat = cell(r, "category"); c.metric = cell(r, "metric"); c.unit = cell(r, "unit");
            c.exp = cell(r, "exp"); c.sim = cell(r, "sim"); c.err = cell(r, "err_pct");
            c.status = cell(r, "status"); c.dataType = cell(r, "data_type"); c.wall = cell(r, "wall_s");
            c.energy = cell(r, "energy_err_pct");
            c.primary = cell(r, "primary") == "1";
            out[id][c.metric] = c; // later files win
        }
    }
    return true;
}

int compareRuns(const Args& a) {
    std::map<std::string, std::map<std::string, CmpRow>> A, B;
    std::vector<std::string> orderA, orderB;
    if (!loadResults(a.compareA, A, orderA) || !loadResults(a.compareB, B, orderB)) return 1;
    std::error_code ec;
    std::filesystem::create_directories(a.outDir, ec);
    const std::string path = a.outDir + "/compare-" + stampNow() + "-" + a.labelA + "-vs-" + a.labelB + ".md";
    std::ofstream f(path);
    const std::string la = a.labelA, lb = a.labelB;
    f << "# ArmorSim validation: " << la << " vs " << lb << "\n\n";
    f << "- " << la << ": ";
    for (const auto& x : a.compareA) f << "`" << x << "` ";
    f << "\n- " << lb << ": ";
    for (const auto& x : a.compareB) f << "`" << x << "` ";
    f << "\n\nError = (simulation - experiment) / experiment. The bold row of each case is its headline metric; "
         "statistics use headline metrics of cases present and usable in both sets (fit-derived references "
         "excluded).\n\n";
    auto num_ = [](const std::string& s) { return s.empty() ? kNaN : std::atof(s.c_str()); };
    auto usableS = [](const std::string& st) { return st.rfind("failed", 0) != 0 && st != "dry run" && !st.empty(); };
    auto head = [](const std::map<std::string, CmpRow>& m) -> const CmpRow* {
        for (const auto& kv : m) if (kv.second.primary) return &kv.second;
        return m.empty() ? nullptr : &m.begin()->second;
    };
    f << "## Summary by category\n\n\"valid\" = runs whose energy closure is within +-10% (the others created or "
         "lost energy).\n\n| Category | Metric | n | mean err % " << la << " | mean err % " << lb << " | RMS % " << la
      << " | RMS % " << lb << " | n valid " << la << " | RMS % valid " << la << " | n valid " << lb << " | RMS % valid "
      << lb << " |\n|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n";
    std::printf("\n%-10s %-8s %4s %14s %14s %12s %12s\n", "category", "metric", "n", ("mean " + la).c_str(),
                ("mean " + lb).c_str(), ("RMS " + la).c_str(), ("RMS " + lb).c_str());
    for (int ci = 0; ci < (int)Category::Count; ++ci) {
        const std::string cat = categoryName((Category)ci);
        std::vector<double> ea, eb, va, vb;
        std::string metric;
        auto valid = [&](const CmpRow* r) { const double e = num_(r->energy); return has(e) && std::fabs(e) <= 10.0; };
        for (const std::string& id : orderA) {
            if (!B.count(id)) continue;
            const CmpRow* ra = head(A[id]);
            const CmpRow* rb = head(B[id]);
            if (!ra || !rb || ra->cat != cat || ra->dataType == "fit") continue;
            if (!usableS(ra->status) || !usableS(rb->status)) continue;
            ea.push_back(num_(ra->err));
            eb.push_back(num_(rb->err));
            if (valid(ra)) va.push_back(num_(ra->err));
            if (valid(rb)) vb.push_back(num_(rb->err));
            metric = ra->metric;
        }
        // outcome (bool) metrics: agreement counts
        int nOut = 0, agA = 0, agB = 0;
        for (const std::string& id : orderA) {
            if (!B.count(id)) continue;
            for (const auto& kv : A[id]) {
                const CmpRow& ra = kv.second;
                if (ra.cat != cat || ra.unit != "bool" || ra.dataType == "fit" || ra.exp.empty()) continue;
                auto it = B[id].find(kv.first);
                if (it == B[id].end() || ra.sim.empty() || it->second.sim.empty()) continue;
                ++nOut;
                agA += (num_(ra.sim) > 0.5) == (num_(ra.exp) > 0.5);
                agB += (num_(it->second.sim) > 0.5) == (num_(ra.exp) > 0.5);
            }
        }
        if (nOut) {
            f << "| " << categoryTitle((Category)ci) << " | outcome agreement | " << nOut << " | " << agA << " of " << nOut
              << " | " << agB << " of " << nOut << " | | | | | | |\n";
            std::printf("%-10s %-8s %4d %14s %14s\n", cat.c_str(), "outcome", nOut,
                        (std::to_string(agA) + "/" + std::to_string(nOut)).c_str(),
                        (std::to_string(agB) + "/" + std::to_string(nOut)).c_str());
        }
        const Stats sa = stats(ea), sb = stats(eb), sva = stats(va), svb = stats(vb);
        if (!sa.n) continue;
        f << "| " << categoryTitle((Category)ci) << " | " << metric << " | " << sa.n << " | " << fmtErr(sa.mean) << " | "
          << fmtErr(sb.mean) << " | " << fmtNum(sa.rms) << " | " << fmtNum(sb.rms) << " | " << sva.n << " | "
          << (sva.n ? fmtNum(sva.rms) : "-") << " | " << svb.n << " | " << (svb.n ? fmtNum(svb.rms) : "-") << " |\n";
        std::printf("%-10s %-8s %4d %14s %14s %12s %12s\n", cat.c_str(), metric.c_str(), sa.n, fmtErr(sa.mean).c_str(),
                    fmtErr(sb.mean).c_str(), fmtNum(sa.rms).c_str(), fmtNum(sb.rms).c_str());
    }
    f << "\n## Cases\n\n| Case | Category | Metric | Experiment | " << la << " | " << lb << " | Error % " << la
      << " | Error % " << lb << " | Energy % " << la << " | Energy % " << lb << " | Runtime " << la << " | Runtime "
      << lb << " | Status " << lb << " |\n|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|\n";
    for (const std::string& id : orderA) {
        if (!B.count(id)) continue;
        const CmpRow* ha = head(A[id]);
        for (const auto& kv : A[id]) {
            const CmpRow& ra = kv.second;
            auto it = B[id].find(kv.first);
            if (it == B[id].end()) continue;
            const CmpRow& rb = it->second;
            const bool hd = &ra == ha;
            f << "| " << (hd ? "**" + id + "**" : id) << " | " << ra.cat << " | " << ra.metric
              << (ra.unit.empty() ? "" : " (" + ra.unit + ")") << " | " << ra.exp << " | " << ra.sim << " | " << rb.sim
              << " | " << fmtErr(num_(ra.err)) << " | " << fmtErr(num_(rb.err)) << " | "
              << (hd ? fmtErr(num_(ra.energy)) : "") << " | " << (hd ? fmtErr(num_(rb.energy)) : "") << " | "
              << (hd ? fmtTime(num_(ra.wall)) : "") << " | " << (hd ? fmtTime(num_(rb.wall)) : "") << " | "
              << (hd ? rb.status : "") << " |\n";
        }
    }
    std::printf("\nWrote %s\n", path.c_str());
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    Args a;
    if (!parseArgs(argc, argv, a) || a.help) { usage(); return a.help ? 0 : 1; }

    if (!a.compareA.empty() || !a.compareB.empty()) return compareRuns(a);

    std::vector<std::string> warnings;
    std::vector<CaseSpec> cases = loadCases(a.dataDir, warnings);
    std::vector<std::string> core;
    if (a.core) {
        std::ifstream f(a.dataDir + "/core_cases.txt");
        if (!f) { std::printf("--core: cannot open %s/core_cases.txt\n", a.dataDir.c_str()); return 1; }
        std::string line;
        while (std::getline(f, line)) {
            line = trim(line.substr(0, line.find('#')));
            if (!line.empty()) core.push_back(line);
        }
    }
    auto inCore = [&](const CaseSpec& c) {
        for (const std::string& k : core) {
            Category cat;
            if (k == c.id || (parseCategory(k, cat) && cat == c.cat)) return true;
        }
        return false;
    };
    std::vector<const CaseSpec*> sel;
    for (const CaseSpec& c : cases)
        if (selected(c, a.select) && (!a.core || inCore(c))) sel.push_back(&c);

    if (a.list) {
        std::printf("%-26s %-9s %5s %5s  %-10s %s\n", "id", "category", "quick", "fine", "reference", "description");
        for (const CaseSpec* c : sel) {
            const Metric* m = nullptr;
            for (const Metric& x : c->refs) if (x.primary) { m = &x; break; }
            if (!m && !c->refs.empty()) m = &c->refs[0];
            char ref[64] = "-";
            if (m) std::snprintf(ref, sizeof ref, "%s %s %s", m->name.c_str(), fmtNum(m->exp, precisionFor(m->unit)).c_str(), m->unit.c_str());
            std::printf("%-26s %-9s %5d %5d  %-18s %s [%s, %s]\n", c->id.c_str(), categoryName(c->cat), c->quickN,
                        c->fineN, ref, c->title.c_str(), c->dataType.c_str(), c->source.c_str());
        }
        std::printf("\n%zu cases (%zu loaded)\n", sel.size(), cases.size());
        for (const std::string& w : warnings) std::printf("warning: %s\n", w.c_str());
        return 0;
    }
    if (sel.empty()) {
        std::printf("No cases selected (data folder '%s').\n", a.dataDir.c_str());
        for (const std::string& w : warnings) std::printf("warning: %s\n", w.c_str());
        return 1;
    }
    for (const std::string& w : warnings) std::printf("warning: %s\n", w.c_str());

    const std::string mode =
        a.run.particlesAcross > 0 ? "N" + std::to_string(a.run.particlesAcross) : (a.run.fine ? "fine" : "quick");
    const std::string runName = stampNow() + "-" + mode + (a.label.empty() ? "" : "-" + a.label);
    std::error_code ec;
    std::filesystem::create_directories(a.outDir, ec);
    const std::string csvPath = a.outDir + "/" + runName + ".csv";
    const std::string mdPath = a.outDir + "/" + runName + ".md";
    a.run.historyDir = a.run.dryRun ? "" : a.outDir + "/" + runName + "-history";

    std::printf("ArmorValidate %s: %zu cases, %d threads -> %s\n\n", runName.c_str(), sel.size(), a.run.threads,
                mdPath.c_str());
    std::fflush(stdout);
    ap::MaterialDB db;
    for (const std::string& ov : a.matOverrides) {
        const size_t colon = ov.rfind(':');
        const int mi = colon == std::string::npos ? -1 : db.find(trim(ov.substr(0, colon)));
        if (mi < 0) { std::printf("--mat: unknown material in '%s'\n", ov.c_str()); return 1; }
        std::stringstream ss(ov.substr(colon + 1));
        std::string kv;
        while (std::getline(ss, kv, ',')) {
            const size_t eq = kv.find('=');
            const std::string key = trim(kv.substr(0, eq));
            bool found = false;
            for (const ap::MaterialField& fld : ap::materialFields())
                if (eq != std::string::npos && key == fld.key) {
                    db.at(mi).*(fld.ptr) = float(std::atof(kv.substr(eq + 1).c_str()) / fld.displayScale);
                    found = true;
                }
            if (!found) { std::printf("--mat: unknown field '%s' (see Materials.cpp materialFields)\n", key.c_str()); return 1; }
        }
        std::printf("material override: %s\n", ov.c_str());
    }
    std::vector<Done> done;
    const auto t0 = std::chrono::steady_clock::now();
    auto elapsed = [&]() { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); };
    for (size_t k = 0; k < sel.size(); ++k) {
        const CaseSpec& c = *sel[k];
        std::printf("[%zu/%zu] %s (%s): %s\n", k + 1, sel.size(), c.id.c_str(), categoryName(c.cat), c.title.c_str());
        std::fflush(stdout);
        Done d{&c, runCase(c, a.run, db)};
        const Metric* m = headline(c, d.res);
        std::printf("    -> %s  %s exp %s sim %s (%s%%)  N %.1f level %d, %zu particles, %llu steps, %s\n",
                    d.res.status.c_str(), m ? m->name.c_str() : "-", m ? fmtNum(m->exp, precisionFor(m->unit)).c_str() : "-",
                    m ? fmtNum(m->sim, precisionFor(m->unit)).c_str() : "-", m ? fmtErr(m->errPct()).c_str() : "-",
                    d.res.across, d.res.level, d.res.particles, (unsigned long long)d.res.steps,
                    fmtTime(d.res.wallSeconds + d.res.buildSeconds).c_str());
        std::fflush(stdout);
        done.push_back(std::move(d));
        writeCsv(csvPath, runName, done, 0);
        writeMarkdown(mdPath, a, runName, done, elapsed(), k + 1 == sel.size());
    }

    // Console summary.
    std::printf("\n%-26s %-9s %-8s %10s %10s %8s %9s  %s\n", "case", "category", "metric", "exp", "sim", "err%",
                "runtime", "status");
    for (const Done& d : done) {
        const Metric* m = headline(*d.spec, d.res);
        std::printf("%-26s %-9s %-8s %10s %10s %8s %9s  %s\n", d.spec->id.c_str(), categoryName(d.spec->cat),
                    m ? m->name.c_str() : "-", m ? fmtNum(m->exp, precisionFor(m->unit)).c_str() : "-",
                    m ? fmtNum(m->sim, precisionFor(m->unit)).c_str() : "-", m ? fmtErr(m->errPct()).c_str() : "-",
                    fmtTime(d.res.wallSeconds + d.res.buildSeconds).c_str(), d.res.status.c_str());
    }
    std::printf("\n%-34s %4s %10s %10s\n", "category / headline metric", "n", "mean err%", "RMS err%");
    for (int ci = 0; ci < (int)Category::Count; ++ci) {
        std::vector<double> e;
        std::string name;
        for (const Done& d : done)
            if ((int)d.spec->cat == ci && usable(d.res) && d.spec->dataType != "fit")
                if (const Metric* m = headline(*d.spec, d.res)) { e.push_back(m->errPct()); name = m->name; }
        const Stats s = stats(e);
        if (s.n)
            std::printf("%-34s %4d %10s %10s\n", (std::string(categoryName((Category)ci)) + " / " + name).c_str(), s.n,
                        fmtErr(s.mean).c_str(), fmtNum(s.rms).c_str());
    }
    std::printf("\nTotal %s. Results: %s, %s\n", fmtTime(elapsed()).c_str(), csvPath.c_str(), mdPath.c_str());
    return 0;
}
