#pragma once
// Validation cases: experiments loaded from assets/validation/*.csv, the scenes that
// model them, and the measured-vs-simulated comparison.
#include "Csv.h"
#include "Materials.h"
#include <cstdint>
#include <string>
#include <vector>

namespace val {

enum class Category : int { Taylor = 0, LongRod, Hugoniot, Spall, Concrete, Ceramic, Oblique, Count };
const char* categoryName(Category c);            // "taylor", "longrod", ...
const char* categoryTitle(Category c);           // "Taylor impact", ...
bool parseCategory(const std::string& s, Category& out);

// One compared quantity.
struct Metric {
    std::string name;            // "P", "Lf", "Df", "Us", "spall", ...
    std::string unit;            // "mm", "m/s", "GPa", ""
    double exp = kNaN;           // experiment / reference
    double sim = kNaN;           // simulation
    bool primary = false;        // enters the per-category error statistics
    std::string note;
    // unit "bool": an outcome (1 = yes, 0 = no) compared for agreement, not as a % error.
    bool isOutcome() const { return unit == "bool"; }
    bool agrees() const { return has(exp) && has(sim) && (exp > 0.5) == (sim > 0.5); }
    double errPct() const {
        return !isOutcome() && has(exp) && has(sim) && exp != 0 ? 100.0 * (sim - exp) / exp : kNaN;
    }
};

struct CaseSpec {
    std::string id;
    Category cat = Category::LongRod;
    std::string title;           // one-line description
    std::string source, dataType, notes;
    std::string file;            // CSV it came from
    Row row;                     // raw CSV row (parsed by the runner)
    std::vector<Row> extra;      // e.g. the JC constants row, Hugoniot fit row
    double charLength = 0;       // m: the length "particles across" resolves (rod diameter, plate thickness)
    std::string charName;        // "rod diameter", "target thickness", ...
    int quickN = 6, fineN = 12;  // default particles across charLength
    std::vector<Metric> refs;    // reference values (sim filled by the runner)
    double sortKey = 0;          // velocity, for ordering / trends
    double ld = 0;               // L/D for rods (trend analysis)
};

struct RunOptions {
    int particlesAcross = 0;     // > 0 overrides the per-case quick/fine default
    bool fine = false;
    int threads = 4;
    bool exactScale = true;      // replica-scale the experiment so charLength is exactly N particles
    double timeFactor = 1.0;     // multiplies the end-time caps
    double targetRadiusD = 5.0;  // semi-infinite targets: radius in projectile diameters
    bool hardnessScaling = false;// scale target JC A, B by BHN / 300 (DB RHA is ~300 BHN)
    std::string anvil = "rigid"; // Taylor anvil: rigid (fixed particles) or elastic (thick hard-steel block)
    int advanced = -1;           // material models: -1 = SimSettings default, 0 = legacy, 1 = advanced
    bool dryRun = false;         // build only (particle counts), no time stepping
    bool quiet = false;
    std::string historyDir;      // per-case time histories (empty = none)
};

struct CaseResult {
    std::string status = "not run"; // ok, perforated, stopped at cap, failed: ..., dry run
    std::vector<Metric> metrics;
    double wallSeconds = 0, buildSeconds = 0, simTimeUs = 0;
    uint64_t steps = 0;
    size_t particles = 0;
    int level = 0;
    double spacing = 0;          // m (simulation units, i.e. after replica scaling)
    double scale = 1;            // simulated size / experiment size
    double across = 0;           // charLength / spacing in the simulation
    double energyErrPct = kNaN;  // (KE + elastic + heat + cold work + escaped) / initial - 1, in %
    bool advanced = false;       // SimSettings::advancedMaterials used
    std::string notes;
};

// Loads every case found in dataDir. Missing files are skipped (warnings appended).
std::vector<CaseSpec> loadCases(const std::string& dataDir, std::vector<std::string>& warnings);

// Builds and runs one case. db receives per-case material variants.
CaseResult runCase(const CaseSpec& c, const RunOptions& o, ap::MaterialDB& db);

// Particles-across for a case under the given options.
int resolvedAcross(const CaseSpec& c, const RunOptions& o);

} // namespace val
