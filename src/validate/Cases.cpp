#include "Cases.h"
#include <algorithm>
#include <cstdarg>
#include <cstdio>

namespace val {

const char* categoryName(Category c) {
    static const char* n[] = {"taylor", "longrod", "hugoniot", "spall", "concrete", "ceramic", "oblique"};
    return (int)c >= 0 && c < Category::Count ? n[(int)c] : "?";
}

const char* categoryTitle(Category c) {
    static const char* n[] = {"Taylor impact", "Long rod into semi-infinite RHA", "Shock Hugoniot (Us-up)",
                              "Plate-impact spall", "Ogive-nose steel into concrete", "Long rod into ceramic",
                              "Full-calibre AP vs oblique RHA plate"};
    return (int)c >= 0 && c < Category::Count ? n[(int)c] : "?";
}

bool parseCategory(const std::string& s, Category& out) {
    const std::string l = lower(s);
    for (int i = 0; i < (int)Category::Count; ++i)
        if (l == categoryName((Category)i)) { out = (Category)i; return true; }
    if (l == "long-rod" || l == "rod" || l == "rods" || l == "penetration") { out = Category::LongRod; return true; }
    if (l == "eos" || l == "shock") { out = Category::Hugoniot; return true; }
    if (l == "ap" || l == "apcbc" || l == "plate" || l == "obliquity") { out = Category::Oblique; return true; }
    return false;
}

namespace {

std::string fmt(const char* f, ...) {
    char buf[512];
    va_list ap;
    va_start(ap, f);
    std::vsnprintf(buf, sizeof buf, f, ap);
    va_end(ap);
    return buf;
}

std::string joinPath(const std::string& dir, const std::string& file) {
    if (dir.empty()) return file;
    const char last = dir.back();
    return (last == '/' || last == '\\') ? dir + file : dir + "/" + file;
}

void common(CaseSpec& c, const Row& r, const std::string& file) {
    c.row = r;
    c.file = file;
    c.source = cell(r, "source");
    c.dataType = lower(cell(r, "data_type"));
    c.notes = cell(r, "notes");
}

bool isFit(const CaseSpec& c) { return c.dataType == "fit"; }

// Key used to pair a material description with a row of jc_materials.csv.
std::string jcKey(const std::string& desc) {
    const std::string d = lower(desc);
    if (contains(d, "copper") || d == "cu") return "copper";
    if (contains(d, "armco") || contains(d, "iron")) return "iron";
    if (contains(d, "4340")) return "4340";
    if (contains(d, "uranium") || d == "du" || contains(d, "du-") || contains(d, "u-0.75")) return "uranium";
    if (contains(d, "tungsten") || d == "wha" || d == "w") return "tungsten";
    if (contains(d, "nickel")) return "nickel";
    if (contains(d, "brass")) return "brass";
    if (contains(d, "2024")) return "2024";
    if (contains(d, "7039")) return "7039";
    if (contains(d, "s-7") || contains(d, "s7 ")) return "s7";
    return "";
}

void loadLongRod(const std::string& dir, std::vector<CaseSpec>& out, std::vector<std::string>& warn, Category cat,
                 const char* file) {
    std::vector<Row> rows;
    std::string err;
    if (!readCsv(joinPath(dir, file), rows, &err)) { warn.push_back(err); return; }
    int k = 0;
    for (const Row& r : rows) {
        ++k;
        CaseSpec c;
        c.cat = cat;
        common(c, r, file);
        c.id = cell(r, "id").empty() ? fmt("%s-%d", categoryName(cat), k) : cell(r, "id");
        double L = num(r, "L_mm"), D = num(r, "D_mm");
        const double ld = num(r, "L_over_D");
        bool nominal = false;
        if (!has(D) && has(L) && has(ld) && ld > 0) D = L / ld;
        if (!has(L) && has(D) && has(ld)) L = D * ld;
        if (!has(L) && !has(D) && has(ld)) { D = 10.0; L = ld * D; nominal = true; }
        const double v = num(r, "v_ms");
        double P = num(r, "P_mm");
        const double PL = num(r, "P_over_L");
        if (!has(P) && has(PL) && has(L)) P = PL * L;
        if (!has(L) || !has(D) || !has(v) || !has(P) || D <= 0 || L <= 0 || v <= 0) {
            warn.push_back(fmt("%s row %s skipped: needs L, D (or L/D), v and P (or P/L)", file, c.id.c_str()));
            continue;
        }
        if (nominal) c.notes += " [runner: geometry not reported; nominal D = 10 mm, P/L compared]";
        c.charLength = D * 1e-3;
        c.charName = "rod diameter";
        c.quickN = 6; c.fineN = 12;
        c.sortKey = v;
        c.ld = L / D;
        const std::string mat = cell(r, "rod_material");
        if (cat == Category::LongRod)
            c.title = fmt("%s rod L/D %.1f, D %.2f mm, %.0f m/s into %s%s%s", mat.c_str(), L / D, D, v,
                          cell(r, "target").empty() ? "RHA" : cell(r, "target").c_str(),
                          cell(r, "target_BHN").empty() ? "" : " BHN ", cell(r, "target_BHN").c_str());
        else
            c.title = fmt("%s rod L/D %.1f, D %.2f mm, %.0f m/s into %s (%s)", mat.c_str(), L / D, D, v,
                          cell(r, "ceramic").c_str(), cell(r, "confinement").c_str());
        Metric m; m.name = "P"; m.unit = "mm"; m.exp = P; m.primary = !isFit(c);
        c.refs.push_back(m);
        Metric pl; pl.name = "P/L"; pl.unit = ""; pl.exp = P / L;
        c.refs.push_back(pl);
        if (cat == Category::LongRod) {
            Metric t; t.name = "P_Tate"; t.unit = "mm"; t.exp = P; t.note = "analytic Tate-Alekseevskii vs experiment";
            c.refs.push_back(t);
        }
        out.push_back(c);
    }
}

void loadTaylor(const std::string& dir, std::vector<CaseSpec>& out, std::vector<std::string>& warn) {
    std::vector<Row> rows, jc;
    std::string err;
    if (!readCsv(joinPath(dir, "taylor.csv"), rows, &err)) { warn.push_back(err); return; }
    if (!readCsv(joinPath(dir, "jc_materials.csv"), jc, &err)) warn.push_back(err + " (Taylor cases use DB constants)");
    int k = 0;
    for (const Row& r : rows) {
        ++k;
        CaseSpec c;
        c.cat = Category::Taylor;
        common(c, r, "taylor.csv");
        c.id = cell(r, "id").empty() ? fmt("taylor-%d", k) : cell(r, "id");
        const double L0 = num(r, "L0_mm"), D0 = num(r, "D0_mm"), v = num(r, "v_ms"), Lf = num(r, "Lf_mm"),
                     Df = num(r, "Df_mm");
        if (!has(L0) || !has(D0) || !has(v) || (!has(Lf) && !has(Df))) {
            warn.push_back(fmt("taylor.csv row %s skipped: needs L0, D0, v and Lf or Df", c.id.c_str()));
            continue;
        }
        const std::string key = jcKey(cell(r, "material"));
        for (const Row& j : jc)
            if (!key.empty() && jcKey(cell(j, "material")) == key) { c.extra.push_back(j); break; }
        c.charLength = D0 * 1e-3;
        c.charName = "rod diameter";
        c.quickN = 8; c.fineN = 16;
        c.sortKey = v;
        c.ld = L0 / D0;
        c.title = fmt("%s cylinder L0 %.1f mm, D0 %.2f mm at %.0f m/s on a rigid anvil", cell(r, "material").c_str(), L0,
                      D0, v);
        if (has(Lf)) { Metric m; m.name = "Lf"; m.unit = "mm"; m.exp = Lf; m.primary = !isFit(c); c.refs.push_back(m); }
        if (has(Df)) { Metric m; m.name = "Df"; m.unit = "mm"; m.exp = Df; m.primary = !has(Lf); c.refs.push_back(m); }
        out.push_back(c);
    }
}

void loadHugoniot(const std::string& dir, std::vector<CaseSpec>& out, std::vector<std::string>& warn) {
    std::vector<Row> rows;
    std::string err;
    if (!readCsv(joinPath(dir, "hugoniot.csv"), rows, &err)) { warn.push_back(err); return; }
    int k = 0;
    auto make = [&](const Row& r, const std::string& id, double up, double Us, const std::string& dtype) {
        CaseSpec c;
        c.cat = Category::Hugoniot;
        common(c, r, "hugoniot.csv");
        c.dataType = dtype;
        c.id = id;
        c.charLength = 6e-3; // nominal flyer thickness (replica scaled; the Hugoniot has no length scale)
        c.charName = "flyer thickness";
        c.quickN = 11; c.fineN = 23;
        c.sortKey = up;
        c.title = fmt("%s symmetric impact at %.0f m/s (up = %.0f m/s)", cell(r, "material").c_str(), 2 * up, up);
        Metric m; m.name = "Us"; m.unit = "m/s"; m.exp = Us; m.primary = true;
        c.refs.push_back(m);
        Metric u; u.name = "up"; u.unit = "m/s"; u.exp = up; u.note = "symmetric impact: up = v/2 exactly";
        c.refs.push_back(u);
        out.push_back(c);
    };
    for (const Row& r : rows) {
        ++k;
        const std::string id = cell(r, "id").empty() ? fmt("hug-%d", k) : cell(r, "id");
        const double up = num(r, "up_ms"), Us = num(r, "Us_ms");
        const double c0 = num(r, "c0_ms"), s = num(r, "s");
        if (has(up) && has(Us)) { make(r, id, up, Us, lower(cell(r, "data_type"))); continue; }
        if (!has(c0) || !has(s)) {
            warn.push_back(fmt("hugoniot.csv row %s skipped: needs (up, Us) or (c0, s)", id.c_str()));
            continue;
        }
        double lo = num(r, "up_min_ms"), hi = num(r, "up_max_ms");
        if (!has(lo) || !has(hi)) {
            warn.push_back(fmt("hugoniot.csv fit %s has no up range: no test points generated", id.c_str()));
            continue;
        }
        for (double upTest : {500.0, 1000.0, 1500.0})
            if (upTest >= lo - 1e-6 && upTest <= hi + 1e-6)
                make(r, fmt("%s-up%.0f", id.c_str(), upTest), upTest, c0 + s * upTest, "fit");
    }
}

void loadSpall(const std::string& dir, std::vector<CaseSpec>& out, std::vector<std::string>& warn) {
    std::vector<Row> rows;
    std::string err;
    if (!readCsv(joinPath(dir, "spall.csv"), rows, &err)) { warn.push_back(err); return; }
    int k = 0;
    for (const Row& r : rows) {
        ++k;
        CaseSpec c;
        c.cat = Category::Spall;
        common(c, r, "spall.csv");
        c.id = cell(r, "id").empty() ? fmt("spall-%d", k) : cell(r, "id");
        const double Tt = num(r, "target_thickness_mm"), Tf = num(r, "flyer_thickness_mm"), v = num(r, "v_ms");
        const double sig = num(r, "spall_strength_GPa"), pull = num(r, "ufs_pullback_ms");
        if (!has(Tt) || !has(Tf) || !has(v) || (!has(sig) && !has(pull))) {
            warn.push_back(fmt("spall.csv row %s skipped: needs target and flyer thickness, v and spall strength",
                               c.id.c_str()));
            continue;
        }
        c.charLength = Tt * 1e-3;
        c.charName = "target thickness";
        c.quickN = 15; c.fineN = 31;
        c.sortKey = v;
        c.title = fmt("%s flyer %.2f mm -> %s target %.2f mm at %.0f m/s",
                      cell(r, "flyer_material").empty() ? cell(r, "material").c_str() : cell(r, "flyer_material").c_str(),
                      Tf, cell(r, "material").c_str(), Tt, v);
        if (has(sig)) { Metric m; m.name = "spall"; m.unit = "GPa"; m.exp = sig; m.primary = !isFit(c); c.refs.push_back(m); }
        if (has(pull)) { Metric m; m.name = "pullback"; m.unit = "m/s"; m.exp = pull; m.primary = !has(sig); c.refs.push_back(m); }
        out.push_back(c);
    }
}

void loadConcrete(const std::string& dir, std::vector<CaseSpec>& out, std::vector<std::string>& warn) {
    std::vector<Row> rows;
    std::string err;
    if (!readCsv(joinPath(dir, "concrete.csv"), rows, &err)) { warn.push_back(err); return; }
    int k = 0;
    for (const Row& r : rows) {
        ++k;
        CaseSpec c;
        c.cat = Category::Concrete;
        common(c, r, "concrete.csv");
        c.id = cell(r, "id").empty() ? fmt("concrete-%d", k) : cell(r, "id");
        const double D = num(r, "D_mm"), L = num(r, "L_mm"), v = num(r, "v_ms"), P = num(r, "DOP_mm");
        if (!has(D) || !has(L) || !has(v) || !has(P)) {
            warn.push_back(fmt("concrete.csv row %s skipped: needs D, L, v and DOP", c.id.c_str()));
            continue;
        }
        c.charLength = D * 1e-3;
        c.charName = "projectile diameter";
        c.quickN = 4; c.fineN = 8; // the steel projectile stays essentially rigid; long runs (2 DOP / v)
        c.sortKey = v;
        c.ld = L / D;
        c.title = fmt("%s ogive CRH %s, D %.1f mm, %.3f kg at %.0f m/s into %s MPa concrete",
                      cell(r, "projectile_material").c_str(), cell(r, "CRH").c_str(), D, num(r, "mass_kg"), v,
                      cell(r, "concrete_fc_MPa").c_str());
        Metric m; m.name = "DOP"; m.unit = "mm"; m.exp = P; m.primary = !isFit(c);
        c.refs.push_back(m);
        out.push_back(c);
    }
}

void loadOblique(const std::string& dir, std::vector<CaseSpec>& out, std::vector<std::string>& warn) {
    std::vector<Row> rows;
    std::string err;
    if (!readCsv(joinPath(dir, "oblique_plate.csv"), rows, &err)) { warn.push_back(err); return; }
    int k = 0;
    for (const Row& r : rows) {
        ++k;
        CaseSpec c;
        c.cat = Category::Oblique;
        common(c, r, "oblique_plate.csv");
        c.id = cell(r, "id").empty() ? fmt("oblique-%d", k) : cell(r, "id");
        const double D = num(r, "D_mm"), T = num(r, "plate_thickness_mm"), th = num(r, "obliquity_deg");
        const double v = num(r, "v_ms"), v50 = num(r, "V50_ms"), mass = num(r, "mass_kg"), L = num(r, "L_mm");
        const std::string outcome = lower(cell(r, "outcome"));
        const bool shot = has(v) && !outcome.empty();
        if (!has(D) || !has(T) || !has(th) || (!shot && !has(v50)) || (!has(L) && !has(mass))) {
            warn.push_back(fmt("oblique_plate.csv row %s skipped: needs D, plate thickness, obliquity, (v and outcome) "
                               "or V50, and L or mass", c.id.c_str()));
            continue;
        }
        c.charLength = D * 1e-3;
        c.charName = "projectile diameter";
        c.quickN = 8; c.fineN = 16;
        c.sortKey = shot ? v : v50;
        c.ld = T / D; // thickness / calibre (ordering)
        c.title = fmt("%s %s (D %.1f mm%s) vs %.0f mm %s at %.0f deg, %s", cell(r, "projectile").c_str(),
                      cell(r, "projectile_type").c_str(), D, has(mass) ? fmt(", %.3g kg", mass).c_str() : "", T,
                      cell(r, "plate_material").c_str(), th,
                      shot ? fmt("%.0f m/s (%s)", v, outcome.c_str()).c_str() : fmt("V50 %.0f m/s", v50).c_str());
        if (shot) {
            Metric m; m.name = "perforated"; m.unit = "bool"; m.primary = !isFit(c);
            m.exp = contains(outcome, "not") || contains(outcome, "no ") || outcome == "no" ? 0.0
                    : (contains(outcome, "perforat") || outcome == "yes") ? 1.0 : kNaN; // partial: no outcome
            if (contains(outcome, "partial")) m.exp = 0.0;
            m.note = "1 = perforated";
            c.refs.push_back(m);
            const double vr = num(r, "residual_v_ms");
            if (has(vr)) { Metric q; q.name = "Vr"; q.unit = "m/s"; q.exp = vr; c.refs.push_back(q); }
        } else {
            Metric m; m.name = "V50"; m.unit = "m/s"; m.exp = v50; m.primary = !isFit(c);
            m.note = "simulated ballistic limit by bisection";
            c.refs.push_back(m);
        }
        out.push_back(c);
    }
}

} // namespace

std::vector<CaseSpec> loadCases(const std::string& dir, std::vector<std::string>& warnings) {
    std::vector<CaseSpec> v;
    loadTaylor(dir, v, warnings);
    loadLongRod(dir, v, warnings, Category::LongRod, "long_rod_rha.csv");
    loadHugoniot(dir, v, warnings);
    loadSpall(dir, v, warnings);
    loadConcrete(dir, v, warnings);
    loadLongRod(dir, v, warnings, Category::Ceramic, "ceramic.csv");
    loadOblique(dir, v, warnings);
    // Category order, then cheapest first (L/D, then velocity) so early results arrive quickly.
    std::stable_sort(v.begin(), v.end(), [](const CaseSpec& a, const CaseSpec& b) {
        if (a.cat != b.cat) return a.cat < b.cat;
        if (a.ld != b.ld) return a.ld < b.ld;
        return a.sortKey < b.sortKey;
    });
    // Unique ids.
    for (size_t i = 0; i < v.size(); ++i)
        for (size_t j = i + 1; j < v.size(); ++j)
            if (v[j].id == v[i].id) v[j].id += "-" + std::to_string(j);
    return v;
}

int resolvedAcross(const CaseSpec& c, const RunOptions& o) {
    if (o.particlesAcross > 0) return o.particlesAcross;
    return o.fine ? c.fineN : c.quickN;
}

} // namespace val
