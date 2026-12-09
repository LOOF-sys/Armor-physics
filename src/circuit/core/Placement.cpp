#include "Placement.h"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <sstream>

namespace circuit {

namespace {

// ---------------------------------------------------------------------------
// Quadratic placement (B2B net model)
// ---------------------------------------------------------------------------
struct QPin {
    int var;       // movable cell variable, or -1 for a fixed pin
    double ox, oy; // offset from the cell centre, or absolute position for fixed pins
};
using QNet = std::vector<QPin>;

struct Trip {
    int i, j;
    double w;
};

// Solves one axis; returns the mean diagonal contributed by nets (for anchor scaling).
double solveAxis(const std::vector<QNet>& nets, std::vector<double>& pos, int axis, const std::vector<double>* anchor,
                 double alpha, double center) {
    const int n = (int)pos.size();
    std::vector<double> diag(n, 0.0), rhs(n, 0.0);
    std::vector<Trip> trips;
    trips.reserve(nets.size() * 6);
    std::vector<double> coord;
    for (const QNet& net : nets) {
        const int p = (int)net.size();
        if (p < 2) continue;
        coord.resize(p);
        int a = 0, b = 0;
        for (int k = 0; k < p; ++k) {
            const QPin& q = net[k];
            const double off = axis == 0 ? q.ox : q.oy;
            coord[k] = q.var >= 0 ? pos[q.var] + off : off;
            if (coord[k] < coord[a]) a = k;
            if (coord[k] > coord[b]) b = k;
        }
        if (a == b) b = (a + 1) % p;
        auto link = [&](int k, int l) {
            const QPin& pk = net[k];
            const QPin& pl = net[l];
            if (pk.var >= 0 && pk.var == pl.var) return;
            const double dist = std::max(std::fabs(coord[k] - coord[l]), 0.5);
            const double w = 2.0 / ((p - 1) * dist);
            const double ok = axis == 0 ? pk.ox : pk.oy, ol = axis == 0 ? pl.ox : pl.oy;
            if (pk.var >= 0 && pl.var >= 0) {
                diag[pk.var] += w;
                diag[pl.var] += w;
                trips.push_back({pk.var, pl.var, -w});
                rhs[pk.var] += w * (ol - ok);
                rhs[pl.var] += w * (ok - ol);
            } else if (pk.var >= 0) {
                diag[pk.var] += w;
                rhs[pk.var] += w * (ol - ok);
            } else if (pl.var >= 0) {
                diag[pl.var] += w;
                rhs[pl.var] += w * (ok - ol);
            }
        };
        for (int k = 0; k < p; ++k) {
            if (k != a) link(k, a);
            if (k != b && k != a) link(k, b);
        }
    }
    double meanDiag = 0;
    for (double v : diag) meanDiag += v;
    meanDiag = n ? meanDiag / n : 1.0;
    for (int i = 0; i < n; ++i) {
        const double reg = 1e-6 * std::max(meanDiag, 1e-3);
        diag[i] += reg;
        rhs[i] += reg * center;
        if (anchor) {
            diag[i] += alpha;
            rhs[i] += alpha * (*anchor)[i];
        }
    }
    // CSR of the off-diagonal part (both triangles).
    std::vector<int> start(n + 1, 0);
    for (const Trip& t : trips) { ++start[t.i + 1]; ++start[t.j + 1]; }
    for (int i = 0; i < n; ++i) start[i + 1] += start[i];
    std::vector<int> col(start[n]);
    std::vector<double> val(start[n]);
    {
        std::vector<int> cur(start.begin(), start.end() - 1);
        for (const Trip& t : trips) {
            col[cur[t.i]] = t.j; val[cur[t.i]++] = t.w;
            col[cur[t.j]] = t.i; val[cur[t.j]++] = t.w;
        }
    }
    auto matvec = [&](const std::vector<double>& x, std::vector<double>& y) {
        for (int i = 0; i < n; ++i) {
            double s = diag[i] * x[i];
            for (int k = start[i]; k < start[i + 1]; ++k) s += val[k] * x[col[k]];
            y[i] = s;
        }
    };
    // Jacobi-preconditioned CG, warm-started from pos.
    std::vector<double> r(n), z(n), p(n), q(n);
    matvec(pos, q);
    double bn = 0, rz = 0;
    for (int i = 0; i < n; ++i) {
        r[i] = rhs[i] - q[i];
        z[i] = r[i] / diag[i];
        p[i] = z[i];
        rz += r[i] * z[i];
        bn += rhs[i] * rhs[i];
    }
    const double tol = 1e-12 * std::max(bn, 1e-30);
    for (int it = 0; it < 300; ++it) {
        matvec(p, q);
        double pq = 0;
        for (int i = 0; i < n; ++i) pq += p[i] * q[i];
        if (!(pq > 0)) break;
        const double al = rz / pq;
        double rr = 0, rzn = 0;
        for (int i = 0; i < n; ++i) {
            pos[i] += al * p[i];
            r[i] -= al * q[i];
            z[i] = r[i] / diag[i];
            rzn += r[i] * z[i];
            rr += r[i] * r[i];
        }
        if (rr < tol) break;
        const double be = rzn / rz;
        rz = rzn;
        for (int i = 0; i < n; ++i) p[i] = z[i] + be * p[i];
    }
    return meanDiag;
}

// ---------------------------------------------------------------------------
// Rough legalisation: recursive bisection that keeps the cells' relative order and
// gives every sub-region the same density.
// ---------------------------------------------------------------------------
struct Spreader {
    const std::vector<double>& px;
    const std::vector<double>& py;
    const std::vector<double>& area;
    std::vector<double>& ox;
    std::vector<double>& oy;
    double minW, minH;

    void run(std::vector<int>& idx, size_t lo, size_t hi, Rect reg) {
        const size_t n = hi - lo;
        if (n == 0) return;
        const bool horiz = reg.w() >= reg.h();
        auto key = [&](int v) { return horiz ? px[v] : py[v]; };
        std::sort(idx.begin() + lo, idx.begin() + hi, [&](int a, int b) { return key(a) < key(b); });
        double total = 0;
        for (size_t k = lo; k < hi; ++k) total += area[idx[k]];
        if (n <= 3 || (reg.w() < minW && reg.h() < minH)) {
            double acc = 0;
            for (size_t k = lo; k < hi; ++k) {
                const int v = idx[k];
                const double f = (acc + 0.5 * area[v]) / total;
                acc += area[v];
                if (horiz) { ox[v] = reg.x0 + f * reg.w(); oy[v] = 0.5 * (reg.y0 + reg.y1); }
                else { oy[v] = reg.y0 + f * reg.h(); ox[v] = 0.5 * (reg.x0 + reg.x1); }
            }
            return;
        }
        const double mid = horiz ? 0.5 * (reg.x0 + reg.x1) : 0.5 * (reg.y0 + reg.y1);
        size_t k = lo;
        while (k < hi && key(idx[k]) < mid) ++k;
        if (k == lo || k == hi) { // all on one side: split at half the area
            double acc = 0;
            k = lo;
            while (k < hi - 1 && acc + area[idx[k]] <= 0.5 * total) acc += area[idx[k++]];
            if (k == lo) k = lo + 1;
        }
        double left = 0;
        for (size_t j = lo; j < k; ++j) left += area[idx[j]];
        const double f = std::clamp(left / total, 0.02, 0.98);
        Rect a = reg, b = reg;
        if (horiz) { a.x1 = b.x0 = reg.x0 + f * reg.w(); }
        else { a.y1 = b.y0 = reg.y0 + f * reg.h(); }
        run(idx, lo, k, a);
        run(idx, k, hi, b);
    }
};

double densityOverflow(const Design& d, const std::vector<int>& cells, const std::vector<double>& cx,
                       const std::vector<double>& cy, double target) {
    const Rect& c = d.core;
    const double totalArea = std::max(1e-9, std::accumulate(cells.begin(), cells.end(), 0.0, [&](double s, int i) {
        return s + d.tech->cells[d.insts[i].cell].area;
    }));
    const double bin = std::max(3 * d.tech->rowHeight, std::sqrt(c.area() * 6.0 / std::max<size_t>(1, cells.size())));
    const int nx = std::max(1, (int)std::ceil(c.w() / bin)), ny = std::max(1, (int)std::ceil(c.h() / bin));
    std::vector<double> use(size_t(nx) * ny, 0.0);
    for (size_t k = 0; k < cells.size(); ++k) {
        const int bx = std::clamp((int)((cx[k] - c.x0) / bin), 0, nx - 1);
        const int by = std::clamp((int)((cy[k] - c.y0) / bin), 0, ny - 1);
        use[size_t(by) * nx + bx] += d.tech->cells[d.insts[cells[k]].cell].area;
    }
    double over = 0;
    const double cap = bin * bin * target;
    for (double u : use) over += std::max(0.0, u - cap);
    return over / totalArea;
}

// ---------------------------------------------------------------------------
// Row bookkeeping for legalisation / refinement
// ---------------------------------------------------------------------------
struct RowMap {
    Design& d;
    std::vector<std::vector<int>> cells;  // per row, sorted by x
    explicit RowMap(Design& dd) : d(dd) {}
    int rowOf(double y) const {
        const double h = d.tech->rowHeight;
        return std::clamp((int)std::floor((y - d.core.y0) / h + 0.5), 0, (int)d.rows.size() - 1);
    }
    double rowX0(int r) const { return d.rows[r].x; }
    double rowX1(int r) const { return d.rows[r].x + d.rows[r].sites * d.tech->siteWidth; }
    double width(int i) const { return d.tech->cells[d.insts[i].cell].width; }
    void build() {
        cells.assign(d.rows.size(), {});
        for (int i = 0; i < (int)d.insts.size(); ++i)
            if (d.insts[i].placed && !d.insts[i].filler) cells[rowOf(d.insts[i].y)].push_back(i);
        for (auto& r : cells) std::sort(r.begin(), r.end(), [&](int a, int b) { return d.insts[a].x < d.insts[b].x; });
    }
    // Closest free position for a cell of width w in row r near x (site-aligned); returns false if none.
    bool findGap(int r, double x, double w, double& outX) const {
        const auto& v = cells[r];
        const double sw = d.tech->siteWidth;
        double best = 1e30;
        bool found = false;
        double prevEnd = rowX0(r);
        for (size_t k = 0; k <= v.size(); ++k) {
            const double nextStart = k < v.size() ? d.insts[v[k]].x : rowX1(r);
            if (nextStart - prevEnd >= w - 1e-9) {
                double cand = std::clamp(x, prevEnd, nextStart - w);
                cand = d.rows[r].x + std::round((cand - d.rows[r].x) / sw) * sw;
                if (cand < prevEnd - 1e-9) cand += sw;
                if (cand + w > nextStart + 1e-9) cand -= sw;
                if (cand >= prevEnd - 1e-9 && cand + w <= nextStart + 1e-9 && std::fabs(cand - x) < best) {
                    best = std::fabs(cand - x);
                    outX = cand;
                    found = true;
                }
            }
            if (k < v.size()) prevEnd = std::max(prevEnd, d.insts[v[k]].x + width(v[k]));
        }
        return found;
    }
    void insert(int r, int i) {
        auto& v = cells[r];
        auto it = std::lower_bound(v.begin(), v.end(), i, [&](int a, int b) { return d.insts[a].x < d.insts[b].x; });
        v.insert(it, i);
    }
    void remove(int r, int i) {
        auto& v = cells[r];
        v.erase(std::find(v.begin(), v.end(), i));
    }
};

double instNetsHpwl(const Design& d, int i) {
    double s = 0;
    for (int n : d.insts[i].conn)
        if (n >= 0) s += d.netHpwl(n);
    return s;
}

double pairNetsHpwl(const Design& d, int a, int b) {
    std::vector<int> nets;
    for (int n : d.insts[a].conn) if (n >= 0) nets.push_back(n);
    for (int n : d.insts[b].conn) if (n >= 0) nets.push_back(n);
    std::sort(nets.begin(), nets.end());
    nets.erase(std::unique(nets.begin(), nets.end()), nets.end());
    double s = 0;
    for (int n : nets) s += d.netHpwl(n);
    return s;
}

} // namespace

bool globalPlacement(Design& d, const GlobalPlaceOptions& o, std::string& log) {
    if (!d.floorplanned) { log += "error: run initialize_floorplan first\n"; return false; }
    const Technology& t = *d.tech;
    std::vector<int> cells, varOf(d.insts.size(), -1);
    for (int i = 0; i < (int)d.insts.size(); ++i)
        if (!d.insts[i].fixed && !d.insts[i].filler) { varOf[i] = (int)cells.size(); cells.push_back(i); }
    const int n = (int)cells.size();
    if (n == 0) { log += "global_placement: nothing to place\n"; return true; }
    std::vector<QNet> nets;
    nets.reserve(d.nets.size());
    for (const Net& net : d.nets) {
        if (net.pins.size() < 2 || net.isClock) continue;
        QNet q;
        for (const PinRef& p : net.pins) {
            if (p.isPort()) {
                if (d.ports[p.pin].placed) q.push_back({-1, d.ports[p.pin].x, d.ports[p.pin].y});
                continue;
            }
            const LibCell& c = t.cells[d.insts[p.inst].cell];
            const int v = varOf[p.inst];
            const LibPin& lp = c.pins[p.pin];
            if (v >= 0) q.push_back({v, lp.x - 0.5 * c.width, lp.y - 0.5 * c.height});
            else {
                const Point pp = d.pinPos(p);
                q.push_back({-1, pp.x, pp.y});
            }
        }
        if (q.size() >= 2) nets.push_back(std::move(q));
    }
    std::vector<double> area(n);
    for (int k = 0; k < n; ++k) area[k] = t.cells[d.insts[cells[k]].cell].area;
    const double cxc = 0.5 * (d.core.x0 + d.core.x1), cyc = 0.5 * (d.core.y0 + d.core.y1);
    std::vector<double> x(n), y(n);
    std::mt19937 rng(1);
    std::uniform_real_distribution<double> u(-1.0, 1.0);
    for (int k = 0; k < n; ++k) { x[k] = cxc + 0.05 * d.core.w() * u(rng); y[k] = cyc + 0.05 * d.core.h() * u(rng); }

    double meanDiagX = 1, meanDiagY = 1;
    for (int it = 0; it < 6; ++it) { // initial unconstrained placement (lower bound)
        meanDiagX = solveAxis(nets, x, 0, nullptr, 0, cxc);
        meanDiagY = solveAxis(nets, y, 1, nullptr, 0, cyc);
    }
    std::vector<double> ax(n), ay(n);
    std::vector<int> idx(n);
    Spreader sp{x, y, area, ax, ay, 4 * t.siteWidth, t.rowHeight};
    // Spread into a slightly shrunk core so cells don't sit on the edge.
    Rect region = d.core;
    region.x0 += 0.5 * t.siteWidth; region.x1 -= 0.5 * t.siteWidth;
    region.y0 += 0.5 * t.rowHeight; region.y1 -= 0.5 * t.rowHeight;
    auto hpwlAt = [&](const std::vector<double>& px, const std::vector<double>& py) {
        double s = 0;
        for (const QNet& q : nets) {
            double x0 = 1e30, x1 = -1e30, y0 = 1e30, y1 = -1e30;
            for (const QPin& p : q) {
                const double qx = p.var >= 0 ? px[p.var] + p.ox : p.ox, qy = p.var >= 0 ? py[p.var] + p.oy : p.oy;
                x0 = std::min(x0, qx); x1 = std::max(x1, qx); y0 = std::min(y0, qy); y1 = std::max(y1, qy);
            }
            s += (x1 - x0) + (y1 - y0);
        }
        return s;
    };
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(1);
    int it = 0;
    double overflow = 1;
    for (it = 1; it <= o.maxIterations; ++it) {
        std::iota(idx.begin(), idx.end(), 0);
        sp.run(idx, 0, idx.size(), region);
        overflow = densityOverflow(d, cells, x, y, o.targetDensity);
        if (it == 1 || it % 5 == 0)
            os << "  iter " << it << ": overflow " << 100 * overflow << "%  HPWL lower " << hpwlAt(x, y) << "  upper "
               << hpwlAt(ax, ay) << " um\n";
        if (overflow < o.overflowTarget) break;
        const double s = 0.012 * it * std::pow(1.08, it);
        solveAxis(nets, x, 0, &ax, s * meanDiagX, cxc);
        solveAxis(nets, y, 1, &ay, s * meanDiagY, cyc);
    }
    std::iota(idx.begin(), idx.end(), 0);
    sp.run(idx, 0, idx.size(), region);
    for (int k = 0; k < n; ++k) {
        Instance& inst = d.insts[cells[k]];
        const LibCell& c = t.cells[inst.cell];
        // Blend lower-bound and spread positions: keeps the wirelength gains while staying near-legal.
        const double fx = 0.5 * (ax[k] + std::clamp(x[k], region.x0, region.x1));
        const double fy = 0.5 * (ay[k] + std::clamp(y[k], region.y0, region.y1));
        inst.x = std::clamp(fx - 0.5 * c.width, d.core.x0, d.core.x1 - c.width);
        inst.y = std::clamp(fy - 0.5 * c.height, d.core.y0, d.core.y1 - c.height);
        inst.placed = true;
    }
    d.globalPlaced = true;
    d.detailPlaced = false;
    os << "global_placement: " << n << " cells, " << nets.size() << " nets, " << std::min(it, o.maxIterations)
       << " iterations, overflow " << 100 * overflow << "%, HPWL " << d.hpwl() << " um\n";
    log += os.str();
    return true;
}

bool detailedPlacement(Design& d, std::string& log) {
    if (!d.floorplanned || d.rows.empty()) { log += "error: no rows (initialize_floorplan)\n"; return false; }
    const Technology& t = *d.tech;
    removeFillers(d);
    std::vector<int> cells;
    for (int i = 0; i < (int)d.insts.size(); ++i)
        if (!d.insts[i].fixed) {
            if (!d.insts[i].placed) { // unplaced cells start at the core centre
                d.insts[i].x = 0.5 * (d.core.x0 + d.core.x1);
                d.insts[i].y = 0.5 * (d.core.y0 + d.core.y1);
            }
            cells.push_back(i);
        }
    std::sort(cells.begin(), cells.end(), [&](int a, int b) { return d.insts[a].x < d.insts[b].x; });
    const double h = t.rowHeight, sw = t.siteWidth;
    const int nr = (int)d.rows.size();
    struct Cluster { double x, e, q, w; int first, last; }; // cells [first,last] in rowCells
    std::vector<std::vector<Cluster>> clusters(nr);
    std::vector<std::vector<int>> rowCells(nr);
    std::vector<double> used(nr, 0.0);
    // Fixed cells are obstacles: treat them as already-placed clusters (rare: only fixed macros).
    auto x0 = [&](int r) { return d.rows[r].x; };
    auto x1 = [&](int r) { return d.rows[r].x + d.rows[r].sites * sw; };
    auto trial = [&](int r, double xd, double w) -> double {
        const auto& cl = clusters[r];
        double e = 1, q = xd, cw = w;
        double cx = std::clamp(q / e, x0(r), x1(r) - cw);
        int k = (int)cl.size() - 1;
        while (k >= 0 && cl[k].x + cl[k].w > cx) {
            const Cluster& c = cl[k];
            q = c.q + q - e * c.w;
            e += c.e;
            cw += c.w;
            cx = std::clamp(q / e, x0(r), x1(r) - cw);
            --k;
        }
        return cx + cw - w;
    };
    auto commit = [&](int r, int inst, double xd, double w) {
        auto& cl = clusters[r];
        rowCells[r].push_back(inst);
        const int pos = (int)rowCells[r].size() - 1;
        Cluster c{0, 1, xd, w, pos, pos};
        c.x = std::clamp(c.q / c.e, x0(r), x1(r) - c.w);
        while (!cl.empty() && cl.back().x + cl.back().w > c.x) {
            const Cluster p = cl.back();
            cl.pop_back();
            Cluster m{0, p.e + c.e, p.q + c.q - c.e * p.w, p.w + c.w, p.first, c.last};
            m.x = std::clamp(m.q / m.e, x0(r), x1(r) - m.w);
            c = m;
        }
        cl.push_back(c);
        used[r] += w;
    };
    size_t failed = 0;
    for (int inst : cells) {
        const double w = t.cells[d.insts[inst].cell].width;
        const double xd = d.insts[inst].x, yd = d.insts[inst].y;
        const int r0 = std::clamp((int)std::floor((yd - d.core.y0) / h + 0.5), 0, nr - 1);
        double best = 1e300;
        int bestRow = -1;
        for (int radius = 0; radius < nr; ++radius) {
            bool any = false;
            for (int sgn = -1; sgn <= 1; sgn += 2) {
                const int r = r0 + sgn * radius;
                if (r < 0 || r >= nr || (radius == 0 && sgn > 0)) continue;
                any = true;
                const double dy = d.rows[r].y - yd;
                if (dy * dy >= best) continue;
                if (used[r] + w > x1(r) - x0(r) + 1e-9) continue;
                const double xc = trial(r, xd, w);
                const double cost = (xc - xd) * (xc - xd) + dy * dy;
                if (cost < best) { best = cost; bestRow = r; }
            }
            const double dyMin = radius * h;
            if (!any || (bestRow >= 0 && dyMin * dyMin > best)) break;
        }
        if (bestRow < 0) { ++failed; continue; }
        commit(bestRow, inst, xd, w);
    }
    // Write positions, snapping clusters to the site grid.
    for (int r = 0; r < nr; ++r) {
        for (const Cluster& c : clusters[r]) {
            double x = d.rows[r].x + std::round((c.x - d.rows[r].x) / sw) * sw;
            for (int k = c.first; k <= c.last; ++k) {
                Instance& inst = d.insts[rowCells[r][k]];
                inst.x = x;
                x += t.cells[inst.cell].width;
            }
        }
        // resolve any overlap introduced by snapping (push right, then left from the row end)
        auto& v = rowCells[r];
        std::sort(v.begin(), v.end(), [&](int a, int b) { return d.insts[a].x < d.insts[b].x; });
        for (size_t k = 1; k < v.size(); ++k) {
            const double end = d.insts[v[k - 1]].x + t.cells[d.insts[v[k - 1]].cell].width;
            if (d.insts[v[k]].x < end - 1e-9) d.insts[v[k]].x = end;
        }
        for (int k = (int)v.size() - 1; k >= 0; --k) {
            const double limit = k + 1 < (int)v.size() ? d.insts[v[k + 1]].x : x1(r);
            const double w = t.cells[d.insts[v[k]].cell].width;
            if (d.insts[v[k]].x + w > limit + 1e-9) d.insts[v[k]].x = limit - w;
        }
        for (int i : v) {
            d.insts[i].y = d.rows[r].y;
            d.insts[i].flip = d.rows[r].flip;
            d.insts[i].placed = true;
        }
    }
    const double hpwlLegal = d.hpwl();

    // Refinement: adjacent swaps and moves towards each cell's optimal region.
    RowMap rm(d);
    rm.build();
    size_t swaps = 0, moves = 0;
    for (int pass = 0; pass < 2; ++pass) {
        for (int r = 0; r < nr; ++r) {
            auto& v = rm.cells[r];
            for (size_t k = 0; k + 1 < v.size(); ++k) {
                const int a = v[k], b = v[k + 1];
                Instance& A = d.insts[a];
                Instance& B = d.insts[b];
                const double wa = t.cells[A.cell].width, wb = t.cells[B.cell].width;
                const double before = pairNetsHpwl(d, a, b);
                const double ax0 = A.x, bx0 = B.x;
                B.x = ax0;
                A.x = bx0 + wb - wa;
                if (A.x < B.x + wb - 1e-9) A.x = B.x + wb;
                if (A.x + wa > (k + 2 < v.size() ? d.insts[v[k + 2]].x : rm.rowX1(r)) + 1e-9) { A.x = ax0; B.x = bx0; continue; }
                if (pairNetsHpwl(d, a, b) < before - 1e-9) { std::swap(v[k], v[k + 1]); ++swaps; }
                else { A.x = ax0; B.x = bx0; }
            }
        }
        // move each cell to free space near the median of its nets' bounding boxes
        for (int i = 0; i < (int)d.insts.size(); ++i) {
            Instance& I = d.insts[i];
            if (I.fixed || !I.placed || I.filler) continue;
            std::vector<double> xs, ys;
            for (int n : I.conn) {
                if (n < 0) continue;
                double bx0 = 1e30, bx1 = -1e30, by0 = 1e30, by1 = -1e30;
                int cnt = 0;
                for (const PinRef& p : d.nets[n].pins) {
                    if (p.inst == i) continue;
                    const Point q = d.pinPos(p);
                    bx0 = std::min(bx0, q.x); bx1 = std::max(bx1, q.x); by0 = std::min(by0, q.y); by1 = std::max(by1, q.y);
                    ++cnt;
                }
                if (!cnt) continue;
                xs.push_back(bx0); xs.push_back(bx1); ys.push_back(by0); ys.push_back(by1);
            }
            if (xs.empty()) continue;
            std::nth_element(xs.begin(), xs.begin() + xs.size() / 2, xs.end());
            std::nth_element(ys.begin(), ys.begin() + ys.size() / 2, ys.end());
            const double w = t.cells[I.cell].width;
            const double tx = xs[xs.size() / 2] - 0.5 * w, ty = ys[ys.size() / 2] - 0.5 * h;
            if (std::fabs(tx - I.x) + std::fabs(ty - I.y) < 2 * h) continue;
            const int oldRow = rm.rowOf(I.y);
            const double before = instNetsHpwl(d, i);
            const double ox = I.x, oy = I.y;
            const bool oflip = I.flip;
            rm.remove(oldRow, i);
            const int tr = rm.rowOf(ty);
            bool done = false;
            for (int dr = 0; dr <= 1 && !done; ++dr)
                for (int sgn = -1; sgn <= 1 && !done; sgn += 2) {
                    const int r = tr + sgn * dr;
                    if (r < 0 || r >= nr || (dr == 0 && sgn > 0)) continue;
                    double gx;
                    if (!rm.findGap(r, tx, w, gx) || std::fabs(gx - tx) > 6 * h) continue;
                    I.x = gx;
                    I.y = d.rows[r].y;
                    I.flip = d.rows[r].flip;
                    if (instNetsHpwl(d, i) < before - 1e-9) { rm.insert(r, i); done = true; ++moves; }
                    else { I.x = ox; I.y = oy; I.flip = oflip; }
                }
            if (!done) rm.insert(oldRow, i);
        }
    }
    d.detailPlaced = true;
    std::ostringstream os;
    os.setf(std::ios::fixed);
    os.precision(1);
    os << "detailed_placement: legalised " << cells.size() - failed << " cells (Abacus), HPWL " << hpwlLegal << " -> "
       << d.hpwl() << " um after " << swaps << " swaps and " << moves << " moves";
    if (failed) os << ", " << failed << " cells could not be placed (core too full)";
    os << "\n";
    log += os.str();
    return failed == 0;
}

bool placeIncremental(Design& d, int inst, double x, double y) {
    RowMap rm(d);
    rm.build();
    const double w = d.tech->cells[d.insts[inst].cell].width;
    const int r0 = rm.rowOf(y);
    double bestCost = 1e300, bestX = 0;
    int bestRow = -1;
    for (int dr = 0; dr < (int)d.rows.size(); ++dr) {
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            const int r = r0 + sgn * dr;
            if (r < 0 || r >= (int)d.rows.size() || (dr == 0 && sgn > 0)) continue;
            double gx;
            if (!rm.findGap(r, x - 0.5 * w, w, gx)) continue;
            const double cost = std::fabs(gx + 0.5 * w - x) + std::fabs(d.rows[r].y - y);
            if (cost < bestCost) { bestCost = cost; bestX = gx; bestRow = r; }
        }
        if (bestRow >= 0 && dr * d.tech->rowHeight > bestCost) break;
    }
    if (bestRow < 0) return false;
    Instance& I = d.insts[inst];
    I.x = bestX;
    I.y = d.rows[bestRow].y;
    I.flip = d.rows[bestRow].flip;
    I.placed = true;
    return true;
}

void removeFillers(Design& d) {
    bool any = false;
    for (const Instance& i : d.insts) any = any || i.filler;
    if (!any) return;
    std::vector<Instance> keep;
    keep.reserve(d.insts.size());
    for (Instance& i : d.insts)
        if (!i.filler) keep.push_back(std::move(i));
    d.insts.swap(keep);
    d.instIndex.clear();
    for (int i = 0; i < (int)d.insts.size(); ++i) d.instIndex[d.insts[i].name] = i;
    d.rebuildConnectivity();
}

size_t insertFillers(Design& d) {
    removeFillers(d);
    const Technology& t = *d.tech;
    RowMap rm(d);
    rm.build();
    std::vector<int> fills; // FILL cells by decreasing width
    for (int w : {16, 8, 4, 2, 1}) {
        const int c = t.findCell("FILL_X" + std::to_string(w));
        if (c >= 0) fills.push_back(c);
    }
    size_t count = 0;
    for (int r = 0; r < (int)d.rows.size(); ++r) {
        double cur = rm.rowX0(r);
        auto fillTo = [&](double end) {
            int sites = (int)std::floor((end - cur) / t.siteWidth + 1e-6);
            for (int c : fills) {
                while (sites >= t.cells[c].widthSites) {
                    const int i = d.addInstance("FILLER_" + std::to_string(r) + "_" + std::to_string(count), c);
                    Instance& I = d.insts[i];
                    I.x = cur;
                    I.y = d.rows[r].y;
                    I.flip = d.rows[r].flip;
                    I.placed = true;
                    I.filler = true;
                    cur += t.cells[c].width;
                    sites -= t.cells[c].widthSites;
                    ++count;
                }
            }
        };
        for (int i : rm.cells[r]) {
            fillTo(d.insts[i].x);
            cur = std::max(cur, d.insts[i].x + t.cells[d.insts[i].cell].width);
        }
        fillTo(rm.rowX1(r));
    }
    return count;
}

size_t checkPlacement(const Design& d, std::string& log) {
    const Technology& t = *d.tech;
    size_t bad = 0, unplaced = 0;
    std::vector<std::vector<int>> rows(d.rows.size());
    for (int i = 0; i < (int)d.insts.size(); ++i) {
        const Instance& I = d.insts[i];
        if (!I.placed) { ++unplaced; continue; }
        const double fr = (I.y - d.core.y0) / t.rowHeight;
        const int r = (int)std::floor(fr + 0.5);
        if (std::fabs(fr - r) > 1e-6 || r < 0 || r >= (int)d.rows.size()) { ++bad; continue; }
        const double fs = (I.x - d.rows[r].x) / t.siteWidth;
        if (std::fabs(fs - std::round(fs)) > 1e-6 || I.x < d.core.x0 - 1e-6 || I.x + t.cells[I.cell].width > d.core.x1 + 1e-6) ++bad;
        rows[r].push_back(i);
    }
    for (auto& v : rows) {
        std::sort(v.begin(), v.end(), [&](int a, int b) { return d.insts[a].x < d.insts[b].x; });
        for (size_t k = 1; k < v.size(); ++k)
            if (d.insts[v[k]].x < d.insts[v[k - 1]].x + t.cells[d.insts[v[k - 1]].cell].width - 1e-6) ++bad;
    }
    log += "check_placement: " + std::to_string(bad) + " violations, " + std::to_string(unplaced) + " unplaced\n";
    return bad + unplaced;
}

} // namespace circuit
