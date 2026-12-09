#!/usr/bin/env python3
"""
validate_obj.py - checker for armour-simulator OBJ files (no Blender needed).

Usage:
    python validate_obj.py maus_full.obj [--selfcheck] [--overlap H] [--quiet]

(Copy of assets/tanks/t34/validate_obj.py, adapted for the Maus: densities taken from
src/core/Materials.cpp including Copper (OFHC), Lead and Tyre (homogenized); the hull
prefixes used for the z-centring check; and a required one-shell-per-object check.)

Per object (one `o <name>` block) it reports:
    triangle count, watertightness (every edge shared by exactly two triangles
    and traversed once in each direction = closed, consistently oriented,
    edge-manifold), pinched (non-manifold) vertices, number of shells,
    signed volume (must be > 0, i.e. outward normals), material (usemtl) and
    mass = volume * density.
Then totals, mass per material, the overall bounding box and the axis
convention checks used by the importer (Y up, front = -Z, x centred, ground
at y = 0, gun muzzle has the most negative z).

Optional checks (need numpy):
    --selfcheck   segment/triangle test for self-intersections inside each object
    --overlap H   column ("voxel") check with spacing H metres: rays are cast
                  along X, Y and Z through every object, which (a) gives an
                  independent inside/outside volume estimate per object (the
                  same parity rule a voxeliser uses) and (b) measures the
                  interpenetration volume of every pair of objects.  Touching
                  faces give zero overlap.

Exit status is 1 if any required check fails.
"""
import argparse
import math
import os
import sys
from collections import defaultdict

# Simulator material names -> density (kg/m^3), as in src/core/Materials.cpp.
DENSITY = {
    "RHA Steel": 7850.0,
    "Cast Armour Steel": 7850.0,
    "High-Hardness Steel": 7850.0,
    "Mild Steel": 7850.0,
    "Aluminium 6061-T6": 2700.0,
    "Aluminium 7039": 2770.0,
    "Copper (OFHC)": 8960.0,
    "Lead": 11340.0,
    "Tyre (homogenized)": 950.0,
    "Gasoline": 740.0,
    "Water": 1000.0,
}

HULL_PREFIXES = ("UFP", "LFP", "Hull", "Floor")


# --------------------------------------------------------------------------- parsing
def parse_mtl(path):
    names = []
    try:
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("newmtl "):
                    names.append(line[7:].strip())
    except OSError:
        return None
    return names


def parse_obj(path):
    verts = []
    objects = []
    mtllibs = []
    cur = None
    cur_mtl = None

    def ensure_obj():
        nonlocal cur
        if cur is None:
            cur = {"name": "<unnamed>", "tris": [], "mtls": [], "faces_raw": 0}
            objects.append(cur)
        return cur

    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("v "):
                p = line.split()
                verts.append((float(p[1]), float(p[2]), float(p[3])))
            elif line.startswith("o "):
                cur = {"name": line[2:].strip(), "tris": [], "mtls": [], "faces_raw": 0}
                objects.append(cur)
                if cur_mtl is not None:
                    pass  # material state carries over in OBJ, but we record per usemtl below
            elif line.startswith("usemtl "):
                cur_mtl = line[7:].strip()
                o = ensure_obj()
                if cur_mtl not in o["mtls"]:
                    o["mtls"].append(cur_mtl)
            elif line.startswith("mtllib "):
                mtllibs.append(line[7:].strip())
            elif line.startswith("f "):
                o = ensure_obj()
                if not o["mtls"] and cur_mtl is not None:
                    o["mtls"].append(cur_mtl)
                idx = []
                for tok in line.split()[1:]:
                    i = int(tok.split("/")[0])
                    idx.append(i - 1 if i > 0 else len(verts) + i)
                o["faces_raw"] += 1
                for k in range(1, len(idx) - 1):  # fan triangulation
                    o["tris"].append((idx[0], idx[k], idx[k + 1]))
    return verts, objects, mtllibs


# --------------------------------------------------------------------------- geometry
def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def analyse(verts, obj):
    tris = obj["tris"]
    res = {"name": obj["name"], "tris": len(tris), "mtls": obj["mtls"]}
    used = sorted({i for t in tris for i in t})
    if not used:
        res.update(watertight=False, volume=0.0, area=0.0, bbox=None, boundary=0,
                   nonmanifold=0, orient=0, degenerate=0, pinched=0, shells=0)
        return res
    und = defaultdict(int)
    dirc = defaultdict(int)
    degenerate = 0
    area = 0.0
    vol6 = 0.0
    o = verts[used[0]]
    for a, b, c in tris:
        if a == b or b == c or a == c:
            degenerate += 1
        pa, pb, pc = _sub(verts[a], o), _sub(verts[b], o), _sub(verts[c], o)
        cr = _cross(_sub(pb, pa), _sub(pc, pa))
        ar = 0.5 * math.sqrt(_dot(cr, cr))
        if ar < 1e-12:
            degenerate += 1
        area += ar
        vol6 += _dot(pa, _cross(pb, pc))
        for e0, e1 in ((a, b), (b, c), (c, a)):
            und[(e0, e1) if e0 < e1 else (e1, e0)] += 1
            dirc[(e0, e1)] += 1
    boundary = sum(1 for n in und.values() if n == 1)
    nonman = sum(1 for n in und.values() if n > 2)
    orient = sum(1 for (e, n) in dirc.items() if n > 1)
    # pinched vertices: incident triangles around a vertex must form one fan
    vt = defaultdict(list)
    for ti, t in enumerate(tris):
        for v in t:
            vt[v].append(ti)
    pinched = 0
    for v, tl in vt.items():
        if len(tl) < 3:
            pinched += 1
            continue
        # union triangles that share an edge through v
        parent = {t: t for t in tl}

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        by_other = defaultdict(list)
        for t in tl:
            for w in tris[t]:
                if w != v:
                    by_other[w].append(t)
        for lst in by_other.values():
            for t in lst[1:]:
                ra, rb = find(lst[0]), find(t)
                if ra != rb:
                    parent[ra] = rb
        if len({find(t) for t in tl}) != 1:
            pinched += 1
    # shells (connected components through shared vertices)
    parent = {v: v for v in used}

    def findv(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for a, b, c in tris:
        ra, rb, rc = findv(a), findv(b), findv(c)
        parent[rb] = ra
        parent[findv(c)] = ra
    shells = len({findv(v) for v in used})
    xs = [verts[i][0] for i in used]
    ys = [verts[i][1] for i in used]
    zs = [verts[i][2] for i in used]
    res.update(
        watertight=(boundary == 0 and nonman == 0 and orient == 0),
        boundary=boundary, nonmanifold=nonman, orient=orient,
        degenerate=degenerate, pinched=pinched, shells=shells,
        volume=vol6 / 6.0, area=area,
        bbox=((min(xs), min(ys), min(zs)), (max(xs), max(ys), max(zs))),
    )
    return res


# --------------------------------------------------------------------------- numpy checks
def self_intersections(np, verts, tris):
    """Count (edge, triangle) proper crossings for triangles not sharing a vertex."""
    V = np.asarray(verts, dtype=np.float64)
    T = np.asarray(tris, dtype=np.int64)
    used = np.unique(T)
    remap = -np.ones(len(V), dtype=np.int64)
    remap[used] = np.arange(len(used))
    V = V[used]
    T = remap[T]
    E = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    E.sort(axis=1)
    E = np.unique(E, axis=0)
    P0, P1, P2 = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    tmin = np.minimum(np.minimum(P0, P1), P2)
    tmax = np.maximum(np.maximum(P0, P1), P2)
    e1 = P1 - P0
    e2 = P2 - P0
    hits = 0
    for a, b in E:
        A, B = V[a], V[b]
        lo = np.minimum(A, B)
        hi = np.maximum(A, B)
        m = np.all(tmax >= lo - 1e-9, axis=1) & np.all(tmin <= hi + 1e-9, axis=1)
        m &= ~np.any((T == a) | (T == b), axis=1)
        idx = np.nonzero(m)[0]
        if idx.size == 0:
            continue
        d = B - A
        pv = np.cross(d, e2[idx])
        det = np.einsum("ij,ij->i", e1[idx], pv)
        ok = np.abs(det) > 1e-14
        if not ok.any():
            continue
        idx, pv, det = idx[ok], pv[ok], det[ok]
        inv = 1.0 / det
        tv = A - P0[idx]
        u = np.einsum("ij,ij->i", tv, pv) * inv
        qv = np.cross(tv, e1[idx])
        v = (qv @ d) * inv
        t = np.einsum("ij,ij->i", e2[idx], qv) * inv
        eps = 1e-7
        h = (u > eps) & (v > eps) & (u + v < 1 - eps) & (t > eps) & (t < 1 - eps)
        hits += int(h.sum())
    return hits


class Columns:
    """Ray-parity columns of one object along one axis (spacing h)."""

    OFFS = (0.000317, 0.000219, 0.000131)  # irrational-ish grid offsets

    def __init__(self, np, verts, tris, axis, h):
        self.np = np
        a = axis
        b, c = [(1, 2), (0, 2), (0, 1)][axis]
        V = np.asarray(verts, dtype=np.float64)
        T = np.asarray(tris, dtype=np.int64)
        P = V[T]  # (m,3,3)
        ob, oc = self.OFFS[b], self.OFFS[c]
        keys_l, xs_l = [], []
        for tri in P:
            pb, pc, pa = tri[:, b], tri[:, c], tri[:, a]
            det = (pb[1] - pb[0]) * (pc[2] - pc[0]) - (pb[2] - pb[0]) * (pc[1] - pc[0])
            if abs(det) < 1e-16:
                continue
            j0 = math.ceil((pb.min() - ob) / h - 0.5)
            j1 = math.floor((pb.max() - ob) / h - 0.5)
            k0 = math.ceil((pc.min() - oc) / h - 0.5)
            k1 = math.floor((pc.max() - oc) / h - 0.5)
            if j1 < j0 or k1 < k0:
                continue
            J, K = np.meshgrid(np.arange(j0, j1 + 1), np.arange(k0, k1 + 1), indexing="ij")
            J = J.ravel()
            K = K.ravel()
            yb = (J + 0.5) * h + ob
            zc = (K + 0.5) * h + oc
            # barycentric weights of vertices 0, 1, 2 (sub-triangle areas opposite each vertex)
            w0 = ((pb[1] - yb) * (pc[2] - zc) - (pb[2] - yb) * (pc[1] - zc)) / det
            w1 = ((pb[2] - yb) * (pc[0] - zc) - (pb[0] - yb) * (pc[2] - zc)) / det
            w2 = 1.0 - w0 - w1
            ins = (w0 > 0) & (w1 > 0) & (w2 > 0)
            if not ins.any():
                continue
            x = w0[ins] * pa[0] + w1[ins] * pa[1] + w2[ins] * pa[2]
            keys_l.append(J[ins].astype(np.int64) * 4000003 + K[ins].astype(np.int64))
            xs_l.append(x)
        self.h = h
        self.odd = 0
        if not keys_l:
            self.keys = np.zeros(0, dtype=np.int64)
            self.starts = np.zeros(1, dtype=np.int64)
            self.x = np.zeros(0)
            return
        keys = np.concatenate(keys_l)
        xs = np.concatenate(xs_l)
        order = np.lexsort((xs, keys))
        keys, xs = keys[order], xs[order]
        uk, st, cnt = np.unique(keys, return_index=True, return_counts=True)
        oddm = (cnt % 2) == 1
        self.odd = int(oddm.sum())
        keep = ~oddm
        # drop odd columns (ray grazed an edge / open mesh)
        sel = np.repeat(keep, cnt)
        keys, xs = keys[sel], xs[sel]
        uk, st = np.unique(keys, return_index=True)
        self.keys = uk
        self.starts = np.append(st, len(xs))
        self.x = xs

    def volume(self):
        x = self.x
        return float((x[1::2] - x[0::2]).sum()) * self.h * self.h

    def intervals(self, i):
        s, e = self.starts[i], self.starts[i + 1]
        return self.x[s:e]


def overlap_volume(np, ca, cb):
    common, ia, ib = np.intersect1d(ca.keys, cb.keys, assume_unique=True, return_indices=True)
    total = 0.0
    for i, j in zip(ia, ib):
        xa = ca.intervals(i)
        xb = cb.intervals(j)
        for p in range(0, len(xa), 2):
            a0, a1 = xa[p], xa[p + 1]
            for q in range(0, len(xb), 2):
                lo = max(a0, xb[q])
                hi = min(a1, xb[q + 1])
                if hi > lo:
                    total += hi - lo
    return total * ca.h * ca.h


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("obj")
    ap.add_argument("--selfcheck", action="store_true", help="self-intersection test (numpy)")
    ap.add_argument("--overlap", type=float, default=0.0, metavar="H",
                    help="column spacing in metres for inside-volume + overlap check (numpy), e.g. 0.01")
    ap.add_argument("--quiet", action="store_true", help="only print failures and the summary")
    args = ap.parse_args()

    verts, objects, mtllibs = parse_obj(args.obj)
    base = os.path.dirname(os.path.abspath(args.obj))
    mtl_names = set()
    mtl_ok = True
    for lib in mtllibs:
        names = parse_mtl(os.path.join(base, lib))
        if names is None:
            print(f"ERROR: mtllib '{lib}' not found")
            mtl_ok = False
        else:
            mtl_names.update(names)

    print(f"File: {args.obj}")
    print(f"Vertices: {len(verts)}  Objects: {len(objects)}  mtllib: {', '.join(mtllibs) or '-'}")
    results = [analyse(verts, o) for o in objects]

    failures = []
    names_seen = defaultdict(int)
    hdr = f"{'object':40s} {'mat':18s} {'tris':>6s} {'wt':>3s} {'shl':>3s} {'volume m3':>11s} {'mass kg':>10s}"
    if not args.quiet:
        print()
        print(hdr)
        print("-" * len(hdr))
    total_mass = 0.0
    total_vol = 0.0
    total_tris = 0
    by_mat = defaultdict(lambda: [0.0, 0.0, 0])
    for r in results:
        names_seen[r["name"]] += 1
        problems = []
        mat = r["mtls"][0] if r["mtls"] else None
        if len(r["mtls"]) != 1:
            problems.append(f"{len(r['mtls'])} materials")
        if mat not in DENSITY:
            problems.append(f"unknown material '{mat}'")
        elif mtl_names and mat not in mtl_names:
            problems.append(f"material '{mat}' not in .mtl")
        if not r["watertight"]:
            problems.append(f"NOT watertight (boundary {r['boundary']}, non-manifold {r['nonmanifold']}, "
                            f"orientation {r['orient']})")
        if r["volume"] <= 0:
            problems.append(f"signed volume {r['volume']:.6g} <= 0 (inward normals?)")
        if r["degenerate"]:
            problems.append(f"{r['degenerate']} degenerate triangles")
        if r["pinched"]:
            problems.append(f"{r['pinched']} pinched vertices")
        if r["shells"] != 1:
            problems.append(f"{r['shells']} shells (must be exactly one)")
        dens = DENSITY.get(mat, 0.0)
        mass = r["volume"] * dens
        r["mass"] = mass
        total_mass += mass
        total_vol += r["volume"]
        total_tris += r["tris"]
        bm = by_mat[mat]
        bm[0] += r["volume"]
        bm[1] += mass
        bm[2] += 1
        if not args.quiet:
            print(f"{r['name'][:40]:40s} {str(mat)[:18]:18s} {r['tris']:6d} {'yes' if r['watertight'] else 'NO':>3s} "
                  f"{r['shells']:3d} {r['volume']:11.5f} {mass:10.1f}")
        for p in problems:
            failures.append(f"{r['name']}: {p}")
    for n, c in names_seen.items():
        if c > 1:
            failures.append(f"object name '{n}' used {c} times")
    if not mtl_ok:
        failures.append("missing .mtl library")

    # bounding box & axis checks
    allb = [r["bbox"] for r in results if r["bbox"]]
    mn = tuple(min(b[0][i] for b in allb) for i in range(3))
    mx = tuple(max(b[1][i] for b in allb) for i in range(3))
    print()
    print("Mass by material:")
    for m, (v, ms, n) in sorted(by_mat.items(), key=lambda kv: -kv[1][1]):
        print(f"  {str(m):20s} {n:3d} objects  {v:9.4f} m3  {ms/1000:8.3f} t")
    print(f"TOTAL: {len(results)} objects, {total_tris} triangles, volume {total_vol:.4f} m3, "
          f"mass {total_mass:.1f} kg = {total_mass/1000:.3f} t")
    print(f"Bounding box min ({mn[0]:.4f}, {mn[1]:.4f}, {mn[2]:.4f})  max ({mx[0]:.4f}, {mx[1]:.4f}, {mx[2]:.4f})")
    print(f"Size  x {mx[0]-mn[0]:.4f}  y {mx[1]-mn[1]:.4f}  z {mx[2]-mn[2]:.4f} m")

    print()
    print("Axis convention checks (Y up, front = -Z, centreline x = 0, ground y = 0):")
    cx = 0.5 * (mn[0] + mx[0])
    ok_x = abs(cx) < 0.005
    print(f"  bbox x-centre = {cx:+.4f} m  -> {'OK' if ok_x else 'FAIL'}")
    has_tracks = any(r["name"].lower().startswith("track_") for r in results)   # not "HullTrackGuard"
    has_gun = any(k in r["name"].lower() for r in results for k in ("barrel", "muzzle"))
    if has_tracks:
        ok_y = abs(mn[1]) < 0.001
        print(f"  min y = {mn[1]:+.5f} m (track ground contact) -> {'OK' if ok_y else 'FAIL'}")
    else:
        ok_y = True
        print(f"  min y = {mn[1]:+.5f} m (no track objects in this file; ground check skipped - "
              f"subset of the full model in the same frame)")
    minz_obj = min((r for r in results if r["bbox"]), key=lambda r: r["bbox"][0][2])
    gunlike = any(k in minz_obj["name"].lower() for k in ("barrel", "gun", "muzzle"))
    if has_gun:
        print(f"  most negative z = {minz_obj['bbox'][0][2]:+.4f} m in '{minz_obj['name']}' -> "
              f"{'OK (gun muzzle is foremost)' if gunlike else 'FAIL (gun muzzle should be foremost)'}")
    else:
        gunlike = True
        print(f"  most negative z = {minz_obj['bbox'][0][2]:+.4f} m in '{minz_obj['name']}' "
              f"(no gun barrel in this file; muzzle check skipped)")
    hull = [r for r in results if r["bbox"] and r["name"].startswith(HULL_PREFIXES)]
    ok_z = True
    if hull:
        hz0 = min(r["bbox"][0][2] for r in hull)
        hz1 = max(r["bbox"][1][2] for r in hull)
        hc = 0.5 * (hz0 + hz1)
        ok_z = abs(hc) < 0.05
        print(f"  hull z-extent {hz0:+.4f} .. {hz1:+.4f} (length {hz1-hz0:.4f}), centre {hc:+.4f} -> "
              f"{'OK' if ok_z else 'FAIL'}")
        top = max(r["bbox"][1][1] for r in hull)
        print(f"  hull max y {top:.4f}; overall max y {mx[1]:.4f} (should be the turret/cupola)")
    if not (ok_x and ok_y and gunlike and ok_z):
        failures.append("axis convention check failed")

    # optional numpy checks
    if args.selfcheck or args.overlap > 0:
        try:
            import numpy as np
        except ImportError:
            np = None
            print("\nnumpy not available: skipping --selfcheck/--overlap")
        if np is not None and args.selfcheck:
            print("\nSelf-intersection check (edge/triangle crossings):")
            bad = 0
            for o, r in zip(objects, results):
                n = self_intersections(np, verts, o["tris"])
                if n:
                    bad += 1
                    failures.append(f"{r['name']}: {n} self-intersecting edge/triangle pairs")
                    print(f"  {r['name']}: {n} crossings")
            print(f"  {len(objects) - bad}/{len(objects)} objects free of self-intersections")
        if np is not None and args.overlap > 0:
            h = args.overlap
            print(f"\nColumn check, spacing {h} m (rays along X, Y, Z):")
            cols = []
            worst_dev = 0.0
            for o, r in zip(objects, results):
                cs = [Columns(np, verts, o["tris"], ax, h) for ax in range(3)]
                cols.append(cs)
                odd = sum(c.odd for c in cs)
                # most accurate axis = the one with the most columns
                best = max(cs, key=lambda c: len(c.keys))
                vcol = best.volume()
                dev = (vcol - r["volume"]) / r["volume"] if r["volume"] > 0 else float("inf")
                worst_dev = max(worst_dev, abs(dev))
                if odd or abs(dev) > 0.05:
                    print(f"  {r['name']}: column volume {vcol:.5f} vs signed {r['volume']:.5f} "
                          f"({dev*100:+.1f}%), odd columns {odd}")
            print(f"  worst inside-volume deviation vs signed volume: {worst_dev*100:.2f}% "
                  f"(column sampling error at h={h})")
            pairs = []
            for i in range(len(results)):
                bi = results[i]["bbox"]
                for j in range(i + 1, len(results)):
                    bj = results[j]["bbox"]
                    if any(bi[1][k] <= bj[0][k] or bj[1][k] <= bi[0][k] for k in range(3)):
                        continue
                    ov = max(overlap_volume(np, cols[i][ax], cols[j][ax]) for ax in range(3))
                    if ov > 0:
                        pairs.append((ov, results[i]["name"], results[j]["name"]))
            pairs.sort(reverse=True)
            noise = [p for p in pairs if p[0] <= 1e-8]       # <= 0.01 cm3: touching faces, float noise
            pairs = [p for p in pairs if p[0] > 1e-8]
            tot = sum(p[0] for p in pairs)
            print(f"  overlapping pairs (> 0.01 cm3): {len(pairs)}, total overlap volume {tot*1e6:.2f} cm3 "
                  f"({len(noise)} more touching pairs at float-noise level)")
            for ov, a, b in pairs[:25]:
                print(f"    {ov*1e6:10.2f} cm3  {a}  <->  {b}")
            big = [p for p in pairs if p[0] > 1e-4]
            if big:
                print(f"  WARNING: {len(big)} pairs overlap by more than 100 cm3")

    print()
    if failures:
        print(f"FAILED ({len(failures)} problems):")
        for f in failures[:200]:
            print("  - " + f)
        sys.exit(1)
    print("PASSED: every object is a single closed, consistently oriented, edge-manifold shell with positive "
          "volume and a valid simulator material; axis convention OK.")


if __name__ == "__main__":
    main()
