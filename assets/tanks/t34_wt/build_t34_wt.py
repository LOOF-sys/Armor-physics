"""
build_t34_wt.py - US Heavy Tank T34, built from the War Thunder visual model as closed armour solids.

    python build_t34_wt.py [--h 0.006] [--tol 0.0005] [--only hull,turret,parts] [--preview]

Input:  source/t34_wt.gltf + .bin (geometry of the War Thunder T34 model, textures stripped).
Tools:  tools/shellgen/build/Release/ShellGen.exe (build: see tools/shellgen/CMakeLists.txt);
        Blender 5.x only for --preview renders.
Output: t34_wt_full.obj/.mtl, t34_wt_armor_only.obj/.mtl, parts.csv, build_report.json,
        preview_*.png (with --preview).

The visual model is a skin, not an armour model: the hull is one closed outer surface, the
turret a hollow casting whose wall thickness is only approximate. So the armour is rebuilt from
the outer skin with the sourced plate thicknesses (ARMOR.md): every triangle of the skin is
assigned to a plate region by its orientation and position, and ShellGen fills everything inside
the skin that is within that plate's thickness of its nearest skin face (see ShellGen.cpp). Plates
therefore follow the War Thunder shape exactly on the outside and are exactly as thick as the
sources say. Running gear, mantlet, breech, recoil cylinders and machine guns are the model's own
closed parts; the barrel and track are rebuilt (tube with a 120 mm bore, solid band on the
model's track path) because the model's versions are open surfaces.

Frames. The glTF meshes are Z-up with the front at -Y and the vehicle's right at -X ("raw").
The simulator frame (same as assets/tanks/t34): metres, +Y up, front faces -Z, +X = the tank's
right, x = 0 on the centreline, y = 0 at track ground contact, hull centred on z = 0. The map
raw -> sim is (x, y, z) -> (-x, z - z_ground, y - y_hull_centre), a proper rotation, so winding
and closedness are preserved.
"""
import argparse
import json
import math
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SHELLGEN = os.path.join(REPO, "tools", "shellgen", "build", "Release", "ShellGen.exe")
BLENDER = r"C:\Program Files\Blender Foundation\Blender 5.2\blender.exe"
WORK = os.path.join(HERE, "build")

RHA, CAST, MILD, ALU, FUEL, HHS = ("RHA Steel", "Cast Armour Steel", "Mild Steel", "Aluminium 6061-T6", "Gasoline",
                                   "High-Hardness Steel")
DENSITY = {RHA: 7850.0, CAST: 7850.0, MILD: 7850.0, ALU: 2700.0, FUEL: 740.0, HHS: 7850.0}
PREVIEW_RGB = {RHA: (0.30, 0.42, 0.20), CAST: (0.86, 0.50, 0.16), MILD: (0.36, 0.36, 0.40), ALU: (0.55, 0.72, 0.95),
               FUEL: (0.90, 0.12, 0.12), HHS: (0.62, 0.30, 0.55)}


# ============================================================================ glTF + mesh helpers
def load_gltf(path):
    g = json.load(open(path))
    base = os.path.dirname(path)
    buf = np.fromfile(os.path.join(base, g["buffers"][0]["uri"]), dtype=np.uint8)
    ct = {5121: np.uint8, 5123: np.uint16, 5125: np.uint32, 5126: np.float32}
    nc = {"SCALAR": 1, "VEC2": 2, "VEC3": 3, "VEC4": 4}

    def acc(i):
        a = g["accessors"][i]
        bv = g["bufferViews"][a["bufferView"]]
        dt = np.dtype(ct[a["componentType"]])
        n = nc[a["type"]]
        off = bv.get("byteOffset", 0) + a.get("byteOffset", 0)
        stride = bv.get("byteStride", 0) or dt.itemsize * n
        rows = np.lib.stride_tricks.as_strided(buf[off:], shape=(a["count"], dt.itemsize * n), strides=(stride, 1))
        return np.frombuffer(rows.copy().tobytes(), dtype=dt).reshape(a["count"], n) if n > 1 else \
            np.frombuffer(rows.copy().tobytes(), dtype=dt)

    meshes = []
    for m in g["meshes"]:
        p = m["primitives"][0]
        meshes.append((acc(p["attributes"]["POSITION"]).astype(np.float64), acc(p["indices"]).astype(np.int64).reshape(-1, 3)))
    return meshes


def weld(v, t, tol=1e-5):
    key = np.round(v / tol).astype(np.int64)
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.reshape(-1)
    nv = np.zeros((len(uniq), 3))
    nv[inv] = v
    return nv, inv[t]


def components(nv, t):
    parent = np.arange(len(nv))

    def find(x):
        r = x
        while parent[r] != r:
            r = parent[r]
        while parent[x] != r:
            parent[x], x = r, parent[x]
        return r

    for a, b, c in t:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra
        ra, rc = find(a), find(c)
        if ra != rc:
            parent[rc] = ra
    roots = np.array([find(x) for x in range(len(nv))])
    _, lab = np.unique(roots[t[:, 0]], return_inverse=True)
    return lab.reshape(-1)


def tri_normals(v, t):
    n = np.cross(v[t[:, 1]] - v[t[:, 0]], v[t[:, 2]] - v[t[:, 0]])
    a = np.linalg.norm(n, axis=1)
    return n / np.maximum(a, 1e-30)[:, None], 0.5 * a


def signed_volume(v, t):
    return float(np.einsum("ij,ij->i", v[t[:, 0]], np.cross(v[t[:, 1]], v[t[:, 2]])).sum() / 6.0)


def boundary_loops(t):
    """Loops of boundary half-edges (u->v with no v->u), each as a vertex list in half-edge order."""
    he = set()
    for a, b, c in t:
        he.update(((a, b), (b, c), (c, a)))
    bnd = [(u, v) for (u, v) in he if (v, u) not in he]
    nxt = defaultdict(list)
    for u, v in bnd:
        nxt[u].append(v)
    used, loops = set(), []
    for u, v in bnd:
        if (u, v) in used:
            continue
        loop, cur = [u], (u, v)
        while cur not in used:
            used.add(cur)
            loop.append(cur[1])
            cand = [w for w in nxt[cur[1]] if (cur[1], w) not in used]
            if not cand:
                break
            cur = (cur[1], cand[0])
        if len(loop) > 3 and loop[0] == loop[-1]:
            loops.append(loop[:-1])
    return loops


def fill_holes(v, t):
    """Closes every boundary loop with a fan from its centroid (orientation follows the mesh).
    Returns (v, t, fan_info) where fan_info lists (first_tri, n_tris, centroid, normal, size) per loop."""
    loops = boundary_loops(t)
    v = list(map(tuple, v))
    new_t, info = [], []
    for loop in loops:
        pts = np.array([v[i] for i in loop])
        c = pts.mean(0)
        ci = len(v)
        v.append(tuple(c))
        first = len(t) + len(new_t)
        for k in range(len(loop)):
            a, b = loop[k], loop[(k + 1) % len(loop)]
            new_t.append((b, a, ci))  # reverse of the boundary half-edge a->b
        # loop normal (Newell) pointing out of the closed surface
        n = np.zeros(3)
        for k in range(len(loop)):
            p, q = pts[k], pts[(k + 1) % len(loop)]
            n += np.cross(p, q)
        n = -n / max(np.linalg.norm(n), 1e-30)
        info.append(dict(first=first, count=len(loop), centroid=c, normal=n, size=pts.max(0) - pts.min(0)))
    v = np.array(v)
    t = np.vstack([t, np.array(new_t, dtype=np.int64).reshape(-1, 3)]) if new_t else t
    return v, t, info


def mesh_component(meshes, mi, rank=0):
    v, t = weld(*meshes[mi])
    lab = components(v, t)
    _, ar = tri_normals(v, t)
    order = np.argsort(-np.bincount(lab, weights=ar))
    t = t[lab == order[rank]]
    used = np.unique(t)
    remap = -np.ones(len(v), dtype=np.int64)
    remap[used] = np.arange(len(used))
    return v[used], remap[t]


def closed_mesh(v, t):
    """Fill holes and orient outward (positive volume). Returns None if hopeless."""
    v, t, _ = fill_holes(v, t)
    vol = signed_volume(v, t)
    if vol < 0:
        t = t[:, [0, 2, 1]]
        vol = -vol
    return v, t, vol


def major_facets(v, t, min_area=0.2, ang=1.0 / 30, off=0.02):
    """Mask of triangles that belong to a planar facet (same plane, edge-connected) of at least min_area."""
    n, a = tri_normals(v, t)
    c = (v[t[:, 0]] + v[t[:, 1]] + v[t[:, 2]]) / 3
    key = np.concatenate([np.round(n / ang), np.round((n * c).sum(1, keepdims=True) / off)], 1).astype(np.int64)
    # union-find over triangles sharing an edge with the same plane key
    parent = np.arange(len(t))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    edge = {}
    for i, (p, q, r) in enumerate(t):
        for e in ((p, q), (q, r), (r, p)):
            k = (min(e), max(e))
            if k in edge:
                j = edge[k]
                if (key[i] == key[j]).all():
                    parent[find(i)] = find(j)
            else:
                edge[k] = i
    roots = np.array([find(i) for i in range(len(t))])
    area = defaultdict(float)
    for i, r in enumerate(roots):
        area[r] += a[i]
    return np.array([area[r] >= min_area for r in roots])


def split_by_plane(v, t, axis, value):
    """Cuts every triangle that crosses the plane p[axis] = value into pieces on either side
    (shared cut points, so the surface stays closed). Returns (verts, tris, parent index)."""
    v = [tuple(p) for p in v]
    cut = {}

    def cpt(a, b):
        k = (min(a, b), max(a, b))
        if k not in cut:
            A, B = np.array(v[a]), np.array(v[b])
            s = (value - A[axis]) / (B[axis] - A[axis])
            P = A + s * (B - A)
            P[axis] = value
            cut[k] = len(v)
            v.append(tuple(P))
        return cut[k]
    out, par = [], []
    eps = 1e-9
    for i, tri in enumerate(t):
        d = [v[k][axis] - value for k in tri]
        side = [0 if abs(x) < eps else (1 if x > 0 else -1) for x in d]
        if not (1 in side and -1 in side):
            out.append(tuple(tri)); par.append(i); continue
        # rotate so the lone vertex (alone on its side) comes first
        for r in range(3):
            a, b, c = tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]
            sa, sb, sc = side[r], side[(r + 1) % 3], side[(r + 2) % 3]
            if sb == 0 and sa * sc < 0:      # plane through vertex b
                m = cpt(c, a)
                out += [(a, b, m), (b, c, m)]; par += [i, i]; break
            if sa != 0 and sb == -sa and sc == -sa:
                ab, ca = cpt(a, b), cpt(c, a)
                out += [(a, ab, ca), (ab, b, c), (ab, c, ca)]; par += [i, i, i]; break
    return np.array(v), np.array(out, dtype=np.int64), np.array(par, dtype=np.int64)


def subdivide(v, t, max_edge):
    """Longest-edge bisection until every edge is shorter than max_edge (T-junctions are fine:
    split points lie exactly on the parent edge). Returns (verts, tris, parent index per tri)."""
    v = np.asarray(v, float)
    t = np.asarray(t, np.int64)
    par = np.arange(len(t))
    while True:
        e = np.stack([np.linalg.norm(v[t[:, (k + 1) % 3]] - v[t[:, k]], axis=1) for k in range(3)], 1)
        k = np.argmax(e, 1)
        big = e[np.arange(len(t)), k] > max_edge
        if not big.any():
            return v, t, par
        tb, kb = t[big], k[big]
        a = tb[np.arange(len(tb)), kb]
        b = tb[np.arange(len(tb)), (kb + 1) % 3]
        c = tb[np.arange(len(tb)), (kb + 2) % 3]
        m = len(v) + np.arange(len(tb))
        v = np.vstack([v, (v[a] + v[b]) / 2])
        t = np.vstack([t[~big], np.stack([a, m, c], 1), np.stack([m, b, c], 1)])
        par = np.concatenate([par[~big], par[big], par[big]])


def nearest_triangle(points, v, t):
    """Index into t of the triangle nearest to each point (exact point-triangle distance)."""
    A, B, C = v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]
    lo = np.minimum(np.minimum(A, B), C)
    hi = np.maximum(np.maximum(A, B), C)
    out = np.zeros(len(points), dtype=np.int64)
    for k, p in enumerate(points):
        # prune with the distance to each triangle's bounding box
        gap = np.maximum(np.maximum(lo - p, p - hi), 0)
        bd = (gap ** 2).sum(1)
        cand = np.where(bd <= np.partition(bd, min(8, len(bd) - 1))[min(8, len(bd) - 1)] + 0.25)[0]
        d = point_tri_dist2(p, A[cand], B[cand], C[cand])
        out[k] = cand[int(np.argmin(d))]
    return out


def point_tri_dist2(p, A, B, C):
    """Squared distance from point p to each triangle (A[i], B[i], C[i]); vectorised Ericson."""
    ab, ac, ap = B - A, C - A, p - A
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1)
    bp = p - B
    d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1)
    cp = p - C
    d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    den = np.where(np.abs(va + vb + vc) > 1e-30, va + vb + vc, 1e-30)
    v_, w_ = vb / den, vc / den
    q = A + ab * v_[:, None] + ac * w_[:, None]
    # edge / vertex regions
    with np.errstate(divide="ignore", invalid="ignore"):
        tab = np.clip(d1 / np.where(d1 - d3 != 0, d1 - d3, 1e-30), 0, 1)
        tac = np.clip(d2 / np.where(d2 - d6 != 0, d2 - d6, 1e-30), 0, 1)
        tbc = np.clip((d4 - d3) / np.where((d4 - d3) + (d5 - d6) != 0, (d4 - d3) + (d5 - d6), 1e-30), 0, 1)
    qab, qac, qbc = A + ab * tab[:, None], A + ac * tac[:, None], B + (C - B) * tbc[:, None]
    q = np.where(((d1 <= 0) & (d2 <= 0))[:, None], A, q)
    q = np.where(((d3 >= 0) & (d4 <= d3))[:, None], B, q)
    q = np.where(((vc <= 0) & (d1 >= 0) & (d3 <= 0))[:, None] & ~((d1 <= 0) & (d2 <= 0))[:, None], qab, q)
    q = np.where(((d6 >= 0) & (d5 <= d6))[:, None], C, q)
    q = np.where(((vb <= 0) & (d2 >= 0) & (d6 <= 0))[:, None] & ~((d1 <= 0) & (d2 <= 0))[:, None], qac, q)
    q = np.where(((va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0))[:, None], qbc, q)
    return ((p - q) ** 2).sum(1)


# ============================================================================ ShellGen jobs
class ShellJob:
    """Collects a surface with per-triangle regions and runs ShellGen."""

    def __init__(self, name, mode, h, tol, slab=40, close=0.0):
        self.name, self.mode, self.h, self.tol, self.slab, self.close = name, mode, h, tol, slab, close
        self.labels = {}      # label id -> (object name, material)
        self.regions = {}     # region id -> [(depthEnd, label)]
        self.v, self.f = [], []

    def label(self, obj, mat):
        for k, (o, m) in self.labels.items():
            if o == obj:
                return k
        k = len(self.labels) + 1
        self.labels[k] = (obj, mat)
        return k

    def region(self, layers):
        """layers: [(thickness_m, object, material)], outermost first; object None = hollow."""
        key = tuple((round(t, 6), o, m) for t, o, m in layers)
        for rid, (k, _) in self.regions.items():
            if k == key:
                return rid
        rid = len(self.regions)
        depth, lay = 0.0, []
        for t, o, m in layers:
            depth += t
            lay.append((depth, self.label(o, m) if o else 0))
        self.regions[rid] = (key, lay)
        return rid

    def add(self, v, t, regions, roles):
        base = len(self.v)
        self.v.extend(map(tuple, v))
        for (a, b, c), r, ro in zip(t, regions, roles):
            self.f.append((a + base, b + base, c + base, int(r), int(ro)))

    def run(self):
        os.makedirs(WORK, exist_ok=True)
        inp = os.path.join(WORK, f"{self.name}_shellgen.txt")
        out = os.path.join(WORK, f"{self.name}_shellgen.obj")
        with open(inp, "w") as f:
            f.write(f"h {self.h}\nmode {self.mode}\ntol {self.tol}\nslab {self.slab}\nclose {self.close}\n")
            for k, (o, m) in self.labels.items():
                f.write(f"label {k} {o} {m.replace(' ', '_')}\n")
            for rid, (_, lay) in self.regions.items():
                f.write(f"region {rid} {len(lay)} " + " ".join(f"{d:.6f} {l}" for d, l in lay) + "\n")
            for p in self.v:
                f.write(f"v {p[0]:.6f} {p[1]:.6f} {p[2]:.6f}\n")
            for a, b, c, r, ro in self.f:
                f.write(f"f {a} {b} {c} {r} {ro}\n")
            f.write("end\n")
        print(f"[{self.name}] ShellGen: {len(self.v)} vertices, {len(self.f)} triangles, {len(self.regions)} regions")
        r = subprocess.run([SHELLGEN, inp, out], capture_output=True, text=True)
        print(r.stdout)
        if r.returncode != 0:
            print(r.stderr)
            raise SystemExit(f"ShellGen failed for {self.name}")
        return read_obj(out)


def dump_skin(name, job, v, t, reg):
    """Region of every skin triangle, for checking the classification (render_skin.py)."""
    os.makedirs(WORK, exist_ok=True)
    names = {rid: "+".join(o or "open" for _, o, _ in key) for rid, (key, _) in job.regions.items()}
    np.savez(os.path.join(WORK, f"{name}_skin.npz"), v=v, t=t, reg=reg,
             names=np.array([names[i] for i in range(len(names))]))


def read_obj(path):
    """Returns {object: (material, verts[N,3], tris[M,3])} (0-based per object)."""
    objs, cur, mat, gv = {}, None, None, []
    for line in open(path):
        if line.startswith("o "):
            cur = line[2:].strip()
            objs[cur] = [None, [], []]
        elif line.startswith("usemtl "):
            objs[cur][0] = line[7:].strip()
        elif line.startswith("v "):
            gv.append(tuple(map(float, line.split()[1:4])))
        elif line.startswith("f "):
            objs[cur][2].append([int(x.split("/")[0]) - 1 for x in line.split()[1:4]])
    out = {}
    for name, (m, _, f) in objs.items():
        f = np.array(f, dtype=np.int64)
        used = np.unique(f)
        remap = -np.ones(len(gv), dtype=np.int64)
        remap[used] = np.arange(len(used))
        out[name] = (m, np.array(gv)[used], remap[f])
    return out


# ============================================================================ hull
Y_FIREWALL = 0.34      # raw y of the engine-deck step = firewall position (front of the engine bay)


def build_hull(meshes, h, tol):
    v, t = mesh_component(meshes, 10, 0)
    n0 = len(t)
    v, t, fans = fill_holes(v, t)
    n, _ = tri_normals(v, t)
    c = (v[t[:, 0]] + v[t[:, 1]] + v[t[:, 2]]) / 3.0
    job = ShellJob("hull", "solid", h, tol)
    mm = 1e-3

    def side(x):
        return "L" if x > 0 else "R"  # raw +x = the vehicle's left

    R = {}
    R["UFP"] = job.region([(102 * mm, "UFP_102mm_54deg", RHA)])
    R["LFP"] = job.region([(70 * mm, "LFP_70mm_cast", CAST)])
    R["ROOF"] = job.region([(38 * mm, "HullRoof_38mm", RHA)])
    R["DECK"] = job.region([(25 * mm, "EngineDeck_25mm", RHA)])
    R["FLOORF"] = job.region([(25 * mm, "FloorFront_25mm", RHA)])
    R["FLOORR"] = job.region([(13 * mm, "FloorRear_13mm", RHA)])
    R["REARU"] = job.region([(51 * mm, "HullRearUpper_51mm", RHA)])
    R["REARL"] = job.region([(19 * mm, "HullRearLower_19mm_59deg", RHA)])
    R["OPEN"] = job.region([(0.0, None, None)])
    for s in "LR":
        R["SIDEF" + s] = job.region([(76 * mm, f"HullSideFront_{s}_76mm", RHA)])
        R["SIDER" + s] = job.region([(51 * mm, f"HullSideRear_{s}_51mm", RHA)])
        R["SPF" + s] = job.region([(25 * mm, f"SponsonFloor_{s}_25mm", RHA)])

    n_ufp = np.array([0.0, -0.584, 0.812]) / np.linalg.norm([0.0, -0.584, 0.812])
    D_UFP = 2.884   # n_ufp . p on the outer face of the glacis

    n_lfp = np.array([0.0, -0.502, -0.865]) / np.linalg.norm([0.0, -0.502, -0.865])
    n_rearl = np.array([0.0, 0.515, -0.857]) / np.linalg.norm([0.0, 0.515, -0.857])

    def classify(ci, ni):
        """Plate of a skin face (raw frame: +x left, -y front, +z up): faces lying in one of the
        main plate planes go by orientation, so plate boundaries fall on the creases; curved and
        detail faces (cast nose, recesses, hatch wells, beams) go by position."""
        x, y, z = ci
        nx_, ny_, nz_ = ni
        ax, s, fw = abs(x), side(x), y < Y_FIREWALL
        du = float(n_ufp @ ci) - D_UFP
        sidep = ("SIDEF" if fw else "SIDER") + s
        top = "ROOF" if fw else "DECK"
        if y < -2.4 and float(n_ufp @ ni) > 0.97:
            return "UFP"
        if y < -2.8 and float(n_lfp @ ni) > 0.97:
            return "LFP"
        if y > 2.3 and float(n_rearl @ ni) > 0.97 and ax < 0.95:
            return "REARL"
        if y > 3.0 and ny_ > 0.97:
            return "REARU" if z > 1.15 else "REARL"
        if nz_ > 0.97 and z > 1.47:
            return top
        if nz_ < -0.97:
            if z < 0.62:
                return "FLOORF" if fw else "FLOORR"
            if 1.3 < z < 1.55:
                return "SPF" + s
        if abs(nx_) > 0.97 and not (y < -2.85 and z <= 0.95):
            return sidep
        if y < -2.55 and z > 0.93 and ax < 1.12 and du > -0.16:
            return "UFP"                        # glacis incl. the bow-MG recess and its edges
        if y < -2.85 and z <= 0.95:
            return "LFP"                        # cast nose: lower plate, cheeks, underside curve
        if z < 0.62 and nz_ < -0.3:
            return "FLOORF" if fw else "FLOORR"  # belly incl. its chamfers
        if y > 2.45 and z < 1.2 and ny_ > 0.2 and nz_ < -0.2 and ax < 0.95:
            return "REARL"                      # sloped lower rear plate
        if y > 3.3 and ny_ > 0.5:
            return "REARU" if z > 1.15 else "REARL"
        if ax > 1.35 and abs(nx_) > 0.5:
            return sidep                        # sponson outer edge
        if nz_ < -0.6 and 1.3 < z < 1.55:
            return "SPF" + s                    # sponson undersides
        if z > 1.47:
            return top                          # roof / engine deck incl. hatch wells, beams, grille frames
        if ax > 0.8 and abs(nx_) > 0.4:
            return sidep                        # lower hull sides, final-drive housings
        if y > 2.45:
            return "REARU" if z > 1.15 else "REARL"
        return sidep

    ring = np.zeros(len(t), dtype=bool)
    for fi in fans:  # the turret-ring opening stays open
        if fi["size"][0] > 2.0 and fi["size"][1] > 2.0:
            ring[fi["first"]:fi["first"] + fi["count"]] = True
    # The skin is subdivided (edges < 8 cm) so long sliver triangles don't straddle a plate
    # boundary; the original skin still defines the solid (winding only), the subdivided copy
    # carries the plate regions (distance faces).
    v, t, par0 = split_by_plane(v, t, 1, Y_FIREWALL)   # front/rear plates split exactly at the firewall
    v, t, par1 = split_by_plane(v, t, 0, 0.0)          # left/right plates split exactly on the centreline
    ring = ring[par0][par1]
    sv, st, parent = subdivide(v, t, 0.08)
    sn, _ = tri_normals(sv, st)
    sc = (sv[st[:, 0]] + sv[st[:, 1]] + sv[st[:, 2]]) / 3.0
    reg = np.array([R[classify(sc[i], sn[i])] for i in range(len(st))])
    reg[ring[parent]] = R["OPEN"]
    job.add(v, t, np.zeros(len(t), dtype=int), np.full(len(t), 2))   # winding only
    job.add(sv, st, reg, np.ones(len(st), dtype=int))                # plate faces
    v, t = sv, st
    dump_skin("hull", job, v, t, reg)
    print(f"[hull] skin {n0} triangles, {len(fans)} holes filled")
    return job.run()


# ============================================================================ turret
RING_C = (0.0, -0.879)    # turret ring centre (raw x, y)
RING_R = 1.074            # outer radius of the turret skirt


def build_turret(meshes, h, tol):
    v, t = mesh_component(meshes, 20, 0)
    v, t, fans = fill_holes(v, t)
    n, _ = tri_normals(v, t)
    c = (v[t[:, 0]] + v[t[:, 1]] + v[t[:, 2]]) / 3.0
    job = ShellJob("turret", "fill", h, tol, close=0.04)   # closing seals vision slots / pistol port
    mm = 1e-3
    R = {}
    R["FRONT"] = job.region([(178 * mm, "TurretFront_178mm", CAST)])
    R["ROOFF"] = job.region([(38 * mm, "TurretRoofFront_38mm", RHA)])
    R["ROOFR"] = job.region([(25 * mm, "TurretRoofRear_25mm", RHA)])
    R["UNDER"] = job.region([(51 * mm, "TurretUnderside_51mm", CAST)])
    R["RING"] = job.region([(51 * mm, "TurretRing_51mm", CAST)])
    R["FLOOR"] = job.region([(25 * mm, "TurretFloor_25mm", RHA)])
    R["CUPOLA"] = job.region([(51 * mm, "Cupola_51mm", CAST)])
    R["CUPHATCH"] = job.region([(25 * mm, "CupolaHatch_25mm", CAST)])
    R["REAR"] = job.region([(102 * mm, "TurretCounterweight_102mm", RHA), (102 * mm, "TurretRear_102mm", CAST)])
    R["OPEN"] = job.region([(0.0, None, None)])
    for s in "LR":
        R["CHEEK" + s] = job.region([(158 * mm, f"TurretCheek_{s}_158mm", CAST)])
        R["SIDE" + s] = job.region([(127 * mm, f"TurretSide_{s}_127mm", CAST)])
        R["BUSTLE" + s] = job.region([(102 * mm, f"TurretBustleSide_{s}_102mm", CAST)])
    cup = (0.0, 0.609)

    def classify(ci, ni):
        x, y, z = ci
        nz_ = ni[2]
        dx, dy = x - RING_C[0], y - RING_C[1]
        r = math.hypot(dx, dy)
        if z < 1.62 and r < RING_R + 0.05:
            return "RING"
        if math.hypot(x - cup[0], y - cup[1]) < 0.56 and z > 2.80:
            return "CUPOLA"
        if nz_ < -0.5:
            return "UNDER"
        phi = math.degrees(math.atan2(dx, -dy))      # 0 = front, +90 = raw +x (vehicle left)
        s = "L" if phi > 0 else "R"
        a = abs(phi)
        if nz_ > 0.55 and z > 2.45 and not (a < 60 and nz_ < 0.85):   # steep front slope stays casting
            return "ROOFF" if y < RING_C[1] else "ROOFR"
        if a < 25:
            return "FRONT"
        if a < 60:
            return "CHEEK" + s
        if a < 115:
            return "SIDE" + s
        if a < 160:
            return "BUSTLE" + s
        return "REAR"

    reg = np.array([R[classify(c[i], n[i])] for i in range(len(t))])
    for fi in fans:  # hatch openings: closed with the surrounding roof plate
        reg[fi["first"]:fi["first"] + fi["count"]] = R[classify(fi["centroid"], fi["normal"])]
    job.add(v, t, reg, np.zeros(len(t), dtype=int))
    dump_skin("turret", job, v, t, reg)

    # plugs: gun port (stays open behind the mantlet) and the turret floor across the bottom of the ring
    # Gun port: a rectangular tunnel x -0.54..0.48, z 1.91..2.48 through the front casting from the
    # collar (y -2.27) to y -1.92 (measured on sections of the model). The plug sits at y -2.05,
    # overlapping the tunnel walls but inside the casting outline (x -0.66..0.56, z 1.65..2.65).
    x0, x1, z0, z1, ym = -0.60, 0.52, 1.84, 2.55, -2.05
    pv = np.array([[x0, ym, z0], [x1, ym, z0], [x1, ym, z1], [x0, ym, z1]])
    job.add(pv, np.array([[0, 1, 2], [0, 2, 3]]), [R["OPEN"]] * 2, [1, 1])
    zb = float(v[:, 2].min()) + 0.004
    nseg = 72
    disc = [(RING_C[0], RING_C[1], zb)] + [(RING_C[0] + (RING_R + 0.03) * math.cos(2 * math.pi * k / nseg),
                                             RING_C[1] + (RING_R + 0.03) * math.sin(2 * math.pi * k / nseg), zb)
                                            for k in range(nseg)]
    dt = [(0, 1 + (k + 1) % nseg, 1 + k) for k in range(nseg)]  # facing down
    job.add(np.array(disc), np.array(dt), [R["FLOOR"]] * nseg, [1] * nseg)
    # loader's and gunner's hatches: openings through the roof (rings at x +-0.548, y -0.26)
    for hx in (-0.548, 0.548):
        hc, hr, hz = (hx, -0.26), 0.31, 2.80
        disc = [(hc[0], hc[1], hz)] + [(hc[0] + hr * math.cos(2 * math.pi * k / nseg), hc[1] + hr * math.sin(2 * math.pi * k / nseg), hz)
                                        for k in range(nseg)]
        dt = [(0, 1 + k, 1 + (k + 1) % nseg) for k in range(nseg)]
        job.add(np.array(disc), np.array(dt), [R["ROOFR"]] * nseg, [1] * nseg)
    # rangefinder port: a round tube (radius 0.13-0.17 m) through the right side wall at y -0.17,
    # z 2.40 (its cap is a separate part of the model) -> closed with the side plate
    pc, pr, px = (-0.167, 2.40), 0.22, -1.10
    disc = [(px, pc[0], pc[1])] + [(px, pc[0] + pr * math.cos(2 * math.pi * k / nseg), pc[1] + pr * math.sin(2 * math.pi * k / nseg))
                                   for k in range(nseg)]
    dt = [(0, 1 + (k + 1) % nseg, 1 + k) for k in range(nseg)]
    job.add(np.array(disc), np.array(dt), [R["SIDER"]] * nseg, [1] * nseg)
    # commander's cupola: an open ring (inner radius 0.42 m, top z 2.95) -> closed by its hatch
    cz, cc, cr = 2.93, (0.0, 0.609), 0.46
    disc = [(cc[0], cc[1], cz)] + [(cc[0] + cr * math.cos(2 * math.pi * k / nseg), cc[1] + cr * math.sin(2 * math.pi * k / nseg), cz)
                                    for k in range(nseg)]
    dt = [(0, 1 + k, 1 + (k + 1) % nseg) for k in range(nseg)]  # facing up
    job.add(np.array(disc), np.array(dt), [R["CUPHATCH"]] * nseg, [1] * nseg)
    return job.run()


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h", type=float, default=None, help="grid spacing (default: hull 8 mm, turret 12 mm)")
    ap.add_argument("--tol", type=float, default=None, help="simplification tolerance (default: hull 1 mm, turret 1.5 mm)")
    ap.add_argument("--only", default="hull,turret,parts")
    ap.add_argument("--preview", action="store_true")
    a = ap.parse_args()
    meshes = load_gltf(os.path.join(HERE, "source", "t34_wt.gltf"))
    jobs = a.only.split(",")
    defaults = {"hull": (0.008, 0.001), "turret": (0.012, 0.0015)}
    for name, fn in (("hull", build_hull), ("turret", build_turret)):
        if name in jobs:
            h, tol = defaults[name]
            fn(meshes, a.h or h, a.tol or tol)   # -> build/<name>_shellgen.obj
    if "parts" not in jobs:
        return
    sys.path.insert(0, HERE)
    import t34_wt_parts as P
    objs = {}
    for name in ("hull", "turret"):
        path = os.path.join(WORK, f"{name}_shellgen.obj")
        if not os.path.exists(path):
            raise SystemExit(f"missing {path}: run with --only {name} first")
        for k, (m, vv, tt) in read_obj(path).items():
            objs[k] = (m, (vv, tt))
    for fn in (P.running_gear, P.fenders, P.gun, P.turret_details, P.machine_guns, P.track):
        objs.update(fn(meshes))
    objs.update(P.internals())
    zg = float(min(meshes[1][0][:, 2].min(), meshes[3][0][:, 2].min()))     # track ground contact
    hv, _ = mesh_component(meshes, 10, 0)
    yc = float((hv[:, 1].min() + hv[:, 1].max()) / 2)                       # hull centre
    rep = P.assemble(objs, HERE, (zg, yc))
    rep["track"] = P.TRACK_INFO
    rep["shellgen"] = {k: dict(h=a.h or h, tol=a.tol or t) for k, (h, t) in defaults.items()}
    json.dump(rep, open(os.path.join(HERE, "build_report.json"), "w"), indent=1)
    print(f"total mass {rep['total_mass_kg'] / 1000:.2f} t: " +
          ", ".join(f"{k} {v / 1000:.2f} t" for k, v in rep["mass_by_category"].items()))
    bad = [o["object"] for o in rep["objects"] if o["open_half_edges"]]
    print("open objects:", bad or "none")
    if a.preview:
        subprocess.run([BLENDER, "--background", "--factory-startup", "--python",
                        os.path.join(HERE, "render_preview.py")], check=False)


if __name__ == "__main__":
    main()
