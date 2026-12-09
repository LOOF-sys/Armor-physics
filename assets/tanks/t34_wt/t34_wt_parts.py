"""
Non-armour parts of the War Thunder T34 (running gear, gun, machine guns, hatches, fenders),
the rebuilt barrel and track, the internals, and the final assembly / export.
Used by build_t34_wt.py; all geometry here is in the raw glTF frame (Z up, front -Y, +X left)
until assemble() converts to the simulator frame.
"""
import json
import math
import os
from collections import defaultdict

import numpy as np

import build_t34_wt as B

RHA, CAST, MILD, ALU, FUEL = B.RHA, B.CAST, B.MILD, B.ALU, B.FUEL
GUN_AXIS_Z = 2.178      # raw z of the gun axis (x = 0)


# ============================================================================ component access
def components_of(meshes, mi):
    """All connected components of glTF mesh mi as (verts, tris) with local indexing."""
    v, t = B.weld(*meshes[mi])
    lab = B.components(v, t)
    out = []
    for c in range(lab.max() + 1):
        tt = t[lab == c]
        used = np.unique(tt)
        remap = -np.ones(len(v), dtype=np.int64)
        remap[used] = np.arange(len(used))
        out.append((v[used], remap[tt]))
    return out


def info(v, t):
    lo, hi = v.min(0), v.max(0)
    return dict(lo=lo, hi=hi, ext=hi - lo, ctr=(lo + hi) / 2, ntri=len(t))


def solid(parts):
    """Close each piece (fill holes, orient outward) and merge into one mesh. Pieces that stay
    open after hole filling are dropped (they would streak in the importer's winding fill)."""
    V, T, off = [], [], 0
    for v, t in parts:
        v2, t2, vol = B.closed_mesh(v, t)
        if vol < 1e-9 or mesh_check(v2, t2)[0] > 0:
            continue
        V.append(v2)
        T.append(t2 + off)
        off += len(v2)
    if not V:
        return None
    return np.vstack(V), np.vstack(T)


# ============================================================================ running gear
def running_gear(meshes):
    """Road wheels, idlers, return rollers, sprockets and suspension arms, per side.
    raw +x is the vehicle's left (L)."""
    wheels = defaultdict(list)       # (side, y bucket, idler?) -> pieces
    caps, rollers, sprockets, arms = [], defaultdict(list), defaultdict(list), defaultdict(list)
    for mi in (8, 9, 13, 14):
        for v, t in components_of(meshes, mi):
            I = info(v, t)
            e, c = I["ext"], I["ctr"]
            side = "L" if c[0] > 0 else "R"
            if 0.18 < e[0] < 0.22 and 0.64 < e[1] < 0.69 and 0.64 < e[2] < 0.69 and I["ntri"] >= 200:
                wheels[(side, round(c[1] / 0.1), c[2] > 0.6)].append((v, t))      # dual-wheel half
            elif (I["ntri"] in (144,) and e[0] < 0.2 and e[1] < 0.19) or (I["ntri"] == 20 and e[0] < 0.08 and 0.24 < e[1] < 0.29):
                caps.append((side, c, v, t))                                       # hub cap / rim ring
            elif 0.12 < e[0] < 0.16 and 0.34 < e[1] < 0.38 and 0.34 < e[2] < 0.38:
                rollers[(side, round(c[1] / 0.1))].append((v, t))                  # return-roller half
            elif 0.26 < e[0] < 0.30 and 0.80 < e[1] < 0.84 and I["ntri"] > 900:
                sprockets[side].append((v, t))
            elif (0.12 < e[0] < 0.26 and 0.5 < e[1] < 0.7 and 0.25 < e[2] < 0.65 and I["ntri"] in (129, 263)):
                arms[side].append((v, t))                                          # suspension / idler arms
    objs = {}
    WHEEL = ALU   # the model's wheels are solid discs; aluminium gives the mass of the real steel disc wheels [A]
    for side in "LR":
        keys = sorted([k for k in wheels if k[0] == side and not k[2]], key=lambda k: k[1])
        for n, k in enumerate(keys, 1):
            objs[f"RoadWheel_{side}{n}"] = (WHEEL, wheels[k])
        idl = [k for k in wheels if k[0] == side and k[2]]
        for k in idl:
            objs[f"Idler_{side}"] = (WHEEL, wheels[k])
        rk = sorted([k for k in rollers if k[0] == side], key=lambda k: k[1])
        for n, k in enumerate(rk, 1):
            objs[f"ReturnRoller_{side}{n}"] = (WHEEL, rollers[k])
        if sprockets[side]:
            objs[f"Sprocket_{side}"] = (WHEEL, sprockets[side])
        if arms[side]:
            objs[f"Suspension_{side}"] = (MILD, arms[side])
    # hub caps / rings join the nearest wheel of the same side
    wheel_ctr = {name: np.mean([info(v, t)["ctr"] for v, t in pcs], 0) for name, (_, pcs) in objs.items()
                 if name.startswith(("RoadWheel", "Idler"))}
    for side, c, v, t in caps:
        best = min((n for n in wheel_ctr if n.split("_")[1].startswith(side)),
                   key=lambda n: np.hypot(*(wheel_ctr[n][1:] - c[1:])))
        objs[best][1].append((v, t))
    return {k: (m, solid(p)) for k, (m, p) in objs.items()}


def fenders(meshes):
    """Fenders and sand shields: thin plates outboard of the hull."""
    out = defaultdict(list)
    for mi in (12, 14, 15, 17):
        for v, t in components_of(meshes, mi):
            I = info(v, t)
            e, c = I["ext"], I["ctr"]
            if abs(c[0]) > 1.45 and e.min() < 0.06 and e.max() > 0.8 and abs(B.signed_volume(v, t)) > 1e-4:
                out["L" if c[0] > 0 else "R"].append((v, t))
    return {f"Fender_SandShield_{s}": (MILD, solid(p)) for s, p in out.items()}


# ============================================================================ gun
def gun(meshes):
    comps = components_of(meshes, 19)
    by = []
    for v, t in comps:
        by.append((info(v, t), v, t))
    objs = {}
    mant = max(by, key=lambda r: r[0]["ntri"] if r[0]["ext"][0] > 1.2 and r[0]["ext"][2] > 0.6 else 0)
    mantlet = [(mant[1], mant[2])]
    breech, recoil, muzzle, barrel_pts = [], [], [], []
    for I, v, t in by:
        if I is mant[0]:
            continue
        e, c, lo, hi = I["ext"], I["ctr"], I["lo"], I["hi"]
        r_axis = np.hypot(c[0], c[2] - GUN_AXIS_Z)
        if lo[1] < -6.5 and hi[1] < -6.0 and I["ntri"] > 500:
            muzzle.append((v, t))                                   # muzzle device
        elif e[1] > 0.5 and r_axis < 0.02 and max(e[0], e[2]) < 0.4:
            barrel_pts.append(v)                                    # barrel tube sections (open)
        elif lo[1] > -2.7 and hi[1] < -2.2 and I["ntri"] in (92, 144):
            mantlet.append((v, t))                                  # sight housing, lifting eyes on the shield
        elif lo[1] > -1.7 and hi[1] < -0.75 and 0.12 < max(e[0], e[2]) < 0.16:
            recoil.append((v, t))                                   # recoil / recuperator cylinders
        elif lo[1] > -1.5 and I["ntri"] in (136, 68, 108, 40, 48, 36):
            breech.append((v, t))
    objs["Mantlet_203mm"] = (CAST, solid(mantlet))
    objs["Gun_Breech"] = (RHA, solid(breech))
    objs["Gun_RecoilCylinders"] = (RHA, solid(recoil))
    if muzzle:
        objs["Gun_Muzzle"] = (RHA, solid(muzzle))
    objs["Gun_Barrel_120mm_T53"] = (RHA, barrel(np.vstack(barrel_pts)))
    return objs


def barrel(pts, bore=0.060):
    """Thick tube along -y on the gun axis, outer radius from the model's barrel profile."""
    y = pts[:, 1]
    r = np.hypot(pts[:, 0], pts[:, 2] - GUN_AXIS_Z)
    y0, y1 = y.min(), y.max()
    edges = np.arange(y0, y1 + 0.05, 0.05)
    prof = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (y >= a) & (y <= b)
        if m.any():
            prof.append(((a + b) / 2, r[m].max()))
    prof = [(y0, prof[0][1])] + prof + [(y1, prof[-1][1])]
    # simplify: keep points where the radius changes
    keep = [prof[0]]
    for p in prof[1:-1]:
        if abs(p[1] - keep[-1][1]) > 0.002:
            keep.append(p)
    keep.append(prof[-1])
    return revolve([(yy, rr) for yy, rr in keep], bore, axis_z=GUN_AXIS_Z)


def revolve(profile, r_in, axis_z, nseg=48):
    """Closed tube: outer radius profile [(y, r)] along y, constant bore r_in."""
    V, T = [], []
    ang = [2 * math.pi * k / nseg for k in range(nseg)]
    rings = []
    for y, r in profile:
        rings.append([len(V) + k for k in range(nseg)])
        V += [(r * math.cos(a), y, axis_z + r * math.sin(a)) for a in ang]
    inner = []
    for y in (profile[0][0], profile[-1][0]):
        inner.append([len(V) + k for k in range(nseg)])
        V += [(r_in * math.cos(a), y, axis_z + r_in * math.sin(a)) for a in ang]
    for i in range(len(rings) - 1):
        for k in range(nseg):
            a, b = rings[i][k], rings[i][(k + 1) % nseg]
            c, d = rings[i + 1][(k + 1) % nseg], rings[i + 1][k]
            T += [(a, b, c), (a, c, d)]
    i0, i1 = inner
    for k in range(nseg):  # bore (reversed)
        a, b = i0[k], i0[(k + 1) % nseg]
        c, d = i1[(k + 1) % nseg], i1[k]
        T += [(a, c, b), (a, d, c)]
    for ring, inn, flip in ((rings[0], i0, False), (rings[-1], i1, True)):  # end annuli
        for k in range(nseg):
            a, b = ring[k], ring[(k + 1) % nseg]
            c, d = inn[(k + 1) % nseg], inn[k]
            T += [(a, c, b), (a, d, c)] if not flip else [(a, b, c), (a, c, d)]
    v, t = np.array(V), np.array(T, dtype=np.int64)
    if B.signed_volume(v, t) < 0:
        t = t[:, [0, 2, 1]]
    return v, t


def turret_details(meshes):
    objs = {}
    hatches, cupola = [], []
    for v, t in components_of(meshes, 21):
        I = info(v, t)
        e, c = I["ext"], I["ctr"]
        if 0.5 < e[0] < 0.56 and 0.57 < e[1] < 0.61 and e[2] < 0.15:
            hatches.append((v, t))                                  # loader / gunner hatch covers
        elif np.hypot(c[0], c[1] - 0.65) < 0.4 and c[2] > 2.85 and I["ntri"] in (522, 304, 24, 82):
            cupola.append((v, t))                                   # cupola hatch and vision parts
    if hatches:
        objs["TurretHatches_25mm"] = (RHA, solid(hatches))
    # (the cupola hatch is part of the turret shell build: CupolaHatch_25mm)
    return objs


def machine_guns(meshes):
    objs = {}
    aa = [p for mi in (2, 5, 18, 23) for p in components_of(meshes, mi) if len(p[1]) >= 12]
    bow = [p for p in components_of(meshes, 0) if len(p[1]) >= 12]
    # The .50 cal AA gun is left out: its pintle post is an open surface in the model, so the gun
    # would float above the roof unattached.
    del aa
    if bow:
        objs["MG_M1919_Bow"] = (MILD, solid(bow))
    return objs


# ============================================================================ track
TRACK_INFO = {}

def track(meshes):
    objs = {}
    for mi, side in ((1, "L"), (3, "R")):
        v, t = B.weld(*meshes[mi])
        x0, x1 = v[:, 0].min(), v[:, 0].max()
        yz = v[:, 1:3]
        hull = convex_hull(yz)
        # band thickness: outer 30 % of the width (away from the centre guide horns), bottom run
        w = x1 - x0
        sel = ((v[:, 0] < x0 + 0.3 * w) | (v[:, 0] > x1 - 0.3 * w)) & (np.abs(v[:, 1] - yz[:, 0].mean()) < 1.5) & (v[:, 2] < 0.3)
        thick = 0.040   # band thickness [A]: 40 mm gives the T80E3 track mass (~3.4 t per side)
        ring = resample(hull, 0.03)
        inner = inset(ring, thick)
        objs[f"Track_{side}"] = (MILD, ring_prism(ring, inner, x0, x1))
        TRACK_INFO[side] = dict(thickness_m=round(thick, 4), width_m=round(float(x1 - x0), 4))
    return objs


def convex_hull(P):
    P = np.unique(np.round(P, 5), axis=0)
    P = P[np.lexsort((P[:, 1], P[:, 0]))]

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for p in P:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(tuple(p))
    for p in P[::-1]:
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(tuple(p))
    return np.array(lower[:-1] + upper[:-1])   # counter-clockwise


def resample(poly, step):
    pts = []
    n = len(poly)
    for i in range(n):
        a, b = poly[i], poly[(i + 1) % n]
        L = np.linalg.norm(b - a)
        k = max(1, int(math.ceil(L / step)))
        for j in range(k):
            pts.append(a + (b - a) * j / k)
    return np.array(pts)


def inset(poly, d):
    """Inward offset of a counter-clockwise convex polygon by d along vertex bisectors."""
    n = len(poly)
    out = []
    for i in range(n):
        p0, p1, p2 = poly[i - 1], poly[i], poly[(i + 1) % n]
        e1 = (p1 - p0) / max(np.linalg.norm(p1 - p0), 1e-12)
        e2 = (p2 - p1) / max(np.linalg.norm(p2 - p1), 1e-12)
        n1, n2 = np.array([-e1[1], e1[0]]), np.array([-e2[1], e2[0]])   # inward normals (CCW)
        b = n1 + n2
        b /= max(np.linalg.norm(b), 1e-12)
        out.append(p1 + b * d / max(float(b @ n1), 0.3))
    return np.array(out)


def ring_prism(outer, inner, x0, x1):
    """Closed band: polygon ring (y, z) extruded over x in [x0, x1]."""
    n = len(outer)
    V = []
    for x in (x0, x1):
        V += [(x, p[0], p[1]) for p in outer]
    for x in (x0, x1):
        V += [(x, p[0], p[1]) for p in inner]
    O0, O1, I0, I1 = 0, n, 2 * n, 3 * n
    T = []
    for k in range(n):
        k2 = (k + 1) % n
        T += [(O0 + k, O0 + k2, O1 + k2), (O0 + k, O1 + k2, O1 + k)]          # outer wall
        T += [(I0 + k, I1 + k2, I0 + k2), (I0 + k, I1 + k, I1 + k2)]          # inner wall
        T += [(O0 + k, I0 + k2, O0 + k2), (O0 + k, I0 + k, I0 + k2)]          # side x0
        T += [(O1 + k, O1 + k2, I1 + k2), (O1 + k, I1 + k2, I1 + k)]          # side x1
    v, t = np.array(V), np.array(T, dtype=np.int64)
    if B.signed_volume(v, t) < 0:
        t = t[:, [0, 2, 1]]
    return v, t


# ============================================================================ internals
def box(lo, hi):
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    V = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0), (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]
    T = [(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4), (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6),
         (3, 0, 4), (3, 4, 7)]
    return np.array(V, float), np.array(T, dtype=np.int64)


def internals():
    """Engine bay contents, placed on War Thunder's internal module boxes (engine 0.74 x 1.48 x
    0.85 m at y 0.77-2.25; transmission 1.14 x 0.56 x 0.50 m at y 2.34-2.90; fuel tanks
    0.46 x 1.05 x 0.64 m either side of the engine). Engine as aluminium crankcase + cylinder
    banks of the AV-1790 envelope [A]."""
    yf = B.Y_FIREWALL
    return {
        "Firewall_13mm": (MILD, box((-1.0, yf + 0.003, 0.48), (1.0, yf + 0.016, 1.62))),
        "Engine_Crankcase_AV1790": (ALU, box((-0.275, 0.81, 0.83), (0.275, 2.21, 1.18))),
        "Engine_CylBank_L": (ALU, box((0.04, 0.86, 1.18), (0.32, 2.16, 1.58))),
        "Engine_CylBank_R": (ALU, box((-0.32, 0.86, 1.18), (-0.04, 2.16, 1.58))),
        "Transmission_CD850": (ALU, box((-0.57, 2.34, 0.82), (0.57, 2.90, 1.32))),
        "FuelTank_L_Gasoline": (FUEL, box((0.55, 0.99, 0.82), (1.01, 2.04, 1.46))),
        "FuelTank_R_Gasoline": (FUEL, box((-1.01, 0.99, 0.82), (-0.55, 2.04, 1.46))),
    }


# ============================================================================ assembly
CATEGORY_ORDER = ["Internals", "Running gear", "Other", "Hull armour", "Turret armour", "Gun"]
HULL_ARMOUR = ("UFP", "LFP", "HullRoof", "EngineDeck", "Floor", "HullRear", "HullSide", "SponsonFloor")
TURRET_ARMOUR = ("Turret", "Cupola", "Mantlet")


def category(name):
    if name.startswith(HULL_ARMOUR):
        return "Hull armour"
    if name.startswith(TURRET_ARMOUR):
        return "Turret armour"
    if name.startswith(("Gun_", "MG_")):
        return "Gun"
    if name.startswith(("RoadWheel", "Idler", "ReturnRoller", "Sprocket", "Suspension", "Track", "Fender")):
        return "Running gear"
    if name.startswith(("Engine", "Transmission", "Fuel", "Firewall")):
        return "Internals"
    return "Other"


LABELS = {
    "UFP_102mm_54deg": "Upper front plate 102 mm @ 54 deg",
    "LFP_70mm_cast": "Lower front (cast nose) 70 mm",
    "HullRoof_38mm": "Hull roof 38 mm (turret ring open)",
    "EngineDeck_25mm": "Engine deck 25 mm",
    "FloorFront_25mm": "Floor, fighting compartment 25 mm",
    "FloorRear_13mm": "Floor, engine bay 13 mm",
    "HullRearUpper_51mm": "Rear plate upper 51 mm",
    "HullRearLower_19mm_59deg": "Rear plate lower 19 mm @ 59 deg",
    "TurretFront_178mm": "Turret front 178 mm (cast)",
    "TurretCounterweight_102mm": "Turret rear counterweight 102 mm (RHA)",
    "TurretRear_102mm": "Turret rear wall 102 mm (cast)",
    "TurretRoofFront_38mm": "Turret roof front 38 mm",
    "TurretRoofRear_25mm": "Turret roof rear 25 mm",
    "TurretUnderside_51mm": "Turret overhang underside 51 mm",
    "TurretRing_51mm": "Turret ring skirt 51 mm",
    "TurretFloor_25mm": "Turret floor 25 mm",
    "Cupola_51mm": "Commander's cupola 51 mm",
    "Mantlet_203mm": "Gun shield (mantlet) 203-279 mm",
    "Gun_Barrel_120mm_T53": "120 mm T53 barrel (bore 120 mm)",
    "Gun_Breech": "Breech",
    "Gun_RecoilCylinders": "Recoil cylinders",
    "Gun_Muzzle": "Muzzle",
    "MG_M2HB_AA": ".50 cal M2HB (AA mount)",
    "MG_M1919_Bow": ".30 cal M1919A4 (bow)",
    "TurretHatches_25mm": "Loader / gunner hatch covers",
    "CupolaHatch_25mm": "Cupola hatch",
}


def label_for(name):
    if name in LABELS:
        return LABELS[name]
    s = name.replace("_L_", " (left) ").replace("_R_", " (right) ")
    for tag, lab in (("_L", " (left)"), ("_R", " (right)")):
        if s.endswith(tag):
            s = s[:-2] + lab
    import re
    m = re.match(r"(RoadWheel|ReturnRoller)_([LR])(\d+)", name)
    if m:
        return f"{'Road wheel' if m.group(1) == 'RoadWheel' else 'Return roller'} {'left' if m.group(2) == 'L' else 'right'} {m.group(3)}"
    s = re.sub(r"(\d+)mm", r" \1 mm", s).replace("_", " ")
    s = re.sub(r"([a-z])([A-Z])", r"\1 \2", s)
    return " ".join(s.split())


def mesh_check(v, t):
    he = defaultdict(int)
    for a, b, c in t:
        he[(a, b)] += 1; he[(b, c)] += 1; he[(c, a)] += 1
    open_ = sum(1 for (a, b), n in he.items() if he.get((b, a), 0) != n)
    return open_, B.signed_volume(v, t)


def assemble(objs, out_dir, frame):
    """objs: name -> (material, (verts_raw, tris)). Writes the OBJs, MTL, parts.csv and report."""
    zg, yc = frame
    rows = []
    sim = {}
    for name, (mat, mesh) in objs.items():
        if mesh is None:
            print("  (skipped empty)", name)
            continue
        v, t = mesh[0], mesh[1]
        vs = np.stack([-v[:, 0], v[:, 2] - zg, v[:, 1] - yc], 1)
        open_, vol = mesh_check(vs, t)
        if vol < 0:
            t = t[:, [0, 2, 1]]
            vol = -vol
        sim[name] = (mat, vs, t)
        rows.append(dict(object=name, category=category(name), label=label_for(name), material=mat, triangles=int(len(t)),
                         volume_m3=round(vol, 5), mass_kg=round(vol * B.DENSITY[mat], 1), open_half_edges=int(open_),
                         bbox_min=[round(float(x), 4) for x in vs.min(0)], bbox_max=[round(float(x), 4) for x in vs.max(0)]))
    order = sorted(rows, key=lambda r: (CATEGORY_ORDER.index(r["category"]), r["object"]))

    def write(path, names):
        mtl = os.path.splitext(os.path.basename(path))[0] + ".mtl"
        with open(path, "w") as f:
            f.write("# US Heavy Tank T34 from the War Thunder model, armour rebuilt by build_t34_wt.py\n")
            f.write("# metres, +Y up, front faces -Z, +X = tank's right; y = 0 at track ground contact\n")
            f.write(f"mtllib {mtl}\n")
            base = 1
            for r in order:
                if r["object"] not in names:
                    continue
                mat, vs, t = sim[r["object"]]
                f.write(f"o {r['object']}\nusemtl {mat}\n")
                f.write("".join(f"v {p[0]:.5f} {p[1]:.5f} {p[2]:.5f}\n" for p in vs))
                f.write("".join(f"f {a + base} {b + base} {c + base}\n" for a, b, c in t))
                base += len(vs)
        with open(os.path.join(out_dir, mtl), "w") as f:
            for m in sorted({sim[n][0] for n in names}):
                c = B.PREVIEW_RGB[m]
                f.write(f"newmtl {m}\nKd {c[0]:.3f} {c[1]:.3f} {c[2]:.3f}\n\n")

    all_names = [r["object"] for r in order]
    armour = [r["object"] for r in order if r["category"] in ("Hull armour", "Turret armour")]
    write(os.path.join(out_dir, "t34_wt_full.obj"), all_names)
    write(os.path.join(out_dir, "t34_wt_armor_only.obj"), armour)
    with open(os.path.join(out_dir, "parts.csv"), "w") as f:
        f.write("object,category,label\n")
        for r in order:
            f.write(f"{r['object']},{r['category']},\"{r['label']}\"\n")
    tot = defaultdict(float)
    for r in rows:
        tot[r["category"]] += r["mass_kg"]
    report = dict(objects=order, mass_by_category={k: round(v, 1) for k, v in tot.items()},
                  total_mass_kg=round(sum(tot.values()), 1), frame=dict(z_ground_raw=zg, y_centre_raw=yc))
    json.dump(report, open(os.path.join(out_dir, "build_report.json"), "w"), indent=1)
    return report
