"""Debug view: skin triangles coloured by armour region (build/<name>_skin.npz -> build/<name>_skin.png)."""
import sys, os
import numpy as np
from PIL import Image, ImageDraw

name = sys.argv[1] if len(sys.argv) > 1 else "hull"
d = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "build", f"{name}_skin.npz"))
v, t, reg, names = d["v"], d["t"], d["reg"], d["names"]
pal = [(230,25,75),(60,180,75),(255,225,25),(0,130,200),(245,130,48),(145,30,180),(70,240,240),(240,50,230),
       (210,245,60),(250,190,212),(0,128,128),(220,190,255),(170,110,40),(255,250,200),(128,0,0),(170,255,195),
       (128,128,0),(255,215,180),(0,0,128),(128,128,128),(40,40,40),(100,200,100),(200,100,100),(100,100,200)]
cols = np.array([pal[i % len(pal)] for i in range(len(names))])
views = {"front34": (-1, -1, 0.8), "rear34": (1, 1, 0.8), "top": (0, 0, 1), "bottom": (0.3, -0.2, -1), "left": (1, 0, 0.2), "right": (-1, 0, 0.2)}
W, H = 760, 520
sheet = Image.new("RGB", (W * 3, H * 2 + 18 * ((len(names) + 3) // 4)), "white")
for vi, (vn, d_) in enumerate(views.items()):
    d_ = np.array(d_, float); d_ /= np.linalg.norm(d_)
    up = np.array([0, 1.0, 0]) if abs(d_[2]) > 0.9 else np.array([0, 0, 1.0])
    r = np.cross(up, d_); r /= np.linalg.norm(r); u = np.cross(d_, r)
    P = np.stack([v @ r, v @ u], 1)
    lo, hi = P.min(0), P.max(0); sc = 0.95 * min(W / (hi[0] - lo[0]), H / (hi[1] - lo[1]))
    im = Image.new("RGB", (W, H), (245, 245, 245)); dr = ImageDraw.Draw(im)
    nrm = np.cross(v[t[:, 1]] - v[t[:, 0]], v[t[:, 2]] - v[t[:, 0]])
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-30)[:, None]
    depth = v[t].mean(1) @ d_
    for k in np.argsort(depth):
        if nrm[k] @ d_ < 0: continue
        shade = 0.55 + 0.45 * float(nrm[k] @ d_)
        c = tuple(int(x * shade) for x in cols[reg[k]])
        dr.polygon([(5 + (P[i, 0] - lo[0]) * sc, H - 5 - (P[i, 1] - lo[1]) * sc) for i in t[k]], fill=c)
    dr.text((6, 6), vn, fill="black")
    sheet.paste(im, ((vi % 3) * W, (vi // 3) * H))
dr = ImageDraw.Draw(sheet)
for i, nm in enumerate(names):
    x, y = (i % 4) * (W * 3 // 4) + 8, H * 2 + 4 + (i // 4) * 18
    dr.rectangle([x, y, x + 12, y + 12], fill=tuple(int(c) for c in cols[i]))
    dr.text((x + 16, y), str(nm), fill="black")
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build", f"{name}_skin.png")
sheet.save(out); print(out)
