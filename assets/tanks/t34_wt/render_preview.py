"""Blender (background): renders preview_*.png of t34_wt_full.obj / t34_wt_armor_only.obj,
coloured by simulator material (same colours as assets/tanks/t34)."""
import bpy, os, math
from mathutils import Vector

HERE = os.path.dirname(os.path.abspath(__file__))
COL = {"RHA Steel": (0.30, 0.42, 0.20), "Cast Armour Steel": (0.86, 0.50, 0.16), "Mild Steel": (0.36, 0.36, 0.40),
       "Aluminium 6061-T6": (0.55, 0.72, 0.95), "Gasoline": (0.90, 0.12, 0.12), "High-Hardness Steel": (0.62, 0.30, 0.55)}


def load(path):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.ops.wm.obj_import(filepath=path, forward_axis="NEGATIVE_Z", up_axis="Y")
    for ob in bpy.context.scene.objects:
        if ob.type != "MESH":
            continue
        m = ob.data.materials[0].name if ob.data.materials else ""
        m = m.split(".")[0].replace("_", " ")
        c = COL.get(m, (0.8, 0.8, 0.8))
        ob.color = (c[0], c[1], c[2], 1)


def render(name, d, xray=False, ortho=7.0, target=(0, 0, 1.4)):
    sc = bpy.context.scene
    sc.render.engine = "BLENDER_WORKBENCH"
    sc.display.shading.light = "STUDIO"
    sc.display.shading.color_type = "OBJECT"
    sc.display.shading.show_cavity = True
    sc.display.shading.show_xray = xray
    sc.display.shading.xray_alpha = 0.35
    sc.render.resolution_x, sc.render.resolution_y = 1600, 1000
    if not sc.world:
        sc.world = bpy.data.worlds.new("w")
    cam = bpy.data.objects.get("cam")
    if cam is None:
        cd = bpy.data.cameras.new("cam"); cd.type = "ORTHO"
        cam = bpy.data.objects.new("cam", cd); sc.collection.objects.link(cam); sc.camera = cam
    cam.data.ortho_scale = ortho
    d = Vector(d).normalized()
    t = Vector(target)
    cam.location = t + d * 30
    cam.rotation_euler = (-d).to_track_quat("-Z", "Y").to_euler()
    sc.render.filepath = os.path.join(HERE, f"preview_{name}.png")
    bpy.ops.render.render(write_still=True)


# Blender frame after import with forward=-Z, up=Y: sim (x, y, z) -> blender (x, -z, y); the tank front is +Y.
load(os.path.join(HERE, "t34_wt_full.obj"))
render("front34", (1.0, 1.2, 0.7), ortho=12.5, target=(0, -1.5, 1.4))
render("side", (1.0, 0.0, 0.0), ortho=12.5, target=(0, -1.9, 1.5))
render("rear34", (-1.0, -1.2, 0.8), ortho=12.5, target=(0, -1.5, 1.4))
render("top", (0.0, 0.0, 1.0), ortho=12.5, target=(0, -1.9, 0))
render("xray", (1.0, 0.9, 0.6), xray=True, ortho=12.5, target=(0, -1.5, 1.4))
load(os.path.join(HERE, "t34_wt_armor_only.obj"))
render("armour", (1.0, 1.2, 0.7), ortho=9.5, target=(0, 0, 1.4))
