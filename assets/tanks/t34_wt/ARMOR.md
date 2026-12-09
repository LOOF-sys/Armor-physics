# US Heavy Tank T34 (War Thunder model): armour and material layout

The US Heavy Tank T34 rebuilt on the shape of the War Thunder model (`source/t34_wt.gltf`, textures stripped). The outside of every plate is the War Thunder skin; the thicknesses are the sourced values below. The earlier hand-built model stays available as `assets/tanks/t34`.

| File | Contents |
|---|---|
| `build_t34_wt.py` | Builds everything: `python build_t34_wt.py --only hull,turret,parts --h 0.008 --tol 0.001 [--preview]` |
| `t34_wt_parts.py` | Running gear, gun, machine guns, hatches, fenders, the rebuilt barrel and track, internals, and the export |
| `render_skin.py` | Debug view of the plate assignment on the skin (`build/hull_skin.png`, `build/turret_skin.png`) |
| `render_preview.py` | Blender (background) renders `preview_*.png` |
| `t34_wt_full.obj` / `.mtl` | Every part (see `build_report.json` for triangles, volumes and masses) |
| `t34_wt_armor_only.obj` / `.mtl` | Hull and turret armour, including mantlet, cupola and hatches |
| `parts.csv` | Library categories and labels |
| `build_report.json` | Per-object material, triangle count, volume, mass, bounding box and a closedness check |
| `source/` | The model's geometry |

Requires `tools/shellgen` (build it with `cmake -S tools/shellgen -B tools/shellgen/build && cmake --build tools/shellgen/build --config Release`).

## How the armour is made

The War Thunder model is a visual skin, not an armour model. The hull is one closed outer surface with no inside. The turret is a hollow casting whose walls are only roughly the right thickness: measured on the model, front 179 mm, rear 203 mm, roof 28–39 mm, sides 100–135 mm, cheeks 94–110 mm.

So every plate is rebuilt from the outer skin:

1. **Close the skin.** Each skin triangle is labelled with the plate it belongs to:
   - faces lying in a main plate plane are labelled by orientation, so plate boundaries fall on the real creases;
   - curved and detail faces (cast nose, bow-MG recess, hatch wells, beams, lifting eyes) are labelled by position;
   - the firewall line and the centreline split the skin exactly.
2. **Seal the openings.** The skin's holes are closed:
   - the hull's turret-ring opening stays open;
   - engine grilles and hatches become the surrounding plate;
   - in the turret, the gun port, hatches, cupola and rangefinder port are sealed with plugs, so the hollow casting can be filled as a solid.
3. **Fill with ShellGen** (`tools/shellgen`). Every point inside the skin that lies within a plate's thickness of that plate's nearest skin face becomes that plate. Corners are therefore split along the bisector, with no gaps or overlaps. The surfaces come from an 8 mm distance grid: flat faces exactly flat, edges rounded by about 4 mm. The mesh is then simplified to within 1 mm (2–4 mm along plate edges).
4. **Check closure.** Every object is a closed, consistently oriented solid (`open_half_edges` = 0 in `build_report.json`), and neighbouring plates share their boundary vertices exactly.

## Frame

Same as `assets/tanks/t34`:
- Metres, +Y up, the front faces −Z, +X is the tank's right.
- x = 0 on the centreline, y = 0 at track ground contact, and the hull is centred on z = 0.
- The turret is traversed straight ahead and the gun is level.

The glTF meshes are Z-up with the front at −Y and the right at −X. The map (x, y, z) → (−x, z − z_ground, y − y_hull_centre) is a proper rotation, so winding is preserved.

## Sources

| Key | Source |
|---|---|
| **[H]** | R.P. Hunnicutt, *Firepower: A History of the American Heavy Tank* (1988), T34 data sheet |
| **[TE]** | [Tank Encyclopedia, Heavy Tank T29](https://tanks-encyclopedia.com/ww2-usa-heavy-tank-t29/) (T29/T30/T34 share hull and turret) |
| **[WP]** | Wikipedia, [T34 heavy tank](https://en.wikipedia.org/wiki/T34_heavy_tank) |
| **[WT]** | [War Thunder wiki, us_t34](https://wiki.warthunder.com/unit/us_t34) and the visual model (shape, layout, internal module boxes) |
| **[AFV]** | [tank-afv.com T34](https://tank-afv.com/coldwar/US/T34.php) (102 mm counterweight plate on the turret rear) |
| **[A]** | Modelling assumption: no source was found |

The `assets/tanks/t34/ARMOR.md` discussion of where these sources disagree applies here unchanged.

## Armour

Plate angles are measured on the model's skin and given from vertical.

| Object | Material | Thickness (mm) | Angle (deg) | Source |
|---|---|---|---|---|
| `UFP_102mm_54deg` | RHA Steel | 102 | 54.3 | [H][TE][WP][WT]. Includes the bow-MG ball-mount recess |
| `LFP_70mm_cast` | Cast Armour Steel | 70 | 59.9 on the lower plate; cast nose curves around it | [H] 2.75 in @ 58; [TE] 70 @ 58. Cast is [A] |
| `HullSideFront_L/R_76mm` | RHA Steel | 76 | 0 | [H][TE][WT]. Fighting compartment, lower hull sides and sponson edges |
| `HullSideRear_L/R_51mm` | RHA Steel | 51 | 0 | [H][TE]. Engine compartment, final-drive housings |
| `SponsonFloor_L/R_25mm` | RHA Steel | 25 | horizontal | [A] (floor value) |
| `HullRoof_38mm` | RHA Steel | 38 | horizontal | [H] 1.5 in. The turret-ring opening is left open |
| `EngineDeck_25mm` | RHA Steel | 25 | horizontal | [A] (grille openings closed as deck plate) |
| `FloorFront_25mm` / `FloorRear_13mm` | RHA Steel | 25 / 13 | horizontal, plus belly chamfers | [H][TE] |
| `HullRearUpper_51mm` | RHA Steel | 51 | 5 | [H] 2.0 in @ 9 |
| `HullRearLower_19mm_59deg` | RHA Steel | 19 | 59 | [H] 0.75 in @ 62 |
| `TurretFront_178mm` | Cast Armour Steel | 178 | follows the casting | [H] 7.0 in. Gun-port collar and front face within ±25 deg of the axis |
| `TurretCheek_L/R_158mm` | Cast Armour Steel | 158 | casting | [WP][WT]; [TE] 158 at the front of the sides. 25–60 deg from the front |
| `TurretSide_L/R_127mm` | Cast Armour Steel | 127 | casting | [H] 5.0 in. 60–115 deg, including the rangefinder bulges |
| `TurretBustleSide_L/R_102mm` | Cast Armour Steel | 102 | casting | [TE]. 115–160 deg |
| `TurretCounterweight_102mm` + `TurretRear_102mm` | RHA Steel + Cast Armour Steel | 102 + 102 = 204 | casting | [AFV] welded 4 in plate on the outside; [WP] 204, [WT] 203. The model's rear wall measures 203 mm |
| `TurretRoofFront_38mm` / `TurretRoofRear_25mm` | RHA Steel | 38 / 25 | flat parts of the roof | [TE]. Steeper front slopes count as front or cheek casting |
| `TurretUnderside_51mm` | Cast Armour Steel | 51 | overhang underside | [A] |
| `TurretRing_51mm` | Cast Armour Steel | 51 | skirt below the turret | [A] |
| `TurretFloor_25mm` | RHA Steel | 25 | across the ring bottom | [A]; [TE] "floor welded in" |
| `Cupola_51mm` / `CupolaHatch_25mm` | Cast Armour Steel | 51 / 25 | | [A] |
| `TurretHatches_25mm` | RHA Steel | model's hatch covers, on 25 mm roof | | [WT] shape |
| `Mantlet_203mm` | Cast Armour Steel | the model's solid gun shield | | [WT] shape. It measures 2.23 t, close to [H]'s 8–11 in shield (the earlier model had 2.10 t) |

## Other parts

| Object(s) | Material | Notes |
|---|---|---|
| `Gun_Barrel_120mm_T53` | RHA Steel | Tube with a 120 mm bore, outer profile taken from the model's barrel |
| `Gun_Muzzle`, `Gun_Breech`, `Gun_RecoilCylinders` | RHA Steel | The model's parts, closed |
| `MG_M1919_Bow` | Mild Steel | The model's bow machine gun. The .50 cal AA gun is left out: its pintle post is an open surface, so the gun would float unattached |
| `RoadWheel_L1–L8`, `RoadWheel_R1–R8`, `Idler_L/R`, `ReturnRoller_L1–L7`, `ReturnRoller_R1–R7`, `Sprocket_L/R` | Aluminium 6061-T6 | The model's wheels are solid discs. Aluminium gives the mass of the real steel disc wheels, about 250 kg per dual road wheel [A] |
| `Suspension_L/R` | Mild Steel | The model's suspension and idler arms |
| `Fender_SandShield_L/R` | Mild Steel | The model's fenders and sand shields |
| `Track_L/R` | Mild Steel | A solid band on the model's track path (its convex hull in side view), 706 mm wide and 40 mm thick [A]. The 40 mm gives the T80E3 track mass of about 3.4 t per side |
| `Firewall_13mm` | Mild Steel | At the engine-deck step [A] |
| `Engine_Crankcase_AV1790`, `Engine_CylBank_L/R` | Aluminium 6061-T6 | Envelopes placed in the model's engine module box (0.74 × 1.48 × 0.85 m) [A] |
| `Transmission_CD850` | Aluminium 6061-T6 | The model's transmission box, 1.14 × 0.56 × 0.50 m |
| `FuelTank_L/R_Gasoline` | Gasoline | The model's fuel-tank boxes, 0.46 × 1.05 × 0.64 m each (0.62 m³ in total, less than the real 1.32 m³) |

No crew and no ammunition are modelled.
