# US Heavy Tank T34: armour and material layout

The US Heavy Tank T34 (1945) carried the 120 mm T53 gun on the T29/T30 hull and turret, with a 102 mm counterweight plate added to the turret bustle. This folder holds the model and everything used to build and check it.

| File | Contents |
|---|---|
| `build_t34.py` | Builds everything from scratch: `blender --background --factory-startup --python build_t34.py [-- --no-render]` |
| `t34_full.obj` / `.mtl` | Armour, internals, running gear and gun: 87 objects, 63,160 triangles |
| `t34_armor_only.obj` / `.mtl` | Hull armour shell and turret (cast walls, roof, floor, cupola, counterweight, mantlet): 36 objects, 10,416 triangles |
| `t34.blend` | The Blender scene, including the preview cameras |
| `validate_obj.py` | Checker in plain Python. numpy is needed only for `--selfcheck` and `--overlap` |
| `preview_front34.png`, `preview_side.png`, `preview_rear34.png`, `preview_top.png`, `preview_xray.png` | Workbench renders, coloured by material |

## Frame and conventions (checked numerically)

- **Units and axes:** metres. Y is up. The front faces −Z, so a shot travelling +Z hits the front. **+X is the tank's right**, so `_L` objects sit at −X.
- **Origin:** the centreline is at x = 0, track ground contact at y = 0, and the hull runs from z = −3.805 to +3.805, centred on 0.
- **Turret and gun:** the turret is traversed straight ahead and the gun is level. The turret ring centre is at z = −0.30 and the gun axis at y = 2.47.
- **Muzzle:** at z = −7.968, which is the most negative z in `t34_full.obj`. This fits Hunnicutt's 11,773 mm overall length with the gun forward.
- **Bounding box of `t34_full.obj`:** x −1.900 to 1.900, y 0.000 to 3.223, z −7.968 to 3.805. That is 3.800 × 3.223 × 11.773 m.
  - Hunnicutt gives width 3,802 mm, height 3,223 mm and length gun forward 11,773 mm.
- **Armour-only frame:** `t34_armor_only.obj` uses the same frame. Its minimum y is 0.478 because the hull belly is its lowest part (ground clearance 478 mm).
- **How the axes were set:** Blender's OBJ writer is called with `forward=-Z, up=Y`. The script then re-reads each OBJ and checks the axes (`verify_export()`), and `validate_obj.py` repeats the checks.
- **Object order:** objects appear in build order, which is internals, running gear, hull, turret, then gun. Because the importer gives later objects priority, armour wins over internals and the gun comes last.
- **Material names:** Blender writes `RHA_Steel` in material names. The script rewrites the `usemtl` and `newmtl` lines back to the exact simulator names.

**Preview colours:** RHA Steel = olive green, Cast Armour Steel = orange/tan, Mild Steel = grey, Aluminium 6061-T6 = light blue, Gasoline = red.

## Sources

| Key | Source |
|---|---|
| **[H]** | R.P. Hunnicutt, *Firepower: A History of the American Heavy Tank* (1988), T34 data sheet. Reproduced at [armedconflicts.com (T34)](https://www.armedconflicts.com/-t1377) and summarised at [historyofwar.org](https://www.historyofwar.org/articles/weapons_heavy_tank_T34.html). It gives: upper front 4.0 in @ 54°, lower front 2.75 in @ 58°, sides 3.0–2.0 in, rear upper 2.0 in @ 9°, rear lower 0.75 in @ 62°, top 1.5 in, floor 1.0–0.5 in. For the turret it gives: gun shield 8.0–11.0 in, front 7.0 in, sides 5.0 in, rear 8.0 in, top 1.5 in. Dimensions are 7,610 / 11,773 / 3,802 / 3,223 mm, with ground clearance 478 mm, track 711 mm and weight 65,136 kg. |
| **[TE]** | [Tank Encyclopedia, Heavy Tank T29](https://tanks-encyclopedia.com/ww2-usa-heavy-tank-t29/). The T29, T30 and T34 share the hull and turret. It gives: UFP 102 @ 54°, LFP 70 @ 58° at the plate centre, sides 76 (fighting compartment) and 51 (engine compartment), roof 25/13, floor 25/13. For the turret: front 158, sides 127 by the loaders' hatches, 102 around the cupola and rear, roof 38/25, floor welded in. Running gear: 8 dual road wheels and 7 return rollers per side, T80E3 track with 102 links. |
| **[WP]** | Wikipedia, [T34 heavy tank](https://en.wikipedia.org/wiki/T34_heavy_tank) and [T29 heavy tank](https://en.wikipedia.org/wiki/T29_heavy_tank). Hull 102 @ 54° / 76 / 51; turret front 203–305, side 158, rear 204; 350 US gal of fuel; AV-1790-5A engine; CD-850-1 transmission. |
| **[WT]** | [War Thunder wiki, us_t34](https://wiki.warthunder.com/unit/us_t34): hull 102/76/51, turret 203/158/203, 65.8 t. From the [WT forum research thread](https://forum.warthunder.com/t/usa-t34-heavy-tank-historic-research/348905) and the [gun shield discussion](https://forum.warthunder.com/t/american-t34-heavy-tank/73152): the gun shield is 203 mm, measured, and the 102 mm rear counterweight plate is noted. |
| **[AFV]** | [tank-afv.com T34](https://tank-afv.com/coldwar/US/T34.php): a 102 mm (4 in) plate welded to the turret rear as a counterweight. |
| **[A]** | Modelling assumption. No source was found for the value. |

Angles are measured from vertical. LOS is the line-of-sight thickness for a horizontal shot in the plate's plane of slope, t / cos(angle). For horizontal plates the LOS column gives the thickness seen by a vertical attack.

## Armour components (both OBJs)

| Object | Material | Thickness (mm) | Angle from vertical (°) | LOS (mm) | Mass (kg) | Source |
|---|---|---|---|---|---|---|
| `UFP_102mm_54deg` | RHA Steel | 102 | 54 | 174 | 3,936 | [H] 4.0 in @ 54°; [TE][WP][WT] 102 @ 54° |
| `LFP_70mm_58deg` | Cast Armour Steel | 70 | 58 | 132 | 1,444 | [H] 2.75 in @ 58°; [TE] 70 @ 58° at plate centre. Cast is [A] |
| `HullSideUpperFront_L_76mm`, `_R_76mm` | RHA Steel | 76 | 0 | 76 | 2,118 each | [H] 3.0 in; [TE] 76 fighting compartment; [WT] 76 |
| `HullSideUpperRear_L_51mm`, `_R_51mm` | RHA Steel | 51 | 0 | 51 | 890 each | [H] 2.0 in; [TE] 51 engine compartment |
| `HullSideLowerFront_L_76mm`, `_R_76mm` | RHA Steel | 76 | 0 | 76 | 1,648 each | as upper front (split by compartment) |
| `HullSideLowerRear_L_51mm`, `_R_51mm` | RHA Steel | 51 | 0 | 51 | 666 each | as upper rear |
| `SponsonFloorFront_L_25mm`, `_R_25mm` | RHA Steel | 25 | 90 (horizontal) | 25 (from below) | 581 each | [A] (floor value) |
| `SponsonFloorRear_L_25mm`, `_R_25mm` | RHA Steel | 25 | 90 (horizontal) | 25 (from below) | 317 each | [A] |
| `HullRearUpper_51mm_9deg` | RHA Steel | 51 | 9 | 52 | 1,206 | [H] 2.0 in @ 9°; [WT] rear 51 |
| `HullRearCenter_51mm_9deg` | RHA Steel | 51 | 9 | 52 | 277 | [H] (same plate, between the tracks) |
| `HullRearLower_19mm_62deg` | RHA Steel | 19 | 62 | 40 | 219 | [H] 0.75 in @ 62° |
| `HullRoofFront_38mm` (with Ø2,030 mm turret-ring opening) | RHA Steel | 38 | 90 (horizontal) | 38 (from above) | 2,548 | [H] top 1.5 in (TE: 25 for T29) |
| `EngineDeck_25mm` | RHA Steel | 25 | 90 (horizontal) | 25 (from above) | 1,660 | [A] (H 38 / TE 13) |
| `FloorFront_25mm` | RHA Steel | 25 | 90 (horizontal) | 25 (from below) | 1,506 | [H] 1.0 in; [TE] 25 |
| `FloorRear_13mm` | RHA Steel | 13 | 90 (horizontal) | 13 (from below) | 463 | [H] 0.5 in; [TE] 13 |
| `Mantlet_203mm_279max` | Cast Armour Steel | 203; 279 at the gun collar | 0–12 (follows turret face) | 203–279 horizontal, plus 178 turret front behind it outside the gun port | 2,100 | [H] gun shield 8.0–11.0 in; [WT forum] 203 |
| `TurretFront_178mm` | Cast Armour Steel | 178 | 2 at base, 8 at gun height, 43 at roof edge | 180 at gun height | 1,635 | [H] 7.0 in (TE 158, WT 203, see below). Has a 0.80 × 0.56 m opening behind the shield |
| `TurretCheek_L_158mm`, `_R_158mm` | Cast Armour Steel | 158 | 2 / 8 / 43 (plus about 15° plan angle on the cheek facets) | 160 at gun height | 1,431 each | [WP][WT] 158; [TE] 158 at the front of the sides |
| `TurretSide_L_127mm`, `_R_127mm` | Cast Armour Steel | 127 | 2 / 8 / 43 | 128 at gun height | 799 each | [H] 5.0 in; [TE] 127 by the loaders' hatches |
| `TurretBustleSide_L_102mm`, `_R_102mm` | Cast Armour Steel | 102 | 2 / 8 / 43 | 103 at gun height | 1,394 each | [TE] 102 around the cupola and rear |
| `TurretRear_102mm` | Cast Armour Steel | 102 | 2 / 8 / 43 | 103 at gun height | 1,151 | [TE] turret rear 102 |
| `TurretCounterweight_102mm` | RHA Steel | 102 (horizontal) | 0–31 (follows bustle rear) | 102; **204 total** with the turret rear | 853 | [AFV] 4 in welded plate; total matches [WP] 204, [WT] 203, [H] 8.0 in |
| `TurretRoofFront_38mm` | RHA Steel | 38 | 90 (horizontal) | 38 (from above) | 1,213 | [TE] 38 front; [H] top 1.5 in |
| `TurretRoofRear_25mm` | RHA Steel | 25 | 90 (horizontal) | 25 (from above) | 692 | [TE] 25 rear |
| `TurretFloor_25mm` | RHA Steel | 25 | 90 (horizontal) | 25 (from below) | 1,353 | [A] thickness; [TE] "floor welded in" |
| `Cupola_51mm` | Cast Armour Steel | 51 | 0 | 51 | 216 | [A]. Its top sets the 3,223 mm height [H] |
| `CupolaHatch_25mm` | Cast Armour Steel | 25 | 90 (horizontal) | 25 (from above) | 89 | [A] |

The cast turret wall is one shell built as an outer surface plus an inner offset surface, split into constant-thickness regions. Each region is a closed solid, and neighbouring regions share their boundary faces. The wall leans inward with height: 2° at the base, 8° at gun height and 43° at the roof shoulder. The "angle" column gives this inclination in the vertical plane. In plan the casting is rounded with a 0.55 m corner radius, so the horizontal obliquity also varies around the turret.

## Other components (`t34_full.obj` only)

| Object(s) | Material | Thickness / form | Angle | LOS | Mass (kg) | Source |
|---|---|---|---|---|---|---|
| `Gun_Barrel_120mm_T53` | RHA Steel | Tube with a 120 mm bore. Outer Ø210 mm at the muzzle, Ø360 mm at the shield | — | — | 3,145 | [WP] 120 mm T53 L/60; length from [H] 11,773 mm; profile [A] |
| `Gun_Breech` | RHA Steel | Solid 0.50 × 0.50 × 0.55 m | — | — | 1,079 | [A] |
| `Gun_RecoilCylinder_L`, `_R` | RHA Steel | Ø120 mm solid | — | — | 83 each | [A] |
| `Track_L`, `Track_R` | Mild Steel | Continuous band 711 mm wide, 40 mm thick | — | — | 3,448 each | [H] 711 mm; [TE] T80E3. Band thickness [A] |
| `RoadWheel_L1`–`L8`, `RoadWheel_R1`–`R8` | Mild Steel | Dual Ø660 mm, with hub, webs and rims | — | — | 274 each | [TE] 8 dual wheels per side; 26 in diameter [A] |
| `ReturnRoller_L1`–`L7`, `ReturnRoller_R1`–`R7` | Mild Steel | Dual Ø220 mm | — | — | 47 each | [TE] 7 per side |
| `Idler_L`, `Idler_R` | Mild Steel | Dual Ø620 mm, front | — | — | 257 each | [TE] |
| `Sprocket_L`, `Sprocket_R` | Mild Steel | Ø740 mm, rear drive, teeth not modelled | — | — | 570 each | [TE] |
| `FinalDrive_L`, `FinalDrive_R` | Mild Steel | Ø440 mm housings outside the hull | — | — | 115 each | [A] |
| `Fender_SandShield_L_6mm`, `_R_6mm` | Mild Steel | 6 mm, L-section, width over shields 3.80 m | — | — | 106 each | [H] width 3,802; 6 mm [A] |
| `Firewall_13mm` | Mild Steel | 13 mm | 0 | 13 | 406 | [A] |
| `Engine_Crankcase_AV1790` | Aluminium 6061-T6 | Solid envelope 0.55 × 0.35 × 1.40 m | — | — | 728 | [WP] AV-1790-5A; envelope [A] |
| `Engine_CylBank_L`, `_R` | Aluminium 6061-T6 | Solid 0.28 × 0.40 × 1.30 m | — | — | 393 each | [A] |
| `Transmission_CD850` | Aluminium 6061-T6 | Solid 1.60 × 0.55 × 0.50 m | — | — | 1,188 | [WP] CD-850-1; envelope [A] |
| `FuelTank_L_Gasoline`, `FuelTank_R_Gasoline` | Gasoline | Fuel volume only, 2 × 0.672 m³ = 1.343 m³ (355 US gal) | — | — | 497 each | [WP] 350 US gal; location [A] |

No crew and no ammunition are modelled. The 34 rounds of separate-loading ammunition, with their propellant, are left out.

## Where the sources disagree, and other assumptions

1. **Turret front.** Hunnicutt gives 178 mm (7.0 in), Tank Encyclopedia 158 mm and War Thunder 203 mm. I used **178 mm** because Hunnicutt's figure is the only one specific to the T34. War Thunder's 203 matches the gun-shield value, and the 203–279 mm gun shield covers most of the face anyway. The Wikipedia range of 203–305 combines shield and face.
2. **Turret sides.** Hunnicutt gives 127 mm (5.0 in), while Wikipedia and War Thunder give 158 mm. Tank Encyclopedia explains the difference: the casting tapers from 158 mm at the front to 127 mm by the loaders' hatches and 102 mm at the bustle. I modelled that graded casting.
3. **Turret rear.** The rear wall is a 102 mm casting plus a 102 mm counterweight plate, 204 mm in total. This agrees with all sources. The counterweight is assumed to be rolled plate (RHA), since sources describe it as a "plate welded" on.
4. **Hull roof.** Hunnicutt gives 1.5 in (38 mm) for the T34. Tank Encyclopedia gives 25/13 mm for the T29. I used 38 mm over the fighting compartment and 25 mm for the engine deck. The engine-deck value is my compromise.
5. **Hull sides.** Hunnicutt's "3.0–2.0 in" is read, as Tank Encyclopedia states, as 76 mm for the fighting compartment and 51 mm for the engine compartment. It is applied to both the sponson sides and the lower sides. The brief's "76 upper / 51 lower" is a different reading, which I did not use.
6. **Lower front plate.** Tank Encyclopedia gives 58° "at the centre of the plate", which implies a curved, probably cast, nose. I modelled it as a flat plate at 58°. Its material is Cast Armour Steel, which is an assumption. The hull is known only to be a "welded assembly of cast and rolled armour". The UFP is RHA.
7. **Wikipedia's 228 mm "effective" UFP figure.** This does not follow from 102 mm @ 54°. The actual LOS is 102 / cos 54° = 174 mm, so I did not use 228.
8. **Hull cross-section.** These dimensions are fitted to the overall dimensions, not taken from drawings:
   - sponson width 3.46 m
   - lower hull width 2.24 m
   - nose junction at 1.145 m
   - roof at 1.98 m
   - firewall at z = 1.05
   - turret ring at z = −0.30
   - wheel stations every 0.70 m
9. **Turret shape and gun port.** The turret plan shape, height (2.03–2.93 m), corner radii, mantlet outline (1.70 × 0.80 m) and gun port size are estimates from photographs. The rangefinder bulges are not modelled.
10. **Omitted details:**
    - hatches, periscopes and vision blocks
    - the bow MG ball mount, a known weak spot (War Thunder); the UFP is solid here
    - the coaxial and AA machine guns
    - suspension arms and torsion bars
    - turret basket, ammunition, radios, batteries, exhaust, stowage and fuel-tank walls
11. **Mass-driven approximations:**
    - The track is a continuous 40 mm band, with thickness chosen to give a plausible track mass of about 3.4 t per side.
    - Rubber road-wheel tyres are modelled as steel rims.
    - The engine and transmission are solid aluminium envelopes, sized to about 1.5 t and 1.2 t.
12. **Remaining overlaps.** These come from facets and floating-point noise at touching faces: about 0.17 cm³ each between the first and last road wheel and the track wrap, 0.03 cm³ between roof and UFP, and 0.02 cm³ between floor and LFP. All other contacts are exact face-to-face.

## Validator summary

Commands:

```
python validate_obj.py t34_full.obj --selfcheck --overlap 0.005
python validate_obj.py t34_armor_only.obj --selfcheck --overlap 0.005
```

Both files **PASS**:

- **Watertight:** every object is a single closed, consistently oriented, edge-manifold shell.
- **Volume:** every object has positive signed volume.
- **Self-intersections:** none.
- **Mesh quality:** no degenerate triangles and no pinched vertices.
- **Materials:** every material is one of the simulator names.
- **Axis checks:** pass.
- **Inside-volume cross-check:** the ray-parity "voxel" estimate agrees with the signed volume within 0.85% for every object except the 6 mm fenders, which differ by 7% because of sampling.

### `t34_full.obj`: 87 objects, 63,160 triangles, 10.125 m³, 64,775 kg (64.77 t)

| Material | Objects | Volume (m³) | Mass (t) |
|---|---|---|---|
| RHA Steel | 28 | 4.1725 | 32.754 |
| Mild Steel | 41 | 1.8397 | 14.441 |
| Cast Armour Steel | 12 | 1.7686 | 13.883 |
| Aluminium 6061-T6 | 4 | 1.0007 | 2.702 |
| Gasoline | 2 | 1.3431 | 0.994 |

### `t34_armor_only.obj`: 36 objects, 10,416 triangles, 5.382 m³, 42,248 kg (42.25 t)

This splits into 25.70 t for the hull armour and 16.55 t for the turret group, which includes the 2.10 t mantlet and 0.85 t counterweight. By material it is RHA Steel 28.364 t (24 objects) and Cast Armour Steel 13.883 t (12 objects).

### Comparison with published weights

War Thunder gives 65.8 t. Hunnicutt gives 65,136 kg for the second pilot; the 71.9 t in the Wikipedia infobox is a different, full-load figure. The model's 64.8 t is within about 1.5% of both. That close match is partly coincidental:

- **Not in the model:** about 1.5 t of ammunition, about 0.5 t of crew, the suspension arms and torsion bars, machine guns, stowage and cooling hardware.
- **Heavier than the real parts:** the solid-band tracks, the steel tyres and the solid engine envelopes.

The armour-only total of 42.2 t comes straight from the plate geometry and is the most reliable number here.
