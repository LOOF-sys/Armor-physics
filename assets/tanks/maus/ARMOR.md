# Panzerkampfwagen VIII Maus: armour and material layout

The Maus (Porsche Typ 205) was a 188 t super-heavy tank. Two prototypes were built. V1 ran from December 1943 with a ballast weight instead of a turret. V2 received the only completed turret (turret 1) in June 1944, armed with the 12.8 cm KwK 44 L/55 and a coaxial 7.5 cm KwK 44 L/36.5. The surviving tank at Kubinka is the V1 hull carrying the V2 turret. This model is that vehicle: the hull common to V1 and V2, the V2 turret, and the MB 509 petrol-electric drive (see conflict 1).

| File | Contents |
|---|---|
| `build_maus.py` | Builds everything from scratch: `blender --background --factory-startup --python build_maus.py [-- --no-render]` |
| `maus_full.obj` / `.mtl` | Armour, internals, running gear and guns: 131 objects, 87,008 triangles |
| `maus_armor_only.obj` / `.mtl` | Hull armour shell and turret (walls, roof, floor, basket, mantlet): 30 objects, 5,956 triangles |
| `maus.blend` | The Blender scene, including the preview cameras |
| `parts.csv` | `object,category,label` for every object in `maus_full.obj`, in OBJ order |
| `validate_obj.py` | Copy of the T34 checker. It uses the simulator densities, including Copper (OFHC) 8,960, Lead and Tyre. It requires exactly one shell per object, and recognises tracks by the name `Track_*`, so `HullTrackGuard_*` objects are not counted as tracks. numpy is needed only for `--selfcheck` and `--overlap` |
| `preview_front34.png`, `preview_side.png`, `preview_rear34.png`, `preview_top.png`, `preview_xray.png`, `preview_internals.png` | Workbench renders at 1200 × 700, coloured by material. `preview_internals` hides the hull and turret armour |

## Frame and conventions (checked numerically)

The frame is identical to the T34 model.

- **Units and axes:** metres. Y is up. The front faces −Z, so a shot travelling +Z hits the front. **+X is the tank's right**, so `_L` objects sit at −X.
- **Origin:** the centreline is at x = 0 and track ground contact at y = 0. The hull runs from z = −4.517 to +4.517, centred on 0 (9.034 m).
- **Turret and gun:** the turret is straight ahead and both guns are level.
  - Turret ring centre at z = +1.43; the turret sits well aft, as on the real tank.
  - 12.8 cm gun axis at y = 2.79, the 2,790 mm "Feuerhöhe" [WPde]. The trunnion axis (the axis of the rounded turret front and of the mantlet) is at z = −0.22.
  - The coaxial 7.5 cm is at x = +0.53, y = 2.75, on the right of the main gun [WPde][DRW].
- **Muzzle:** at z = −5.568, the most negative z in `maus_full.obj`. This gives the 10,085 mm length with the gun forward [TE].
- **Bounding box of `maus_full.obj`:** x −1.835 to 1.835, y 0.000 to 3.630, z −5.568 to 4.517. That is 3.670 × 3.630 × 10.085 m.

| Dimension | Model | Sources |
|---|---|---|
| Length, gun forward | 10.085 m | 10.085 [TE]; 10.09 [PW][WPde]; 10.2 [WPen] |
| Hull length | 9.034 m | 9.034 [TE]; 9.03 [RU] |
| Width | 3.670 m | 3.67 [PW][WPde][RU]; 3.70 [TE] (rail limit); 3.71 [WPen]; 3.717 as built [TA] |
| Height (turret roof) | 3.630 m | 3.63 [PW][WPen]; 3.649 [TE]; 3.66 [RU]; roof fittings not modelled |
| Ground clearance (belly) | 0.55 m | 0.50 [WPen]; 0.57 [PW][WPde] |
| Track width / centre distance | 1.100 / 2.355 m | 1.10 [all]; Spurweite 235.5 cm [WPde] |
| Ground contact length | 5.89 m | 19 ft 3 in = 5.87 m [LS] |

- **Armour-only frame:** `maus_armor_only.obj` uses the same frame. Its minimum y is 0.55, the hull belly.
- **How the axes were set:** Blender's OBJ writer is called with `forward=-Z, up=Y`. `verify_export()` re-reads each OBJ and checks the object order, the material names and the axes. `validate_obj.py` repeats those checks.
- **Object order:** internals, running gear, hull, turret, then guns. Because the importer gives later objects priority, armour wins over internals and the guns come last.
- **Material names:** Blender writes `RHA_Steel` and `Copper_(OFHC)`. The script rewrites the `usemtl` and `newmtl` lines back to the exact simulator names.

**Preview colours:** RHA Steel = olive green, Cast Armour Steel = orange/tan (mantlet), Mild Steel = grey, Aluminium 6061-T6 = light blue, Copper (OFHC) = magenta, Gasoline = red.

## Sources

*Panzer Tracts* 6-3 and Jentz's *Panzerkampfwagen Maus* were not available directly. Their figures are used as quoted by [PW], [PN] and Wikipedia; panzerworld cites both books. In the `source` strings inside `build_maus.py` (also stored as object properties in `maus.blend`), **[JD]** means these second-hand Jentz & Doyle figures.

| Key | Source |
|---|---|
| **[PW]** | [panzerworld.com, Panzerkampfwagen Maus](https://panzerworld.com/pz-kpfw-maus), citing Jentz, *Panzerkampfwagen Maus* (1997) and *Panzer Tracts* 6. Gives: 188 t; 10.09 × 3.67 × 3.63 m; clearance 0.57 m; 1.45 kg/cm². Armour: hull front 200, sides and rear 100–180, top 50–100, bottom 50–100; turret front 220–250, sides and rear 200, top 60. MB 509, 2,650 l of fuel. |
| **[PN]** | [panzernet.net, Panzerkampfwagen Maus](https://www.panzernet.net/panzernet/en/tanky/maus.php). Armour: front 200, front track plates 100, sides 180 above the tracks and 100 over the tracks, rear 150, roof 100 over the driver and 50 elsewhere, floor 100 tapering to 50. Turret: 220 front, 200 sides and rear, 60 roof; nearly 55 t. Running gear: 6 bogies per side with 4 road wheels each, return rollers above each bogie. Also: V1 MB 509 petrol, V2 MB 517 diesel; 1,600 l internal plus a 1,000 l drum; 68 × 128 mm and 100 × 75 mm rounds. |
| **[TE]** | [Tank Encyclopedia, Panzerkampfwagen VIII Maus](https://tanks-encyclopedia.com/ww2/nazi_germany/panzer_maus.php). The specification table gives what appear to be measured values. Hull: 205 @ 55, 205 @ 35; track guards 100 @ 10; sponson floor 50 (75°/90°/85°); upper sides 173, skirts 105, inner hull 80; rear 153 @ 40 and 153 @ 30; floor 100/50; roof 103/60. Turret: 215 rounded, 205 @ 30, 205 @ 10, roof 60, basket walls 55, floor 93. Also: 10.085 (9.034) × 3.7 × 3.649 m; two 400 kW Siemens DC generators. Track: 1,100 mm, 29 kg links, 160 per side (4.64 t per side). Hull ring opening 2,959 mm and basket 2,388 mm (British, 1945). Design history: hulls 1–2 have 80 mm inner sides plus a 100 mm skirt. |
| **[WT]** | War Thunder wiki, Maus. The armour table and notes come from the [old wiki](https://wiki.warthunder.com/Maus) (2023 revision, read through web.archive.org). Hull: 200 @ 55, 200 @ 35; sides 180 top and 100 bottom; rear 150 @ 36 and 150 @ 31; roof 50, front roof 100; belly 100 front, 50 elsewhere. Turret: 232 (3–53°), mantlet 240 and 300 around both guns, sides 205 @ 30, rear 200 @ 15, roof 60. Notes: 20 mm internal plates; 100 mm front track plates plus 60 mm spare links; 60 mm sloped deck plates; mantlet cast, everything else rolled. The [new unit page](https://wiki.warthunder.com/unit/germ_pzkpfw_maus) gives hull 200/180/160, turret 232/205/200 and 188 t. |
| **[WPen]** | [Wikipedia, Panzer VIII Maus](https://en.wikipedia.org/wiki/Panzer_VIII_Maus). Infobox: 188 t; 10.2 / 3.71 / 3.63 m; clearance 0.50; armour 220/200/200/180/150. The text says hull 220, sides and rear up to 190, turret up to 240 and mantlet 250. Fuel 2,700 l + 1,500 l. 24 road wheels per side; 68 + 100 rounds. |
| **[WPde]** | [Wikipedia (de), Panzerkampfwagen VIII Maus](https://de.wikipedia.org/wiki/Panzerkampfwagen_VIII_Maus). 10.09 × 3.67 × 3.63 m; clearance 57 cm; Spurweite 235.5 cm; Feuerhöhe 279 cm. 12 road-wheel pairs and 12 support rollers per side. Turret 55 t; V1 188 t (dummy turret), V2 187 t. Fuel 3,200 l + 1,000 l. 7.5 cm KwK 44 L/36.5 coaxial on the right. |
| **[RU]** | [Wikipedia (ru), Маус (танк)](https://ru.wikipedia.org/wiki/Маус_(танк)), after Pavlov & Pavlov (2004) and the Kubinka trials. Hull: 200 @ 55; sides 185, lower 105+80; rear 160 @ 35 and 160 @ 30; floor 55–120; roof 55–105. Turret: 240, mantlet 260, 210 @ 30, 210 @ 15, roof 66. Also: 9,030 / 3,670 / 3,660 mm; two fuel tanks of 1,590 l beside the driver; 61 × 128 and 200 × 75 rounds; two generators, motors in the rear sponsons. |
| **[WW]** | [wikiwarriors.org, Сверхтяжёлый танк Maus](https://wikiwarriors.org/wiki/%D0%A1%D0%B2%D0%B5%D1%80%D1%85%D1%82%D1%8F%D0%B6%D1%91%D0%BB%D1%8B%D0%B9_%D1%82%D0%B0%D0%BD%D0%BA_Maus): mantlet 240, turret roof 65, turret 210 @ 30 / 210 @ 15. |
| **[LS]** | US *Intelligence Bulletin*, March 1946, [lonesentry.com](https://www.lonesentry.com/articles/maus/index.html). Layout: engine behind the driver, generator behind the engine, ammunition in the sponsons beside the generator, motors in the rear sponsons, transmission in the deep hull between them, fuel tanks flanking the driver. Track 43.3 in; ground contact 19 ft 3 in. |
| **[TA]** | [Tank Archives, "Stillborn Maus"](https://www.tankarchives.com/2020/06/stillborn-maus.html). Six bogies per side, each a beam with four interleaved road wheels and two support rollers on top. The turret held 25 × 128 mm and 50 × 75 mm rounds, the hull 36 and 150. Turret and ammunition 51.5 t; built width 3,717 mm. |
| **[DRW]** | [the-blueprints.com, Pz.Kpfw. VIII Maus](https://the-blueprints.com/blueprints/tanks/ww2-tanks-germany-2/87956/view/pzkpfwviii_maus): a 4-view drawing with a 5 m scale bar. It is used only for proportions and positions, with lengths scaled by 0.985 to the 9.034 m hull. |
| **[A]** | Modelling assumption. No source was found for the value. |

Angles are measured from vertical. LOS is t / cos(angle) for a horizontal shot in the plate's plane of slope. For horizontal plates the LOS column gives the thickness seen by a vertical attack.

## Armour components (both OBJs)

All armour is RHA except the mantlet (see conflicts 8–9).

| Object | Material | Thickness (mm) | Angle from vertical (°) | LOS (mm) | Mass (kg) | Source |
|---|---|---|---|---|---|---|
| `UFP_200mm_55deg` (full width) | RHA Steel | 200 | 55 | 349 | 7,534 | [PW][PN] front 200; [WT] 200 @ 55; [TE] 205 @ 55; [RU] 200 @ 55 |
| `LFP_200mm_35deg` (between the tracks) | RHA Steel | 200 | 35 | 244 | 2,104 | [WT] 200 @ 35; [TE] 205 @ 35 |
| `HullTrackGuard_L_100mm_10deg`, `_R_` (above the idlers) | RHA Steel | 100 | 10 | 102 | 439 each | [TE] track guards 100 @ 10; [WT] 100 plus 60 mm spare links; [PN] 100 |
| `HullNoseCheek_L_80mm`, `_R_` | RHA Steel | 80 | 0 | 80 | 22 each | [A] Closes the triangle between the 10° guard and the 35° LFP (see note 6 below) |
| `HullSideUpper_L_180mm`, `_R_` (y 1.00–2.20) | RHA Steel | 180 | 0 | 180 | 13,445 each | [PN][WT] 180; [TE] 173; [RU] 185 |
| `HullSkirt_L_100mm`, `_R_` (outside the track, y 0.62–1.00) | RHA Steel | 100 | 0 | 100 (+180 above) | 2,394 each | [PN][WT] 100; [TE][RU] 105 |
| `HullSideInner_L_80mm`, `_R_` (tub sides behind the running gear) | RHA Steel | 80 | 0 | 80; 180 with the skirt | 2,447 each | [TE] inner hull 80; [RU] "105+80" |
| `HullSponsonFloor_L_50mm`, `_R_` (over the tracks) | RHA Steel | 50 | 90 (horizontal) | 50 (from below) | 3,526 each | [TE] sponson floor 50 (front 75°, middle 90°, rear 85°; modelled flat) |
| `HullRearUpper_150mm_36deg` (full width) | RHA Steel | 150 | 36 | 185 | 4,807 | [PN][WPen] 150; [WT] 150 @ 36; [TE] 153 @ 40; [RU] 160 @ 35 |
| `HullRearLower_150mm_30deg` (between the tracks) | RHA Steel | 150 | 30 | 173 | 1,244 | [TE] 153 @ 30; [RU] 160 @ 30; [WT] 150 @ 31 |
| `HullRearSponson_L_150mm_30deg`, `_R_` | RHA Steel | 150 | 30 | 173 | 500 each | As the lower rear plate; closes the sponson ends above the sprockets |
| `HullRoofFront_100mm` (driver's compartment) | RHA Steel | 100 | 90 (horizontal) | 100 (from above) | 2,570 | [WT] front roof 100; [TE] 103; [PN] 100 over the driver |
| `HullRoof_50mm` (engine deck and fighting compartment, with a Ø2,959 mm ring opening) | RHA Steel | 50 | 90 (horizontal) | 50 (from above) | 4,835 | [WT][PN] 50; [PW] 50–100; [TE] 60; [RU] 55. Ring opening from [TE] |
| `FloorFront_100mm` | RHA Steel | 100 | 90 (horizontal) | 100 (from below) | 1,247 | [PW][PN][WT][TE] 100 at the front |
| `FloorRear_50mm` | RHA Steel | 50 | 90 (horizontal) | 50 (from below) | 2,507 | [PW][PN][WT][TE] 50 |
| `TurretFront_220mm` (rounded) | RHA Steel | 220 (normal) | 40 at the base, 0 at the gun axis, 53 at the top | 220 at the gun axis; 366 near the roof | 5,199 | [PW][PN][WPen] 220; [WT] 232 @ 3–53; [TE] 215; [RU] 240. Has a 0.99 × 0.54 m opening behind the mantlet |
| `TurretSide_L_200mm_30deg`, `_R_` | RHA Steel | 200 | 30 | 231 | 9,309 each | [PN][WPen][WPde] 200; [WT][TE] 205 @ 30; [RU] 210 @ 30 |
| `TurretRear_200mm_15deg` | RHA Steel | 200 | 15 | 207 | 4,706 | [PN][WT] 200 @ 15; [TE] 205 @ 10; [RU] 210 @ 15 |
| `TurretRoof_60mm` | RHA Steel | 60 | 90 (horizontal) | 60 (from above) | 3,190 | [PW][WT][TE] 60; [RU] 66; [WW] 65 |
| `TurretFloor_93mm` (annulus between the basket and the walls) | RHA Steel | 93 | 90 (horizontal) | 93 (from below) | 7,322 | [TE] turret floor 93 |
| `TurretBasket_55mm` (Ø2,388 mm, hangs 0.77 m into the hull) | RHA Steel | 55 | 0 | 55 | 2,433 | [TE] basket walls 55 and diameter 2,388 mm; depth [A] |
| `Mantlet_250mm_300max` | Cast Armour Steel | 250; 300 around the 12.8 cm bore, 300 at the 7.5 cm bore | Concentric with the front (rounded) | 250 at the gun axis; horizontally 280 at the bottom edge and 330 at the top edge. Outside the port the 220 mm front lies behind it: about 470 mm in total | 2,557 | [WPen] 250; [PW] 220–250; [WT] 240, 300 around both guns, cast; [RU] 260 |

The turret walls are built from horizontal sections. Each section is a rectangle with sides sloped at 30° and the rear at 15°. The front is a 220 mm shell concentric with the trunnion axis, with an outer radius of 0.75 m. It runs from 40° below the axis at the base to 53° above it, then continues on the 53° tangent to the roof. This gives WT's "3–53°" face. The mantlet is a concentric 250 mm cylinder segment 10 mm in front of the face, as on the real tank, where the mantlet rotates about the trunnions. Its bores are 0.17 m and 0.085 m in radius.

## Other components (`maus_full.obj` only)

| Object(s) | Material | Thickness / form | Mass (kg) | Source |
|---|---|---|---|---|
| `Gun_Barrel_128mm_KwK44` | RHA Steel | Tube, 128 mm bore, 7.02 m long. Outer Ø0.22 m at the muzzle, Ø0.31 m at the mantlet, Ø0.36 m inside the turret | 3,242 | [PW] 12.8 cm KwK 44 L/55 (Pak 80); 7.02 m barrel [PW80]; position from the 10,085 mm length; profile [A] |
| `Gun_Breech_128mm` | RHA Steel | Solid 0.60 × 0.60 × 0.65 m | 1,837 | [A]. Gun total of 7.0 t from [PW80] |
| `Gun_RecoilCylinder_L`, `_R` | RHA Steel | Ø0.14 m solid | 245 each | [A] |
| `Gun_Barrel_75mm_KwK44` | RHA Steel | Tube, 75 mm bore, 2.74 m (L/36.5), muzzle at z −2.25 | 212 | [WPde][WT] KwK 44 L/36.5; muzzle position [DRW] |
| `Gun_Breech_75mm` | RHA Steel | Solid 0.30 × 0.30 × 0.45 m | 318 | [A] |
| `Track_L`, `Track_R` | Mild Steel | Continuous band 1,100 mm wide and 30 mm thick | 4,698 each | [all] 1,100 mm; [TE] 160 links × 29 kg = 4.64 t per side. The band thickness is set to give that mass |
| `RoadWheel_L01`–`L12`, `RoadWheel_R01`–`R12` | Mild Steel | 12 stations per side, each a dual wheel (two Ø550 mm discs), 24 wheels per side. Odd stations run in the outer half of the track and even stations in the inner half (interleaved) | 298 each | [WPde] 12 pairs per side; [TA][PN] 4 interleaved wheels per bogie; [WPen] 24 per side. Diameter [A] ([DRW] about 530) |
| `BogieBeam_L1`–`L6`, `R1`–`R6` | Mild Steel | 0.80 × 0.115 × 0.94 m envelope of each two-station bogie (beam and volute springs) | 676 each | [TA][PN] 6 bogies per side; envelope [A] |
| `ReturnRoller_L01`–`L12`, `R01`–`R12` | Mild Steel | Ø220 mm, two on each bogie beam | 62 each | [TA] 2 per beam; [WPde] 12 per side |
| `Idler_L`, `Idler_R` | Mild Steel | Ø640 mm, front | 699 each | [WPde][LS] front idler; size [DRW] |
| `Sprocket_L`, `Sprocket_R` | Mild Steel | Ø720 mm, rear, teeth not modelled | 703 each | [WPde][LS] rear sprocket; size [A] |
| `FinalDrive_L`, `FinalDrive_R` | Mild Steel | Ø440 mm housing from the tub side to the sprocket | 294 each | [A] |
| `Engine_Crankcase_MB509` | Aluminium 6061-T6 | Solid 0.40 × 0.35 × 2.05 m, in the central trough | 775 | [PW][WPde] Daimler-Benz MB 509 (DB 603 derivative), 44.5 l; envelope [A] |
| `Engine_CylBank_L`, `_R` | Aluminium 6061-T6 | Solid 0.22 × 0.45 × 1.85 m | 495 each | [A]. The engine totals 1.77 t |
| `Radiator_L`, `Radiator_R` | Copper (OFHC) | 30 mm core slab, 0.8 × 1.6 m, in the sponsons beside the engine | 344 each | [LS][RU] radiators beside the engine; mass [A] |
| `FuelTank_L_Gasoline`, `_R_` | Gasoline | Fuel volume only, 2 × 1.325 m³ = 2,650 l, in the front sponsons beside the driver, shaped to the glacis | 981 each | [PW] 2,650 l; location [LS][RU] |
| `Generator1_Core` / `_Windings` / `_Housing`, `Generator2_*` | Mild Steel / Copper / Mild Steel | Ø0.68 × 0.80 m machines in tandem behind the engine, in the trough: iron r 0.10–0.25, copper 0.25–0.30, housing 0.30–0.34 | 1,029 / 615 / 502 (2,146 per generator) | [TE] two Siemens DC generators of 400 kW; [RU] front one feeds the left motor, rear one the right; [LS] behind the engine. Size and mass [A], about 5 kg/kW, 29% copper |
| `Transmission_ReductionGear` | Mild Steel | Solid 0.60 × 0.40 × 0.90 m in the rear trough | 1,696 | [LS] transmission in the deep hull between the motors; [A] |
| `TractionMotor_L_Core` / `_Windings` / `_Housing`, `TractionMotor_R_*` | Mild Steel / Copper / Mild Steel | Ø0.74 × 0.85 m, in the rear sponsons: iron r 0.10–0.27, copper 0.27–0.32, housing 0.32–0.37 | 1,310 / 701 / 719 (2,730 per motor) | [LS][RU] one motor per track in the rear sponsons. Size and mass [A], 26% copper |
| `AmmoHull_L`, `_R` | Mild Steel | Metal mass only: projectiles and cases, no propellant or explosive. In the sponsons beside the generator | 1,051 each | Count from 68 + 100 [WPen][WPde][PN] split per [TA]: 43 × 128 mm and 50 × 75 mm in the hull. Location [LS]. 39.9 kg of metal per 128 mm round (28.3 kg shot + 11.6 kg case [PW80]); 7.7 kg per 75 mm round [A] |
| `AmmoTurret_L`, `_R` | Mild Steel | As above, on the turret floor at the rear | 688 each | [TA] 25 × 128 mm and 50 × 75 mm in the turret |
| `Bulkhead_DriverEngine_20mm`, `Bulkhead_EngineFighting_20mm`, `Bulkhead_FightingMotor_20mm` | RHA Steel | 20 mm, full interior section at z = −2.10, +0.10 and +2.70 | 647 each | [WT] 20 mm internal plates between the compartments; positions [DRW][LS] |

Crew, the MG 34, the close-defence weapon, hatches, periscopes, the auxiliary engine with its batteries, cooling fans, exhausts and the jettisonable 1,000 l rear fuel drum are not modelled.

## Ammunition data (for projectile presets)

**Gun data:**
- **12.8 cm KwK 44 L/55** (also called Pak 80 / KwK 82): 128 mm bore, 7.02 m barrel, separate-loading two-piece rounds.
- **7.5 cm KwK 44 L/36.5:** fired the 75×243R short-case ammunition of the 7.5 cm KwK 37 L/24 (case number 6354). It did **not** use the KwK 40 case. Its barrel was L/36 rifled to L/32, and the British measured it as about L/36.5 [TE].

**War Thunder values:**
- They come from the datamine [WTd], cross-checked against the unit page [WTw] and the War Thunder data on [BILI].
- WT penetration is mm of RHA at 10 m. Its 30° means a plate tilted 30° from vertical, which is also the German test standard.

| Field | 12.8 cm PzGr 43 | 12.8 cm Sprgr L/5,0 | 7.5 cm PzGr 39 (from the L/36.5) | 7.5 cm Sprgr 34 |
|---|---|---|---|---|
| Type | APCBC-HE-T | HE | APCBC-HE-T | HE |
| Projectile mass | 28.3 kg [PW80][TE][WTd]; 62¼ lb = 28.24 kg loaded [TM p.484] | 28.0 kg [PW80][WTd] | 6.8 kg [PW40][WP39]; 6.86 kg [TM p.411] | 5.74 kg [PW40][WTd]; 12.6 lb [TM p.398] |
| Muzzle velocity | **920 m/s** [PW80][TE] (HWA 1944 manual). Also 940 [WTd], 950 [WP44], 845 [PWT] | **750 m/s** [PW80][WTd] | Not found. **About 440 m/s, estimated:** the L/24's 385 m/s scaled to TE's "> 50 mm" requirement [A]. WT does not model it | Not found. WT uses the L/24's 420 m/s [WTd] |
| Calibre | 128 mm | 128 mm | 75 mm | 75 mm |
| Length | Overall with ballistic cap 496.5 mm (3.88 cal) [PW80]. Body without the cap not found; about 400 mm if a preset needs it [A, cap about 0.75 cal] | 623.0 mm with fuze [PW80] (L/5,0 = 5.0 cal nominal) | 244.5 mm overall without tracer [TM p.398]. Body without the cap not found; about 190 mm [A] | 343 mm with fuze, 295 mm without [TM p.398]; 344.9 mm [PW40] |
| AP cap / ballistic cap | Yes / yes [PW80][WTd] | No / no | Yes / yes [TM p.398] | No / no |
| Explosive filler | 0.55 kg [PW80][WTd]; 1¼ lb (0.57 kg) ethylenediamine dinitrate/RDX/wax 46/18/36 [TM p.485]. WT TNT equivalent 786.5 g [BILI] | 3.60 kg [PW80], type not found. WT: 3.7 kg [WTd] | 18 g RDX/wax 90/10 [WP39]; 20 g [PW40]; WT 17 g | 725 g [PW40]; 30 oz (850 g) amatol 40/60 [TM p.398]; WT 686 g TNT [WTd] |
| Fuze and delay | Bd.Z. 5121 base fuze [TM p.485]; historical delay not found. WT: 1.2 m delay, arms on 19 mm [WTd] | Fuze not found. WT: 0.3 m delay, arms on 0.1 mm [WTd] | Bd.Z. 5103 base fuze [TM p.411]; delay not found | Kl.AZ 23 nose fuze, instantaneous or 0.15 s delay [TM p.417]. WT: 0.2 m |
| Propellant (for reference) | 15.0 kg; complete round 54.9 kg [PW80] | 12.2 kg; round 51.8 kg [PW80] | Not found | Not found |
| WT penetration, 10 m, 0° / 30° | **272 / 208** [WTw][BILI] | 37 mm HE value [WTw]; kinetic 24 / 24 [BILI] | Not offered on the Maus [WTd] | 10 mm HE value [WTw]; kinetic 6 / 6 [BILI] |
| Historical penetration (30°) | 223 / 212 / 200 / 189 / 178 mm at 100 / 500 / 1,000 / 1,500 / 2,000 m at 920 m/s [PW80][DEWP] | n/a | "More than 50 mm" was the requirement for the L/36 [TE] | n/a |
| Core material | Not APCR: steel shot | n/a | Not APCR | n/a |

More historical figures for the PzGr 43:
- 187 / 178 / 167 / 157 / 148 mm at 845 m/s [PWT], probably a different charge.
- Allied: about 8 in (203 mm) at 1,000 yd and 30°, from the Jagdtiger's Pak 44 [LSJ].
- [WP44] gives 312 mm at 500 m. That figure is inconsistent with every other source and is not used.

**PzGr 40/43 (APCR):** there was **no tungsten-core round for the 12.8 cm guns** [DEWP]. Tables that label a row "PzGr 40/43" repeat the PzGr 43 figures. In War Thunder, `128mm_pzrg_40_43` is only the internal name of its 28.3 kg APCBC round. The only sub-calibre design was a projected 12.8/8.8 cm sabot round with a hard core: 245 mm at 1,000 m and 30°, at 1,260 m/s [TE]. Its core material and mass were not found.

**Other rounds War Thunder gives the Maus** [WTd][BILI]:

| Round | War Thunder | Historical |
|---|---|---|
| 12.8 cm PzGr (APC, no ballistic cap) | 26.35 kg, 930 m/s, 0.55 kg filler; 252 / 194 / 89 mm at 0 / 30 / 60° | 26.35 kg at 880 m/s; 189 / 166 / 143 / 127 / 117 mm at 100–2,000 m and 30° [PW80] |
| 12,8/8,8 cm PzGr TS (projected sabot) | 9.85 kg, 88 mm, 1,230 m/s, 64 g filler; 312 / 236 / 98 mm | Projected only [TE] |
| 7.5 cm Hl.Gr 38B (HEAT) | 4.4 kg, 450 m/s, 513 g; 80 / 69 mm (0 / 30°) | 4.57 kg, 450 m/s, 75 mm [PWT] |
| 7.5 cm Hl.Gr 38C (HEAT) | 4.8 kg, 450 m/s, 515 g; 115 / 100 mm | 4.57–4.80 kg, 450 m/s, 100 mm [PWT][PW80] |
| 7.5 cm K.Gr.Rot Nb (smoke) | 6.2 kg, 423 m/s | n/a |
| 7.5 cm K.Gr.rot.Pz. (APCBC-HE), the standard AP round of the short-case family | Not on the WT Maus. WT's KwK 37 has it: 6.8 kg, 385 m/s, 80 g | 6.8 kg at 385 m/s from the L/24; 41 mm at 100 m and 30° [PW24]; ¼ lb TNT [TM p.424] |

Ammunition source keys:
- **[PW80]** [panzerworld 12,8 cm Pak 80](https://panzerworld.com/12-8-cm-pak-80), citing the HWA manual D 1884 (1944), Jentz (1997) and Pawlas W 127.
- **[PWT]** [panzerworld penetration table](https://panzerworld.com/armor-penetration-table).
- **[PW24] / [PW40]** [7.5 cm KwK L/24](https://panzerworld.com/7-5-cm-kw-k-l-24) and [7.5 cm Pak 40](https://panzerworld.com/7-5-cm-pak-40).
- **[TM]** [US TM 9-1985-3, *German Explosive Ordnance* (1953)](https://archive.org/details/TM9-1985-3). Page numbers are given in the table.
- **[WTd]** [War Thunder datamine](https://github.com/gszabi99/War-Thunder-Datamine), `aces.vromfs.bin_u/gamedata/weapons/groundmodels_weapons/128mm_kwk44_user_cannon.blkx` and `75mm_kwk44_l36_user_cannon.blkx`.
- **[WTw]** [War Thunder unit page](https://wiki.warthunder.com/unit/germ_pzkpfw_maus).
- **[BILI]** [War Thunder data, wiki.biligame.com](https://wiki.biligame.com/warthunder/%E9%BC%A0%E5%BC%8F).
- **[DEWP]** [Wikipedia (de), Panzergranate 40](https://de.wikipedia.org/wiki/Panzergranate_40).
- **[WP44]** [Wikipedia, 12.8 cm Pak 44](https://en.wikipedia.org/wiki/12.8_cm_Pak_44).
- **[WP39]** [Wikipedia, Panzergranate 39](https://en.wikipedia.org/wiki/Panzergranate_39).
- **[LSJ]** [Lone Sentry, Pz Jäg Tiger 12.8 cm](https://www.lonesentry.com/ordnance/2009/12/30/pz-jag-tiger-12-8-cm-self-propelled-gun/).

## parts.csv

`parts.csv` lists every object in `maus_full.obj`, in OBJ order, as `object,category,label`. Labels contain no commas. The file is UTF-8 because labels use "°".

| Category | Objects |
|---|---|
| Hull armour | 22 |
| Turret armour | 8 (walls, roof, floor, basket, mantlet) |
| Gun | 6 |
| Running gear | 68 (tracks, 24 wheel stations, 12 bogie beams, 24 return rollers, idlers, sprockets, final drives) |
| Internals | 27 (engine, radiators, fuel, generators, reduction gear, traction motors, ammunition envelopes, bulkheads) |

`build_maus.py` writes this file. `assets/tanks/t34/parts.csv` covers the 87 objects of `t34_full.obj` in the same format: Hull armour 21, Turret armour 15, Gun 4, Running gear 40 (fenders and sand shields included) and Internals 7.

## Where the sources disagree, and other assumptions

1. **Engine of V2.** The brief and [PW] give the MB 509 petrol engine. V1 had it [WPen][WPde][PN]. V2 was refitted in 1944 with the MB 517 diesel [WPen][WPde][RU][PN][TA]. TE's table says "V1 MB 507 petrol, V2 MB 517 petrol", which is garbled. **Decision:** I modelled the MB 509 with petrol-electric drive, as asked. This matches the surviving vehicle, which is the V1 hull with the V2 turret [WPde][PW][PN]. The hull and turret armour is the same either way. The fuel is Gasoline because the simulator has no diesel.
2. **Hull front.** Values: 200 [PW][PN][WT][RU], 205 [TE, measured], 220 [WPen text]. The UFP angle is 55° [WT][TE][RU]; some Russian texts give 52°. [WPde] gives "65°/35°", which mixes angle conventions. **Used 200 @ 55° and 200 @ 35°.**
3. **Upper side.** Values: 180 [PN][WT][WPen], 173 [TE], 185 [RU], 190 [WPen text]. **Used 180.**
4. **Lower side.** The brief's "lower side 100 mm behind the running gear" does not match the sources:
   - The plate behind the running gear is the 80 mm inner hull [TE][RU "105+80"].
   - The 100–105 mm plate is the skirt outside the track [PN][WT][TE][RU].
   - TE's design history explains the variation: 80 mm inner + 100 mm skirt for hulls 1–2, 120 mm inner + 60 mm skirt from hull 7, and 170/90 mm sides from hull 14.
   - **Used 80 mm inner sides and a 100 mm skirt.** The skirt's outer face is flush with the 180 mm side at x = ±1.835. This follows from the 2,355 mm track centres and the 1,100 mm track.
5. **Rear.** Thickness: 150 [PW][PN][WPen][WT old], 153 [TE], 160 [WT new][RU][LS], 190 [WPen text]. Angles: upper 36° [WT], 40° [TE] or 35° [RU]; lower 30° [TE][RU] or 31° [WT]. **Used 150 @ 36° and 150 @ 30°.**
6. **Nose layout.** The 100 mm @ 10° track guards cover the front of the sponsons from y 1.00 to 1.45 [TE][WT][DRW]. Between the tracks, the 35° LFP runs from the belly up to the UFP. Below y ≈ 1.33 the LFP lies behind the guards. Two small 80 mm cheek plates [A] close the triangular gap; without them, the inside of the sponson was open to the front.
7. **Roof and floor.**
   - Roof: 100 mm over the driver [WT][PN][TE 103]. Elsewhere 50 [WT][PN], 60 [TE] (British measurement, 1945) or 55 [RU]. **Used 100 / 50.**
   - Floor: 100 front, 50 elsewhere [all]. **Used 100 / 50.**
   - The split between them is at z = −2.10, the end of the driver's compartment [DRW].
8. **Turret front.**
   - Thickness: 220 [PW][PN][WPen][WPde], 232 @ 3–53° [WT], 215 [TE], 240 [WPen text][RU][LS]. **Used 220**, with WT's 3–53° curvature.
   - Material: the brief and [LS] call the front cast. [WT] lists only the mantlet as cast, and [RU] gives the armour as rolled homogeneous. The turret was a welded Krupp assembly. **Used RHA for the turret body and Cast Armour Steel for the mantlet.**
9. **Mantlet.** Values: 250 [WPen], 220–250 [PW], 240 with 300 around both guns [WT][WW], 260 [RU]. **Used 250, rising to 300 around the bores.**
10. **Turret sides, rear and roof.**
    - Sides: 200 @ 30 [PN][WPen], 205 [WT][TE], 210 [RU]. **Used 200.**
    - Rear: 200 @ 15 [WT], 205 @ 10 [TE], 210 @ 15 [RU]. **Used 200 @ 15.**
    - Roof: 60 [PW][WT][TE], 65–66 [WW][RU]. **Used 60.**
    - The 93 mm turret floor and the 55 mm basket come only from [TE].
11. **Dimensions.**
    - Width: 3.67–3.717 m. **Used 3.67** [PW][WPde][RU].
    - Height: 3.63–3.66 m; the 3.80 in the [WPde] infobox includes fittings. **Used 3.63.**
    - Length with gun: 10.085–10.2 m. **Used 10.085** [TE].
    - Ground clearance: 0.50 [WPen] or 0.57 [PW][WPde]. **Used 0.55.**
12. **Weight.** 188 t [most]; 188.9 t [RU]; V2 with the combat turret 187 t, lighter because of drilled road wheels [WPde]; 207 short tons [LS] (wartime estimate).
13. **Fuel.**
    - Internal capacity: 2,650 l [PW], 2,700 l [WPen], 3,200 l [WPde], 2 × 1,590 l [RU], 1,600 l [PN].
    - Rear drum: 1,000 l [PN][WPde][TA] or 1,500 l [WPen].
    - **Used 2,650 l internal** (the figure that cites Jentz). The jettisonable drum is not modelled.
14. **Ammunition count.** 68 × 128 mm + 100 × 75 mm [WPen][WPde][WT][PN], 61 + 200 [RU][TA], 75 + 200 [PW]. **Used 68 + 100**, with TA's turret share (25 + 50).
15. **Running gear.** The sources look contradictory but are consistent:
    - [WPen] says "24 road wheels per side in six bogie sets".
    - [WPde] gives 12 road-wheel pairs and 12 support rollers per side.
    - [TA][PN] give 6 bogie beams per side, each with 4 interleaved wheels and 2 support rollers.
    - [WW]'s "24 bogies × 2 wheels" is the whole tank.
    - A claim of 12 wheels per side (militaryfactory.com) was rejected.
    - **Used** 12 dual-wheel stations per side, alternating between the inner and outer halves of the track, on 6 beams per side.
    - No source gives the wheel diameter; 550 mm [A] fits the drawing (about 530 mm).
16. **Electric drive.** [TE] gives two 400 kW Siemens DC generators, [RU] two generators and [PN] "the generator". **Used two in tandem behind the engine.** No mass is published for the generators or motors. Sizes are [A]: about 5 kg/kW for the generators, and a similar rating with about 7 kg/kW assumed for the slower traction motors, typical of 1940s DC machines.
17. **Coaxial gun.** [WPde][WPen][WT][PW] give the KwK 44 L/36.5. [RU] calls it "KwK 40 (36.6 cal)" and [LS] "76 calibers"; both are wrong. **Used L/36.5, 2.74 m**, firing L/24 (75×243R) ammunition [TE].
18. **Geometry fitted to the dimensions and to [DRW], not taken from works drawings:**
    - belly y 0.55; sponson floor y 1.00–1.05; nose junction y 1.45; rear junction y 1.30; roof y 2.20;
    - tub outer half-width 0.61 m (just inside the track's inner edge at 0.6275);
    - turret base half-width 1.63 m; rounded front of R 0.75 m about the trunnions (z −0.22, y 2.79); rear at z 3.65; ring centre z 1.43; walls from y 2.313 to 3.57;
    - idler Ø0.64 at z −3.975; road-wheel stations every 0.5355 m from z −2.793.
19. **Simplifications:**
    - The **sprocket** is drawn at y 0.58, the height of the idler. In [DRW] the track rises to the rear, but a raised sprocket would collide with the 1.00 m sponson floor, so the top run is kept flat under it.
    - The **sponson floor** is flat; TE gives 75°/90°/85°.
    - **Omitted:** the 60 mm sloped deck plates guarding the engine vents and turret ring [WT], the 60 mm spare track links on the front guards [WT], hatches, periscopes, the turret roof fittings, the MG 34 and the suspension arms.
20. **Mass-driven approximations.**
    - The track is a 30 mm solid band, sized to TE's 4.64 t per side.
    - The road wheels, bogie beams, engine and electrical machines are solid envelopes.
    - The ammunition envelopes hold the metal mass only (projectiles and cases). There is no propellant or explosive.
21. **Validator detail.** The traction-motor axes sit at x = ±1.127, y = 1.497. At ±1.125 and ±1.130, one ring of vertices fell exactly on the validator's 5 mm ray grid, and the overlap check reported a false 1,200 cm³ overlap. Offsetting the axes removed it. Re-running the check at h = 0.0049 m on the original position also showed no overlap.

## Validator summary

Commands:

```
python validate_obj.py maus_full.obj --selfcheck --overlap 0.005
python validate_obj.py maus_armor_only.obj --selfcheck --overlap 0.005
```

Both files **PASS**:

- **Watertight:** every object is exactly one closed, consistently oriented, edge-manifold shell.
- **Volume:** every object has positive volume.
- **Self-intersections:** none.
- **Mesh quality:** no degenerate triangles and no pinched vertices.
- **Materials:** every material is one of the simulator names.
- **Axis checks:** pass, and the hull is centred on z = 0 (−4.517 to +4.517).
- **Inside-volume cross-check:** the ray-parity estimate agrees with the signed volume within 0.67% (full) and 0.33% (armour-only).
- **Overlaps:** all are float noise at touching faces:
  - 0.08 cm³ between each track and its first road wheel (wheel facets against the track wrap);
  - 0.07 cm³ between the upper rear plate and the roof;
  - 0.01 cm³ at four other sloped contacts.

### `maus_full.obj`: 131 objects, 87,008 triangles, 24.855 m³, 173,320 kg (173.3 t)

| Material | Objects | Volume (m³) | Mass (t) |
|---|---|---|---|
| RHA Steel | 38 | 15.5287 | 121.900 |
| Mild Steel | 81 | 5.3274 | 41.820 |
| Copper (OFHC) | 6 | 0.3707 | 3.321 |
| Cast Armour Steel | 1 | 0.3253 | 2.554 |
| Gasoline | 2 | 2.6500 | 1.961 |
| Aluminium 6061-T6 | 3 | 0.6533 | 1.764 |

| Component group | Mass (t) |
|---|---|
| Hull armour (22 objects) | 72.40 |
| Turret armour (8 objects; mantlet 2.56, floor 7.32, basket 2.43) | 44.02 |
| Guns (12.8 cm 5.57, 7.5 cm 0.53) | 6.10 |
| Running gear: tracks 9.40, road wheels 7.15, bogie beams 8.11, return rollers 1.49, idlers 1.40, sprockets 1.41, final drives 0.59 | 29.53 |
| Internals: engine 1.77, radiators 0.69, fuel 1.96, generators 4.29, reduction gear 1.70, traction motors 5.46, ammunition metal 3.48 (hull 2.10, turret 1.38), bulkheads 1.94 | 21.28 |
| **Total** | **173.32** |

### `maus_armor_only.obj`: 30 objects, 5,956 triangles, 14.830 m³, 116,417 kg (116.4 t)

This is 72.40 t of hull armour and 44.02 t for the turret group. By material it is RHA Steel 113.863 t (29 objects) and Cast Armour Steel 2.554 t (1 object).

### Comparison with published weights

The model weighs **173.3 t, 92.2% of the 188 t** usually quoted [PW][WPen][TE]. That is 14.7 t short; [WPde] gives 187 t for V2.

- **The turret group matches:** turret armour 44.0 t + guns 6.1 t + turret ammunition 1.4 t = 51.5 t. [TA] gives 51.5 t for "the turret and ammunition", and [WPde], [PN] and [TE] give 50–55 t.
- **The shortfall is in the hull and chassis.** Not modelled:
  - 60 mm deck and vent guard plates and spare track links: roughly 2–4 t;
  - cooling system (fans, ducts, water, oil) and the auxiliary engine with its batteries: about 2–3 t;
  - propellant for 168 rounds: about 1.1 t;
  - crew: about 0.5 t;
  - suspension springs and arms beyond the beam envelopes, hatches, periscopes, traverse gear, MG and stowage: a few tonnes.
- **Thinner than measured:** the nominal 200/180/150 mm plates are used rather than TE's measured 205/173–185/153–160 mm.

The armour-only total of 116.4 t comes straight from the plate geometry and is the most reliable number here.
