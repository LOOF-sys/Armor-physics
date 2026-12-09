# ArmorSim experimental validation

ArmorSim has so far been compared only with analytic models (Tate-Alekseevskii). This
document covers its comparison with published experiments:

- the reference datasets and their sources (`assets/validation/*.csv`);
- how the runner (`ArmorValidate.exe`, source in `src/validate/`) models each experiment;
- the baseline results with signed errors and runtimes;
- what the errors say about the physics.

Re-run the runner after every physics change and compare against the baseline (section 6).

## 1. Quick start

```
cmake -S . -B build-validate -G "Visual Studio 17 2022" -A x64
cmake --build build-validate --config Release --target ArmorValidate

build-validate\Release\ArmorValidate.exe --list                 (cases, references, data warnings)
build-validate\Release\ArmorValidate.exe --core --quick --threads 4
build-validate\Release\ArmorValidate.exe --core --quick --threads 4 --advanced --label advanced
build-validate\Release\ArmorValidate.exe --compare A.csv B.csv --label-a legacy --label-b advanced
```

Run it from the repository root so that `assets/validation` resolves, or pass `--data DIR`.

| Option | Meaning |
|---|---|
| `--list` | List the selected cases with their reference values, then exit. |
| `--case a,b,...` | Select by case id, category (`taylor`, `longrod`, `hugoniot`, `spall`, `concrete`, `ceramic`, `oblique`) or id substring. The default is every case. |
| `--core` | Restrict to the representative subset in `assets/validation/core_cases.txt`: 50 cases, about 3 h on 4 threads. |
| `--quick` | Default. Uses each case's quick resolution: 6 particles across a rod, 8 across a Taylor cylinder, 4 across a concrete penetrator, 11 layers through a Hugoniot flyer, 15 through a spall target. |
| `--fine` | Uses each case's fine resolution: about twice the quick N, for about 16x the cost. |
| `--particles-across N` | Override N for every selected case. N counts particles across the case's characteristic length. |
| `--advanced` / `--legacy` | Set `SimSettings::advancedMaterials` on or off. Advanced means JC damage, JH-2, RHT, Mie-Grueneisen and the finite-strain J. Without either flag, the core default is used. |
| `--threads N` | Number of OpenMP threads (default 4). |
| `--no-scale` | Run the experiment at its true size, at the nearest precision level, instead of replica-scaling it (see 3.1). |
| `--target-radius-d R` | Radius of semi-infinite targets, in projectile diameters (default 5). |
| `--hardness-scaling` | Scale the RHA Johnson-Cook A and B by target BHN / 300. Off by default. |
| `--anvil rigid\|elastic` | Taylor anvil: fixed particles (default) or a thick hard-steel block. |
| `--time-factor F` | Multiply every end-time cap by F. |
| `--dry-run` | Build every scene and report particle counts without running. |
| `--compare A.csv[,..] B.csv[,..]` | Write a side-by-side report of two result sets, per case and per category. No simulation is run. |
| `--out DIR`, `--label TEXT`, `--quiet` | Output folder, file-name suffix, and suppression of progress lines. |

**Output.** Each run writes these files to `validation_results/`:

- `<date>-<mode>[-label].csv`: one row per case and metric, with experiment, simulation, signed % error, resolution, particles, steps, wall time, energy closure, status, source and notes;
- `<date>-<mode>[-label].md`: per-category statistics (mean and RMS error), long-rod error trends against velocity and L/D, per-case tables, and case details;
- `<date>-<mode>[-label]-history/<case>.csv`: a time history for each case (penetration, rod velocity, gauge or free-surface velocities).

The report files are rewritten after every case, so an interrupted run still leaves usable partial results.

**Energy closure** is reported for every case:
`(KE + elastic + heat + cold work + escaped) / initial KE - 1`. A result whose energy closure
is beyond about ±10% comes from a run that created or destroyed energy, and should not be
trusted even when it happens to land near the experiment.

## 2. Reference data

All data are in `assets/validation/`, one CSV per category. Every row carries a `source` key,
which is defined in `sources.csv` (45 entries, merged from `sources_*.csv`), and a `data_type`:

- `measured`: tabulated in the source;
- `digitized`: read off a published plot;
- `fit`: computed from a published empirical fit. Fit rows are reported but excluded from the headline statistics.

Values that the compilers derived themselves (for example P/L from P and L, or a spall
strength from a tabulated pullback) are flagged in the `notes` column. The notes also record
the table, page and test number of each value.

| File | Rows | Content |
|---|---:|---|
| `long_rod_rha.csv` | 36 (30 measured, 6 fit) | Tungsten heavy alloy (31) and DU (5) rods into semi-infinite RHA / HzB armour steel; L/D 10–32; 957–2409 m/s; BHN 232–270 |
| `taylor.csv` | 12 (6 measured, 6 digitized) | Taylor anvil tests: OFHC copper and Armco iron (Johnson & Cook 1983 tests, re-tabulated), 4340 steel (digitized from JC1983 Fig. 9), 93W heavy alloy |
| `jc_materials.csv` | 12 | The Johnson & Cook (1983) Table 1 constants used for the Taylor cylinders |
| `hugoniot.csv` | 35 (12 fits, 23 points) | Us–up fits and tabulated shots: iron (alpha and epsilon branches), 304 stainless steel, tungsten, copper, 2024 and 6061 aluminium |
| `spall.csv` | 22 | RHA, 4340 and HY-100 steels (University of Dayton 1981/85); OFHC copper (Los Alamos 2012); M2 copper (Razorenov & Kanel 1992) |
| `concrete.csv` | 29 (27 with a depth) | 4340 steel ogive-nose projectiles (26.9 / 20.3 / 30.5 mm) into 32–63 MPa concrete at 277–1358 m/s |
| `ceramic.csv` | 21 | Tungsten-alloy rods through alumina tiles on steel backings (Lundberg et al. 1996, three scales); W rods into confined AlN (Orphal et al. 1996, digitized) |
| `oblique_plate.csv` | see 2.7 | Full-calibre AP / APCBC shot against oblique RHA plates (perforation outcome, residual velocity, ballistic limits) |
| `core_cases.txt` | 50 ids | The `--core` subset |

### 2.1 Long rods into semi-infinite RHA

- **Hohler & Stilp (EMI).**
  - 12 tests, D17.6 sintered tungsten alloy rods with flat faces, into HzB armour steel (BHN 255) at L/D 10, 20, 22.5 and 32.
  - Tabulated in Anderson, Morris & Littlefield, *A Penetration Mechanics Database*, SwRI Report 3593/001 (1992), DTIC ADA246351, App. A. Primary publications: Hohler & Stilp, *Hypervelocity impact of rod projectiles with L/D from 1 to 32*, IJIE 5 (1987) 323–331, doi:10.1016/0734-743X(87)90049-2, and Proc. 8th ISB (1984).
- **Sorensen, Kimsey, Silsby, Scheffler, Sherrick & de Rosset**, *High velocity penetration of steel targets*, IJIE 11 (1991) 107–119, doi:10.1016/0734-743X(91)90034-D.
  - 4 tests read directly from the paper: X27 rods at L/D 20, at full scale (L 300 and 380 mm) and half scale, into RHA (BHN 269) at 1.9–2.3 km/s.
- **Taken from the SwRI database (Anderson et al. 1992):**
  - Silsby (1984, 8th ISB): 3 tests, L/D ≈ 23;
  - Woolsey (1990, 1991; MTL): 4 tests, L/D 10 and 20;
  - Magness & Farrand (1990 Army Science Conf.): DU and 93W rods of equal mass;
  - Keele, Rapacki & Bruchey (1990, 12th ISB): 3 tests, 730 g DU rods.
- **Fits**, excluded from the statistics:
  - Lanz–Odermatt semi-infinite equation (www.longrods.ch, 2022): P/L = a / tanh(b0 + b1 L/D) · sqrt(ρp/ρt) · exp(−(c0 + c1 BHN) BHN / (ρp v²)), with a = 0.921, b0 = 0.283, b1 = 0.0656, c0 = 138, c1 = −0.10, v in km/s and densities in kg/m³;
  - Anderson, Walker, Bless & Partom, *On the L/D effect for long-rod penetrators*, IJIE 18 (1996) 247–264, doi:10.1016/0734-743X(95)00028-3, Eq. 5: P/L = −0.209 + 1.044 v − 0.194 ln(L/D).

### 2.2 Taylor impact

- **OFHC copper and Armco iron (solid data):** the Johnson & Cook tests from *A constitutive model and data for metals subjected to large strains, high strain rates and high temperatures*, Proc. 7th Int. Symp. Ballistics (1983) 541–547.
  - Johnson & Cook show these tests only as drawings, so the numbers come from Zerilli & Armstrong, J. Appl. Phys. 61 (1987) 1816, doi:10.1063/1.338024, Tables III and IV, and from Holmquist & Johnson, NSWC TR 88-250 (1988).
  - The length labels in the Johnson & Cook figure are computed results, not test data, and are not used.
- **4340 steel (digitized):** read from JC1983 Fig. 9, ±2–3% on length. The L0 of the 343 m/s test is partly illegible in the scan.
- **93W-3.5Ni-3.5Fe heavy alloy (weak):** Hafızoğlu & Durlu, IJIE 121 (2018) 44, doi:10.1016/j.ijimpeng.2018.07.001.
  - Digitized from a plot. The target was a ~45 HRC block rather than a rigid anvil, and the specimens cracked.
- The cylinders use the Johnson & Cook (1983) Table 1 constants (`jc_materials.csv`) rather than the built-in materials.

### 2.3 Shock Hugoniot

- **Marsh (ed.), *LASL Shock Hugoniot Data*, University of California Press (1980):**
  - linear Us = c0 + s·up fits, with the span of the tabulated shots taken as the up range;
  - 2–4 tabulated shots per material for iron, 304 stainless, tungsten (19.2 g/cm³), copper, and 2024 and 6061 aluminium.
- **Iron alpha (bcc) branch below the ~13 GPa transition:** Thomas, Hawkins, Matthes, Gray et al., J. Appl. Phys. 123 (2018) 175902, doi:10.1063/1.5019484. Gives three symmetric Fe-on-Fe shots and fits, including a combined fit for iron and steels (1018, HY-100, A36, RHA).
- **Iron epsilon branch:** Brown, Fritz & Hixson (2000).
- **Copper:** Mitchell & Nellis (1981), via Chau et al. (2010).
- No 4340 or tungsten-heavy-alloy Hugoniot was found.

### 2.4 Spall

- **RHA (Rc 33) and 4340 (Rc 30):** Bless, *Spall Criteria for Several Metals*, AFWAL-TR-81-4040 (1981).
  - VISAR pullbacks at 356–854 m/s.
  - The spall strengths are 0.5·ρ0·C_L·Δu. The report's printed averages only come out with C_L, not the bulk speed.
- **HY-100 with 1020 steel flyers:** Rajendran & Bless, AFWAL-TR-85-4009 (1985).
  - The spall strengths are printed, but Δu, ρ and C_L are not.
  - The runner assumes C_L = 5.9 km/s (column `c_eff_ms`).
- **Annealed OFHC copper:** Escobedo, Dennis-Koller, Cerreta et al. (Los Alamos, SCCM 2011, DYMAT 2012, SEM 2012).
  - Uses ρ0·C0·Δu / (1 + C0/C_L).
  - Six of the eight shots use z-cut quartz flyers, for which there is no built-in material.
- **M2 copper:** Razorenov & Kanel (1992), via Antoun, Seaman & Curran, DSWA-TR-96-77 Vol. 2 (1998).
  - Uses Kanel's 0.5·ρ0·c_b·(Δu + δ).
  - The 0.2–0.4 mm flyers need N ≥ 31 to resolve.

### 2.5 Concrete

- **Forrestal, Cargile & Tzou**, SAND-92-2513C (1993), doi:10.2172/10180160.
  - 11 shots, 26.9 mm, 0.9 kg, 4340 Rc 43–45 projectiles into 32–40 MPa concrete at 277–800 m/s.
  - The projectile is hollow, with a 10.1 mm cavity.
  - The CRH is 2.0 per Forrestal et al. 1994 Table 1 and the dimensioned nose; the figure caption says 3.0.
- **Forrestal, Frew, Hanchak & Brar**, *Penetration of grout and concrete targets with ogive-nose steel projectiles*, IJIE 18 (1996) 465–476, doi:10.1016/0734-743X(95)00048-F.
  - Solid CRH-3 rods of 20.3 mm and 0.478 kg into 62.8 MPa concrete, and of 30.5 mm and 1.6 kg into 51.0 MPa concrete, at 405–1224 m/s.
- **Forrestal model** (IJIE 15 (1994) 395): P = m / (2πa²ρN) · ln(1 + NρV1² / (S fc)) + 4a, with S ≈ 82.6 fc^−0.544.

### 2.6 Ceramics

- **Lundberg, Westerling & Lundberg**, *Influence of scale on the penetration of tungsten rods into steel-backed alumina targets*, IJIE 18 (1996) 403–416, doi:10.1016/0734-743X(95)00049-G.
  - 12 tests with flat L/D-15 tungsten-alloy rods (D = 2, 5 and 10 mm) at 1.5 and 2.5 km/s.
  - The targets are unconfined 99.7% alumina cylinders glued to steel backings. The rods perforate the alumina, and P includes the penetration into the steel.
- **Orphal, Franzen, Piekutowski & Forrestal**, IJIE 18 (1996) 355–368: confined AlN, 9 points digitized.
  - AlN has no built-in material, so these cases fail with "no built-in material".
- The SiC (Orphal & Franzen 1997) and B4C (Orphal et al. 1997) papers could not be accessed.

## 3. How the cases are modelled

### 3.1 Resolution and replica scaling

Each case has a characteristic length resolved by N particles (`--particles-across`):

- rod or penetrator diameter for long rods, ceramics, concrete and Taylor tests;
- flyer thickness for the Hugoniot;
- target thickness for spall.

Precision levels are powers of two apart (spacing = 2^level × 0.25 nm). By default the runner
picks the nearest level and **replica-scales the whole experiment by a factor between 0.71 and 1.41**
so that the characteristic length is exactly N spacings. Replica scaling leaves stresses,
velocities, strains, P/L and Lf/L0 unchanged. Only the logarithmic strain-rate term of
Johnson–Cook breaks it, by about 0.5% for C = 0.014; conduction is negligible over
microseconds and gravity is off. All reported lengths and times are converted back to
experiment scale, and each case reports its scale factor and spacing. `--no-scale` runs the
true size at the nearest level instead, so N is then only approximate.

Gravity and the ground plane are off in every case, and the mode is `TestMode::Structure`.

### 3.2 Long rods (and ceramics) into semi-infinite targets

- **Projectile:** a flat-faced cylinder (`ProjectileKind::Cylinder`) of the test's L and D.
  - The rod is the built-in *Tungsten Heavy Alloy* or *Depleted Uranium*, with the density of the test.
  - Hemispherical noses are modelled flat; this matters little at L/D ≥ 10.
- **Target:** a cylinder of *RHA Steel* coaxial with the shot.
  - The radius is 5 D (`--target-radius-d`), about 3.5 crater diameters.
  - The depth is 1.3 P_exp + 4 D, so a rod that over-penetrates by more than ~30% perforates and is flagged as a lower bound.
  - The lateral edge ring is fixed (`AnchorKind::Edges`) to stand in for the surrounding semi-infinite material and to stop the block drifting.
  - The target is `sleepUntilHit`.
  - Target hardness differences (BHN 232–270 against the built-in ~300 BHN RHA) are not corrected unless `--hardness-scaling` is given.
- **Measurement:** `stats().penetration` (deepest projectile particle beyond the entry face) once the run ends.
  - The run ends when penetration grows by less than max(0.3% L, h/4) over 0.2 L/v, after at least L/v.
  - It also ends on perforation, or at a cap of 4·max(L, P_exp)/v.
  - The analytic Tate–Alekseevskii estimate (`estimatePenetration`, built-in materials) is reported next to each case as `P_Tate`, with its own error against the experiment.
- **Ceramic tiles (Lundberg):**
  - The alumina tile has the test's diameter and thickness and a free lateral surface. It is a separate body, in contact only, like the glued joint.
  - The steel backing is built-in RHA, cut to the 5 D semi-infinite radius and to the depth needed.
  - Layer counts are odd, so the tile and the backing sit exactly one spacing apart.

### 3.3 Concrete

- **Projectile:** a `LongRod` with no fins.
  - The nose is a cone of the ogive's length, D·sqrt(CRH − 1/4). The solver has no ogive shape, so the nose factor is 0.083 against 0.106 for a CRH-3 ogive.
  - Mass is matched to the test (`referenceMass`, scaled by the replica factor cubed).
  - The steel is *High-Hardness Steel*, since the projectile stays essentially rigid.
- **Target:** *Concrete (C40)* with yieldA = fc of the test and tensile = fc/10, the same ratios as the built-in material, and the test's density.
  - Radius 6 D (or the test's radius if smaller), depth 1.4 DOP + 4 D, lateral edge fixed.
- **Quick resolution** is N = 4: the rigid projectile's runs last ~2 DOP/v, so time steps dominate the cost.

### 3.4 Taylor impact

- **Projectile:** a flat cylinder (`ProjectileKind::Cylinder`) with the test's L0, D0 and velocity.
  - Its material is a copy of the built-in metal (copper, Mild Steel for Armco iron, RHA for 4340, WHA) with the Johnson & Cook 1983 A, B, n, C, m, Tm, cp and density.
- **Anvil:** a 6 D0 square plate of fixed particles (`AnchorKind::Rigid`). `--anvil elastic` uses a thick hard-steel block instead.
- **Measurement:** the final length and footprint diameter come from the attached rod particles (those with at least one intact bond):
  - Lf = L0 · (z extent + h)/(z extent at t = 0 + h);
  - Df = D0 · (2·r_max at the impact face + h)/(the same at t = 0);
  - each particle stands for a cube of side h, and the final/initial ratios cancel the lattice sampling of the original surface.
- **End of run:** 3 elastic transit times after the intact rod's mean velocity falls below 2% of v0, or a cap of 5 L0/v0.

### 3.5 Shock Hugoniot (symmetric flyer plate)

- **Setup:** a flyer of material X at v = 2·up onto a target of X, so up = v/2 exactly for any equation of state.
  - The flyer is **bonded to the target at t = 0**, an ideal impact plane. With the contact model in the loop, the flyer–target interface rang at ±50% of up at high pressure.
  - The flyer has 11 layers (quick), the target ≥ 17, and the plate radius is 2.5× the gauge depth; the lateral release does not reach the gauges in time.
- **Measurement:** Us = (gauge spacing) / (difference of the half-up arrival times) at two Lagrangian gauges, target layers 2 and N−1, each averaged over r < 0.3 R.
  - The gauge-1 plateau velocity is reported as `up`. It should equal v/2, and its error flags a state that is not sustained.
- **Materials:** iron is modelled with the built-in Mild Steel, 304 with RHA, W with pure tungsten, Cu with copper, and Al with 6061-T6, each with the reference density. The iron α–ε transition is not modelled.

### 3.6 Spall

- **Setup:** the test's flyer and target thicknesses, with 15 layers through the target (quick) and the flyer rounded to an odd layer count.
  - A case fails as "under-resolved" if that rounding is off by more than 25%.
  - The plate radius is max(3 target, 6 flyer) thicknesses. The flyer is a separate body (contact), so it can separate in tension as in the experiment.
- **Measurement:** the free-surface velocity of the rear layer within r < R/4, sampled every step.
  - The pullback Δu is the first peak minus the following minimum.
  - The spall strength is σ = 0.5·ρ0·c_eff·Δu with the reference's own reduction: c_eff = 2σ_exp/(ρ0·Δu_exp) when the reference gives both values, otherwise `c_eff_ms`.
  - The pullback is also compared directly where the reference gives it.
  - The layer with the most broken bonds is reported as the spall plane.

### 3.7 Full-calibre AP shot against oblique plates

- **Projectile:** steel shot as `ProjectileKind::APCBC`, a body plus a cone nose of the ogive's length.
  - Capped shot (APC / APCBC) gets an AP cap of RHA steel over 40% of the nose. The ballistic windshield is not modelled, but its mass is included through `referenceMass`.
  - Uncapped AP shot has no cap. Fragment simulators and blunt shot are flat cylinders (`Cylinder`).
  - The body is *High-Hardness Steel* (Rc 50–60 class).
  - If L is missing, it is derived from the mass as a solid steel body plus nose.
- **Plate:** a *RHA Steel* box of the exact test thickness, rotated about x by the obliquity (as in scene presets 15/16).
  - Size max(5 D, 3 T) × that / cos θ (capped at 3×), edges clamped (`AnchorKind::Edges`), `sleepUntilHit`.
  - The per-part mass correction keeps the true areal density even though the lattice quantises the thickness.
- **Perforation criterion:** at least 30% of the projectile mass is behind the plate's rear face (signed distance along the plate normal) and moving away from it.
  - The residual velocity is the speed of that mass.
  - Runs end 1.5 L/v after perforation, or when the shot has stopped or ricocheted (everything left in front of the plate, moving away), or at a cap of 8 (LOS + L)/v.
  - **The core's `stats().perforated` is reported only as a cross-check.** Before the core switched to armour columns along the shot line, the flag fired whenever a projectile particle passed the plate's furthest point along the line of fire, so a ricochet sliding down a sloped plate read as a perforation. In the T14E3 vs 200 mm at 55° check (section 4), the old flag was set although 0% of the shot got behind the plate. The column version (`stats().penetration` / `perforated` per armour column, latched) agrees with the plate-normal criterion used here.
- **Metrics:**
  - shot records: perforated yes/no (agreement count), and Vr where the test reports it;
  - ballistic-limit rows: the simulated V50, found by four bisection shots on [0.6, 1.4] × V50_exp (±5% resolution), as a % error.

### 3.8 Material mapping

| Experiment material | Built-in base | Overrides |
|---|---|---|
| WHA (90–97% W) | Tungsten Heavy Alloy | density |
| DU-0.75Ti / U-3/4Ti | Depleted Uranium | density |
| RHA, HzB, 4340, HY-100, 304 | RHA Steel | density (Hugoniot); JC 1983 4340 constants (Taylor) |
| Armco iron, iron, 1020 | Mild Steel | JC 1983 Armco constants (Taylor) |
| OFHC / M2 copper | Copper (OFHC) | JC 1983 constants (Taylor), density |
| pure W | Tungsten (pure) | density |
| 2024 / 6061 aluminium | Aluminium 6061-T6 | density |
| alumina | Alumina Ceramic | density |
| concrete | Concrete (C40) | fc, tensile = fc/10, density |
| quartz, AlN | — | not available: case fails |

## 4. Baseline results

(results are filled in below once the runs finish)

## 5. What the errors suggest

## 6. Re-running after a physics change

1. Rebuild: `cmake --build build-validate --config Release --target ArmorValidate`.
2. Run the subset: `ArmorValidate --core --quick --threads 4 --label <tag>`. This takes about 3 h; `--case taylor,hugoniot,spall` takes about 10 min.
3. Compare: `ArmorValidate --compare validation_results/<baseline>.csv validation_results/<new>.csv --label-a before --label-b after`. This writes `validation_results/compare-*.md`, with per-category mean and RMS error and a per-case table of both errors, energy closure and runtime.

Notes:

- **Non-determinism.** The solver is not bit-for-bit deterministic, so repeat runs differ by about 1–3% on Taylor lengths and long-rod depths.
- **Material sensitivity studies.** `--mat "RHA Steel:A=800,B=500"` overrides built-in material fields before a run, using the material-editor keys and units.
- **Adding a case.** Add a row to the relevant CSV, with its source key in `sources_*.csv` (and re-merge into `sources.csv`); no code change is needed.

## 7. Limits of the runner and core API notes

What the runner cannot do yet, and the core changes that would remove the limit:

1. **Cost of semi-infinite targets.**
   - Elastic waves wake every particle of a target within ~20 µs, so `sleepUntilHit` saves little: in an L/D-10 case 264k of 270k particles are awake.
   - Each particle-step costs about 0.35 µs on 4 threads. A quick (6-across) long-rod case therefore takes 4–30 min, and the full 36-row long-rod set 10–14 h.
   - The fixed lateral ring also reflects waves back to the crater.
   - **Core request:** a non-reflecting, damping boundary layer (an absorbing anchor kind) would let targets shrink to ~3 D radius without reflections, and let far-field particles go back to sleep.
2. **One-dimensional strain.** Plate tests need wide plates (radius ≥ 3 target thicknesses) because the only lateral constraint is `AnchorKind::Edges`, which fixes all three degrees of freedom.
   - **Core request:** a roller or symmetry anchor (fix only the normal component) would turn Hugoniot and spall cases into narrow columns, about 50x fewer particles.
3. **Nose shapes.** `ProjectileDef` has cone noses only, so the CRH-2/3 ogives are cones of the same length, and hemispherical rod noses are modelled flat.
   - **Core request:** a nose-shape option (ogive with CRH, hemisphere) in `projectileParts`.
4. **Stress gauges.** There is no per-particle stress-tensor output, so Hugoniot and spall use particle-velocity gauges and the free-surface velocity, which is also how the experiments measure.
   - **Core request:** σzz per particle would allow a direct check of the HEL and the spall-plane stress.
5. **Missing materials.** z-cut quartz (six LANL copper spall shots), aluminium nitride (nine Orphal points), and 2024 aluminium (which uses 6061-T6 with the 2024 density).
6. **Discrete precision levels.** The runner handles these with replica scaling (3.1).
7. **Penetration measure.** `stats().penetration` measures to the centre of the deepest projectile particle, so it reads about h/2 short of the crater bottom: −0.3% to −0.8% of P at 6 across.
8. **No energy-closure guard.** Energy is booked and checked, but nothing stops a run that diverges. See section 5 for the cases that gain energy.
