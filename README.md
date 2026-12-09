# ArmorSim

A Direct3D 11 / C++20 particle-physics sandbox for armour, projectiles,
structures and electricity, with a precision ladder that goes from whole
structures down to individual atoms and their electrons. It has two modes:

- **World**: build 3D structures from any material, then shoot them with real
  tank rounds, drive vehicles over them, demolish or heat sections, run current
  through them, and replay the result from any angle.
- **Circuitry**: an OpenROAD-style digital physical-design flow (Verilog ->
  synthesis -> floorplan -> placement -> clock tree -> routing -> timing -> GDSII),
  native on Windows. This is a compact re-implementation, not a port of OpenROAD.

## Build and run

Requirements: Windows 10/11, Visual Studio 2022 (Desktop C++), git.

```
build.bat
build\Release\ArmorSim.exe          (run from the repo folder so assets\ resolve)
build\Release\ArmorBench.exe --list (headless physics runner)
```

`build.bat` fetches Dear ImGui v1.91.5 and ImGuizmo into `external\` if missing.
You can also open the folder in Visual Studio (CMake project) and pick `ArmorSim`.

## Precision ladder

| Level | What a particle is |
|---|---|
| -1 | Sub-atomic: nuclei / ion cores plus explicit electrons (electron force field, eFF) |
| 0 | Atomic: one atom (molecular dynamics, Morse potential fitted per material) |
| n >= 1 | A cube of material 2^n x 0.25 nm on a side (~8^n atoms) |

Each step up the ladder doubles the spacing, giving 8x fewer particles. Precision
is how you trade accuracy for speed. **Auto** picks the finest level that fits
your particle budget.

Coarse particles are not "big atoms". Each one carries the continuum properties
of the block of atoms it replaces:
- mass, bulk and shear modulus, and a Murnaghan shock EOS;
- Johnson-Cook strength (strain hardening, rate, thermal softening);
- failure strain and spall strength;
- heat capacity with melting and vaporisation latent heats;
- thermal conductivity, expansion and emissivity;
- electrical resistivity.

The force law is calibrated from these, so the material behaves the same at any
level and results converge as precision increases. Atomic and sub-atomic levels
are only feasible for nanometre-scale structures. The app refuses impossible
sizes and suggests the finest level that fits.

**Upscaling from atoms (Cauchy-Born).** In View > Atomic structure you can
define a material by its atomic structure: lattice (SC/BCC/FCC/HCP/diamond or a
custom basis), atomic mass and interatomic potential. The app derives the bulk
properties coarse particles need: density, elastic constants C11/C12/C44, bulk
and shear moduli, K', ideal strength, Dulong-Petit heat capacity, Debye
temperature, melting estimate and Grueneisen thermal expansion. It can also go
the other way and fit a Morse potential to the bulk properties.

## World mode

- **Add** boxes, cylinders, spheres, tubes, cones and wedges, or ready-made
  objects:
  - the 1 in x 3 ft x 3 ft tungsten sheet;
  - an I-beam, a column, a loose brick wall, a driven car and a 20 m bridge;
  - the T34 heavy tank (armour-only or full model);
  - reactive armour: Kontakt-1 and Kontakt-5 tiles and arrays, and NERA
    sandwiches (see [Reactive armour](#reactive-armour-era-and-nera)).
- **Editing:** gizmos (W/E/R) with grid snapping in mm/in/ft/m/nm, and copy,
  paste and duplicate.
- **Material per object or per section.** A *Section* re-assigns material or
  lattice inside its volume; a *Void* cuts material out.
- **Groups** (Ctrl+G, right-hand outliner). A welded group builds as one bonded
  object.
- **Splitting.** Split an object into 4 / 16 / 64 / ... / 16384 sections (fewer
  for spheres, since empty sections are dropped), or into all units as loose
  material.
- **Rigid until hit** (per part or group). The solver skips the object, which
  acts as rigid, until something touches it or a strong stress wave arrives.
- **Vehicles:** a group with *Vehicle drive* gets traction toward a target
  speed, limited by tyre friction.
- **Auto-optimizer** (Scene tab). Quiet regions move as rigid blocks of
  particles. Small loads pass through as whole-block motion, and a block
  dissolves into individual particles as soon as its boundary strain exceeds a
  threshold (default 2e-4). In the slab-on-columns test it saved ~16% per step,
  and it gains more on large structures where most material is far from the
  action. The trade-off is that strains below the threshold are treated as
  rigid: the slab sagged ~0.3 mm instead of ~1.3 mm. Lower the unlock strain
  (e.g. 2e-5) when small global deflections matter.
- **Projectiles:** APFSDS long rods, APCBC, APCR / AP bullets, HE shells (Gurney
  detonation of the filler), spheres and shaped-charge jets. Aim with
  Ctrl+click.
- **Electricity:** voltage and current sources and capacitor banks with series
  R and L.
  - Current flows through the particle network.
  - Resistivity depends on temperature; Joule heating can melt or vaporise
    conductors (exploding wire).
  - Dielectric breakdown makes arcs, and J x B forces drive things like the
    railgun preset.
- **Running.** **Precompute & replay** simulates a chosen span of time once on a
  worker thread and stores a compressed `.armorreplay`. You then scrub, step and
  replay it from any camera angle without recomputing. **Run live** steps
  interactively, and its *Demolish* and *Heat* tools act on the running
  structure.
- **Views:**
  - colour by material + incandescent glow, temperature, damage, speed, plastic
    strain, pressure, phase, potential, current, part, or awake/asleep;
  - a cross-section plane (C);
  - particles drawn as cubes (default) or spheres;
  - F12 saves a screenshot.

### The T34 and its shells

`assets/tanks/t34/` holds a Blender-built model of the US T34 heavy tank:
- 87 watertight objects, 64.8 t in total (65.8 t historical);
- the armour layout is documented, with sources, in `ARMOR.md`;
- `build_t34.py` rebuilds it.

Its 120 mm T53 ammunition is in the projectile presets, using the War Thunder
data quoted on its ammunition table (which match historical sources):

| Round | Speed | Mass | War Thunder penetration at 10 m |
|---|---|---|---|
| T14E3 APCBC | 960 m/s | 22.6 kg | 283 mm |
| T17E1 APCR | 1,082 m/s | 16.3 kg | 306 mm |
| M73 HE | 944 m/s | 22.5 kg | 31 mm |
| 12.7 mm M2 AP (M2HB) | 887 m/s | — | — |

Core geometries are estimates.

### The Maus and its shells

`assets/tanks/maus/` holds the Panzerkampfwagen VIII Maus: the Kubinka vehicle,
which is the V1 hull carrying the V2 turret, with the MB 509 petrol-electric
drive.
- **Model:** 131 watertight objects, 173.3 t. The quoted weight is 188 t; the
  shortfall is mostly unmodelled hull items, itemised in `ARMOR.md`.
- **Armour:**
  - hull: upper front 200 mm @ 55°, lower front 200 mm @ 35°, upper sides
    180 mm, and 100 mm skirts outside the tracks with an 80 mm inner hull side
    behind them;
  - turret: 220 mm rolled front and a 250-300 mm cast mantlet, with 200 mm
    sides and rear.
- **Running gear and internals:** 1.1 m tracks with 24 dual road wheels. The
  generators and traction motors are copper windings in steel housings, plus
  2,650 l of petrol.
- **Sources:** every value is sourced in `ARMOR.md`, and conflicts between
  sources are listed there.

| Round | Speed | Mass | Notes |
|---|---|---|---|
| 12.8 cm PzGr 43 APCBC | 920 m/s | 28.3 kg | 223 mm at 100 m, 30° (historical); War Thunder 272 mm at 10 m, 0° |
| 12.8 cm Sprgr L/5,0 HE | 750 m/s | 28.0 kg | 3.6 kg filler |
| 7.5 cm PzGr 39 APCBC (coaxial) | ~440 m/s (estimated) | 6.8 kg | velocity not found in sources |
| 7.5 cm Sprgr 34 HE (coaxial) | 420 m/s | 5.74 kg | 725 g amatol |

Scene presets 15 and 16 pit the two tanks against each other. Results with the
advanced material models at 8.4 mm precision:

| Preset | Line of sight | Outcome | Energy closure |
|---|---|---|---|
| 15: T34's T14E3 against the Maus upper front (200 mm @ 55°) | 349 mm | gouges 120 mm and is deflected along the plate, no perforation | -0.7% |
| 16: Maus PzGr 43 against the T34 glacis (102 mm @ 54°) | 174 mm | perforates at ~600 us with a large plug and spall cloud (3,265 debris particles) | -2.7% |

Both outcomes match history: the Maus front was immune to the T34's gun, and
the 12.8 cm gun defeated the T34 glacis.

### The T34 from the War Thunder model

`assets/tanks/t34_wt/` is the same tank rebuilt on the shape of the War Thunder
model. The older hand-built `t34` stays available alongside it.
- **Shape:** hull, cast nose, turret, cupola, mantlet, wheels and fenders are the
  War Thunder geometry: 3.83 m wide and 11.4 m long gun forward (Hunnicutt:
  3.80 m and 11.77 m).
- **Armour:** the model is a visual skin, so every plate was rebuilt from its
  outer surface at the sourced thickness:
  - **hull:** 102 mm upper front plate @ 54°, 70 mm cast nose, 76/51 mm sides,
    38/25 mm roof and engine deck, 25/13 mm floor;
  - **turret:** 178 mm front, 158 mm cheeks, 127 mm sides, 102 mm bustle,
    102 mm cast rear plus a 102 mm counterweight plate, and a 38/25 mm roof.
- **Parts:** 84 closed objects, 54.3 t, made of:
  - hull armour 16.7 t;
  - turret armour 16.3 t, including the War Thunder solid mantlet (2.2 t);
  - running gear 14.0 t;
  - gun 4.2 t;
  - internals 3.1 t.
- **Missing weight:** the historical 65.1 t also includes ammunition, crew, the
  full fuel load, torsion bars and accessories, none of which are modelled.

`ARMOR.md` lists every plate with its source and every assumption.
`build_t34_wt.py` rebuilds the model from the glTF in `source/` using
`tools/shellgen`. That tool turns any closed skin into closed armour plates of
given thicknesses, and can be reused for other models.

### Tank parts library

**Add > Tanks** lists every vehicle under `assets/tanks/`. Each one offers the
full vehicle, the armour only, or **Individual parts...**, which opens the
**Vehicle parts library** (also under **View**). In the library:
- **Parts by category:** every component (each armour plate, turret casting,
  mantlet, gun, road wheel, engine...) is listed under Hull armour, Turret
  armour, Gun, Running gear or Internals, with its material and mass.
- **Spawning:** spawn one part, a whole category, or any ticked set. The filter
  box searches names and materials.
- **Placement:** *Assemble in the vehicle frame* keeps each part where it sits
  on the tank, so you can build a tank up piece by piece. Parts join the
  vehicle's group and bond where they touch. *Standalone at view centre* drops
  the parts on the ground in front of you, e.g. a lone mantlet or glacis plate
  to shoot at.
- **Its rounds...** loads the vehicle's own ammunition as the projectile.

Adding a vehicle needs no code. Drop a folder into `assets/tanks/` with a
`*_full.obj` whose objects use simulator material names, an optional
`parts.csv` (`object,category,label`) and an optional `ARMOR.md`. The first
heading of `ARMOR.md` names the vehicle.

## Physics model and how far to trust it

- **Coarse levels:** ordinary state-based peridynamics (linear peridynamic
  solid, ~26-42 bonds per particle) with:
  - nonlocal J2 plasticity (radial return);
  - pressure hardening for ceramics and geomaterials;
  - symmetric bond failure (ductile strain, brittle tension, crushing, spall);
  - non-bonded contact with friction capped at the local shear strength;
  - artificial viscosity, conduction, radiation/convection cooling, and an
    enthalpy-based melting/vaporisation model.
- **Level 0:** molecular dynamics.
- **Level -1:** the electron force field of Su and Goddard (2007). It
  reproduces H (-0.424 Ha) and H2 (1.47 bohr, 67 kcal/mol). Elements heavier
  than neon use an approximate frozen-core pseudo-ion.

### Advanced material models

These are on by default. Turn them off in **Simulation settings > Material
models**, or with `--legacy` (ArmorSim and ArmorBench). Every constant is
editable in the material editor, and `src/core/Materials.cpp` cites the source
for each one.

| Model | Used for | What it adds |
|---|---|---|
| Johnson-Cook damage (1985) | steels, tungsten alloys, DU, Al, Ti, Cu | fracture strain eps_f = [D1 + D2 e^(D3 s*)][1 + D4 ln rate][1 + D5 T*] depends on stress triaxiality s* = -p/s_eq, so compressed metal flows instead of cracking, while metal under triaxial tension fails early (spall, petalling) |
| Johnson-Holmquist JH-2 | SiC, B4C, alumina, glass | intact and comminuted strength surfaces normalised by the HEL. Damage moves the ceramic from intact to rubble that still carries load under confinement (the mechanism behind ceramic armour and dwell). Polynomial EOS K1/K2/K3 |
| RHT (simplified) | concrete | pressure-dependent failure and residual surfaces scaled by f'c, a damage-driven transition, and a strain-rate factor. No cap, Lode-angle or P-alpha compaction |
| Mie-Grueneisen | metals, water | cold curve integrated from the shock Hugoniot Us = C0 + S1 up (Steinberg constants), plus thermal pressure Gamma0 rho0 cp dT, replacing the Murnaghan fit |
| Finite-strain EOS | everything | volume ratio J = (1 + theta/3)^3 instead of 1 + theta. Nominal pressure P J^(2/3) keeps forces the exact gradient of the stored energy |
| Erosion | metals 1.5, brittle 1.0 | bonds separate at large plastic strain (typical hydrocode practice) |

Damage or erosion only separates bonds that are not significantly compressed.
Cutting a bond deep inside contact range would hand the overlap to the stiffer
contact spring and fire the pair apart. Damaged ceramic and concrete lose
tensile strength only where they are actually in tension, so confined rubble
holds together under pressure. The energy budget now includes the cold work
(the 1 - Taylor-Quinney share of plastic work stored in the microstructure) and
the energy carried away by removed particles.

Comparison at 8 mm precision (APFSDS into RHA, 300 us):

| | Legacy | Advanced |
|---|---|---|
| Penetration | 148 mm | 160 mm |
| Peak temperature | 3,695 K (61 molten) | ~2,100 K (6 molten) |
| Energy closure | +5% | -5% |

Composite armour (DU rod into HHA/alumina/RHA) closes to -0.1%.

### Air: blast waves and drag

Switch it on with **Scene > Air** (or `--air`). It is a compressible Euler gas
on a uniform grid around the scene, coupled both ways to the particles.
- **Solver:** MUSCL-Hancock with an HLLC Riemann solver, positivity-preserving.
  Air is an ideal gas with gamma 1.4. TNT detonation products use the JWL
  equation of state (LLNL Explosives Handbook constants), tracked with a
  mass-fraction tracer.
- **Detonation:** when the fuze fires, a programmed burn at 6.93 km/s turns the
  filler into high-pressure gas that drives the casing, instead of the instant
  Gurney kick used without air.
- **Solid coupling:** solids are moving walls. Exposed particles receive the
  gas pressure, the gas receives the equal and opposite momentum, and fragments
  smaller than a cell feel drag.
- **Pressure slice:** **View > Air pressure slice** shows a top-down pressure
  map while a live run is active.

Measured accuracy:
- **Sod shock tube:** L1 error below 1% at 100 cells.
- **Energy:** gas energy is conserved to 1e-5. A 0.1 kg TNT charge driving a
  free plate closes to -0.08% of the 429 kJ release. The HE shell against the
  reinforced wall (preset 6) closes to -0.2% with the chemical release counted.
- **Blast peak overpressure vs Kingery-Bulmash:** -20 to -50% at practical
  resolutions, because the charge needs several cells across. Converged 1D runs
  are within -13% to +2%. Impulse is about 22% low at every resolution, because
  afterburning is not modelled.
- **Drag:** Cd for a smooth sphere at Mach 2-3 is 25-35% high, because walls
  are staircased cells (first-order convergence). Irregular fragments come out
  at a plausible Cd of 1.0-1.3.
- **Shell casing velocity:** 84-103% of the Gurney prediction.
- **Optimizer:** the auto-optimizer is disabled while air is on, because rigid
  blocks would drop gas loads on their interiors.

### Atomic level: EAM and Tersoff

Level 0 uses real many-body potentials:
- **EAM (Zhou, Johnson & Wadley 2004)** with the alloy mixing rule: steels
  (Fe), tungsten and tungsten heavy alloy (W), Al, Ti-6Al-4V, Cu, Pb.
- **Tersoff (1988/89):** diamond, Si and zincblende SiC, with Si and C on their
  own sublattices. Both sublattices currently carry the mean atomic mass.
- **Fitted Morse:** everything else, and every mixed pair that is not EAM-EAM
  or Tersoff-Tersoff.

Atoms are built at each potential's own equilibrium spacing, so crystals start
stress-free. Lattice constants, cohesive energies, elastic constants and vacancy
energies match the reference implementations (OpenKIM and the Tersoff papers)
to ~0.1%. NVE energy drift is under 0.15 meV/atom over 10,000 steps.

In the nanoscale preset, the EAM rod penetrates 3.5 nm, against 2.2 nm with
Morse. It makes a cleaner crater, ejects 1 atom instead of 46, and runs cooler.
The energy ledger now includes interatomic potential energy (+0.1% closure).

Known issue: the fitted-Morse stand-in for alumina is mechanically unstable at
the atomic level and heats up on its own.

Validation so far (ArmorBench):
- **Projectile flight:** stable (no heating or damage in free flight).
- **Low speed:** a 100 m/s rod impact behaves like a Taylor test (plastic
  mushrooming, deceleration ~ Y/(rho L)).
- **APFSDS (tungsten, 1670 m/s) into RHA:** at 6 particles across the rod,
  steady penetration ~750 m/s against the Tate-Alekseevskii estimate of 885 m/s.
  At 3 particles across, eroded material jams and the run under-penetrates:
  thin features need several particles across them.
- **Electricity:** copper-bar resistance within 5% of rho L / A; railgun force
  within 7% of 1/2 L' I^2; source energy equals Joule heat.
- **Energy:** each run reports a full budget (kinetic, elastic, heat by
  mechanism; Stats > Energy budget). For 400 us of 1670 m/s rod erosion at
  4 mm precision, total energy is conserved to within ~7%, and to within ~2%
  for a 300 us run at 8 mm precision. Bond failure and contact activation book
  their exact stored-energy change to heat. Corrections that would cool material
  below its starting temperature are pooled and repaid from dissipative heating.
- **Perforation and penetration on sloped plates:** these are measured against
  armour "columns" along the shot line. A fragment only counts as having
  perforated, or as behind-armour debris, if it is behind the armour in its own
  column, so a shell that ricochets off the edge of a sloped plate is not
  counted. Penetration is measured from the armour face in the fragment's
  column.
- **Not bit-for-bit repeatable:** runs differ slightly because of parallel
  scheduling.

Treat results as a physically grounded sandbox, not a certified engineering
code. The Projectile tab shows the analytic Tate estimate next to every shot for
comparison.

## Reactive armour (ERA and NERA)

Explosive reactive armour (Kontakt-1, Kontakt-5) and non-energetic bulging
armour (NERA) can be spawned, mounted and shot like any other target.

### What is modelled

**Reactive charges.** A *reactive charge* is any connected explosive region of
a target part whose material has a shock-initiation threshold
(`shockInitEnergy > 0`). The ERA explosive has one; TNT does not.
- Each charge initiates on its own, independently of the projectile fuze and of
  every other charge. Neighbouring tiles only go off if the physics sets them
  off, through plates, fragments or the shock of a neighbour.
- Plain explosive blocks behave as before: only the projectile fuze or a manual
  detonation sets them off.
- The air solver's free-charge burn skips reactive charges. With air on,
  reactive charges still use the particle model below.

**Initiation: the Walker-Wasley energy fluence.** Every charge particle
integrates E = integral p^2 / (rho0 Us) dt while the pressure p exceeds a
threshold pressure. Us comes from the unreacted Hugoniot Us = C0 + S up. The
charge initiates at the first particle whose E reaches the critical fluence
E_c. Two corrections let coarse particles see what they cannot resolve:
- **Shock pressure.** p is the larger of the particle's EOS pressure and the
  Hugoniot pressure rho0 (C0 + S up) up implied by its velocity relative to the
  charge. A particle hit by a jet takes on the shock's km/s particle velocity,
  even though its EOS state cannot hold the ~100 GPa impact pressure.
- **Loaded diameter.** p is the RMS pressure over a disc of the critical
  diameter d_c around the particle. Held's u^2 d criterion for projectile
  initiation says the loaded diameter matters as much as the pressure: compare
  a 10.9 mm bullet core with a 25 mm rod or a jet crater. A single coarse
  particle cannot see that diameter.

**Detonation: a Gurney sandwich, swept at the detonation velocity.** ERA layers
are millimetres thin, far below any air-grid cell. The plates are therefore
driven by the asymmetric Gurney sandwich (Kennedy 1970):

    A = (1 + 2M/C) / (1 + 2N/C)
    V_M = sqrt(2E) / sqrt((1 + A^3) / (3 (1 + A)) + (N/C) A^2 + M/C),   V_N = A V_M

- **Geometry.** The layer normal is the smallest principal axis of the charge
  particles. M and N are the confining masses on each side, gathered through
  the bonds from the charge and limited to its footprint.
- **Local masses.** M, N and C are evaluated per particle from kernel-weighted
  areal masses within 1.5 spacings. Lids larger than the layer, edges and
  holes are therefore handled.
- **Products.** They get the linear velocity profile -V_N .. +V_M across the
  layer and become hot, unbonded vapour holding Q - E: the heat of detonation
  minus the Gurney energy.
- **Detonation front.** It starts at the initiation point and runs through the
  layer at the detonation velocity D. Each particle is kicked when the front
  reaches its footprint position. Plates are tilted by the Taylor angle
  theta/2 = asin(V / 2D) toward the direction of propagation, so they fly off
  bent and oblique like real flyer plates.
- **Energy.** The planned kicks carry zero net momentum and exactly E C of
  kinetic energy. The actual energy change is booked as chemical release, as
  for HE shells.

**NERA** has no explosive. It is a steel / rubber / steel sandwich. The jet
squeezes the nearly incompressible, very soft rubber, which pushes the plates
apart (bulging).

### Constants

The new materials are in `src/core/Materials.cpp`. Every field is editable in
the material editor and is saved with custom materials. [E] marks an estimate.

| Material / constant | Value | Source or reasoning |
|---|---|---|
| **ERA explosive (plastic RDX, PVV-5A-class)**: density | 1.47 g/cc | 4S20: 260 g in a 252 x 130 x 5.4 mm layer (Wikipedia "Kontakt-1", citing btvt.info / Tankograd) |
| Gurney energy | 3.25 MJ/kg (sqrt(2E) = 2.55 km/s) | between TNT (2.37-2.44) and Comp C-3 / Comp B (2.68-2.70) in Kennedy (1970), as tabulated by Cooper (*Explosives Engineering*, 1996); lowered for the density [E] |
| Detonation velocity | 7.4 km/s | C-4 is 8.04 km/s at 1.59 g/cc; D falls ~3.5 km/s per g/cc [E] |
| Heat of detonation | 4.9 MJ/kg | RDX ~5.4 MJ/kg (water as gas), diluted by ~15 % plasticiser [E] |
| Unreacted Hugoniot | Us = 2.3 km/s + 2.0 up, Gamma0 0.9 | typical of RDX/HMX plastic-bonded explosives (Marsh, *LASL Shock Hugoniot Data*, 1980) [E] |
| Bulk / shear modulus, yield, tensile | 7.8 GPa / 0.3 GPa / 5 MPa / 20 MPa | K = rho C0^2; soft, putty-like solid. The dynamic tensile strength of elastomer-bound explosives is tens of MPa [E] |
| Critical energy fluence E_c | 5 MJ/m^2 | criterion of Walker & Wasley (*Explosivstoffe* 17, 1969). Critical energies run from roughly 0.6 MJ/m^2 (PBX-9404) to roughly 10 MJ/m^2 (TATB) [approximate, from secondary sources]. An insensitive value, tuned (below) |
| Threshold pressure | 3 GPa | below it, the run to detonation of RDX-based explosives (Pop plots) is longer than the 5-6 mm layer. Tuned |
| Critical diameter d_c | 20 mm | the loaded diameter of Held's u^2 d criterion (Held, *Propellants Explos. Pyrotech.* 12, 1987). Lies between the 10.9 mm core of the 12.7 mm AP bullet and a 25 mm rod. Tuned |
| **Rubber (NERA interlayer)** | 1.2 g/cc, K 2 GPa, G 1.5 MPa, 500 % elongation, 20 MPa tensile | filled natural rubber (Mark, *Physical Properties of Polymers Handbook*, 2007; Gent, *Engineering with Rubber*, 2012). A linear-elastic stand-in for a hyperelastic solid |
| TNT detonation velocity (added) | 6.93 km/s | LLNL Explosives Handbook (UCRL-52997). TNT has **no** shock-initiation threshold, so plain TNT charges behave as before |

**How the initiation constants were tuned.** At 2.1 mm precision, with
initiation disabled, the peak fluence each threat delivers to the explosive was
measured (`--mat ERA initE 1e12`). The values are MJ/m^2 at the times given.

| Threshold, d_c | 12.7 mm AP at 0 deg (80 us) | APFSDS on Kontakt-5 (50 / 90 us) | Jet on Kontakt-1 (0.5 / 1 us after it reaches the explosive) |
|---|---|---|---|
| 2.5 GPa, 16 mm | 52.6 | 11.6 / 51.9 | 3.5 / 15.0 |
| 3 GPa, 16 mm | 18.0 | 8.0 / 39.2 | 3.4 / 14.9 |
| 3.5 GPa, 16 mm | 0.7 | 6.1 / 29.8 | 3.3 / 14.8 |
| **3 GPa, 20 mm (shipped)** | **0** | **7.2 / 38.2** | **2.2 / 10.4** |

Without a critical diameter, the bullet loads the layer as hard as the rod does.
It pinches the thin, coarse layer against the rear plate at ~10 GPa, which a
real soft explosive would extrude. The shipped point keeps the bullet at zero.
The rod's first loading burst then clears E_c by 1.4x, and the jet initiates
within ~1 us of reaching the explosive.

At 4.2 mm precision (the bullet is only 3 particles across and the explosive a
single layer), this separation is lost. The 12.7 mm bullet initiates element A
~20 us after impact, while it pushes through the layer; jet and rod behave as at
2.1 mm. The calibration holds at 2.1 mm and finer.

### Setups

**Scene presets** (File > Load preset, or `ArmorBench --scene N`):
- All of them run at 2.1 mm precision, so the 2.3 mm plates get a particle
  layer of their own.
- The base armour is an RHA witness block square to the shot, the usual ERA
  trial arrangement. It sits behind the ERA with an air gap.

| # | Preset | Contents |
|---|---|---|
| 17 | Kontakt-1 vs shaped-charge jet | Kontakt-1 container at 68 deg, 125 mm air gap on the shot line, 100 x 100 x 500 mm RHA; copper jet 8 mm x 400 mm, 8 -> 2 km/s |
| 18 | bare base armour vs shaped-charge jet | the same block and jet without ERA |
| 19 | Kontakt-5 vs APFSDS (DM53-class) | Kontakt-5 module at 68 deg, 113 mm air gap, 100 x 100 x 700 mm RHA; 25 x 680 mm tungsten rod at 1,670 m/s |
| 20 | bare base armour vs APFSDS | the same block and rod without ERA |
| 21 | NERA vs shaped-charge jet | two 5 / 6 / 5 mm RHA / rubber / RHA sandwiches (250 x 150 mm) at 60 deg, 60 mm apart, in front of the 500 mm block |
| 22 | Kontakt-1 vs 12.7 mm AP at 0 deg | Kontakt-1 container face-on (the worst case for a bullet), 20 mm RHA behind |

**Geometry** (`reactiveArmourParts` in `src/core/Scene.cpp`):
- **4S20 element (Kontakt-1).** 252 x 130 mm: 2.3 mm steel / 5.4 mm explosive /
  2.3 mm steel, 260 g of explosive, 1.44 kg. Wikipedia "Kontakt-1" gives
  252 x 130 x 10 mm, 260 g, 85 % hexogen and 2.3 mm sheets.
- **Kontakt-1 container.** A 314 x 148 mm steel box with 3 mm walls
  (Tankograd / national-armour.blogspot.com), 34 mm deep, holding two 4S20
  elements. It weighs 5.7 kg in all (quoted: 5.3-5.7 kg). The real elements sit
  ~9 deg apart; here they are parallel with a 4 mm gap [E].
- **Kontakt-5 module.** A 15 mm high-hardness steel lid welded onto a 4S22
  element. Sources: "15-16 mm" plates (national-armour.blogspot.com) and
  "significantly thicker steel upper side" (Wikipedia). The 4S22 is 252 x 130 mm
  with 280 g of explosive (TNT equivalent 330 g), so the layer is 5.8 mm,
  between 2.3 mm steel sheets [E]. Below it are a 2 mm gap and a 4 mm steel
  box [E].
- **NERA sandwich.** 5 mm RHA / 6 mm rubber / 5 mm RHA, 250 x 150 mm
  (illustrative bulging-armour dimensions [E]).

**Add > Reactive armour** spawns one of these at the view centre, standing
upright with the outer face toward -Z:
- a single 4S20 element, a Kontakt-1 container, or a 3 x 2 array of containers;
- a Kontakt-5 module, or a row of three;
- a NERA sandwich.

Each spawn is **one welded group**, ready to be moved and rotated onto a
vehicle. Array members are 12 mm apart, so they stay separate bodies down to
4.2 mm precision. Every explosive layer is its own charge. The Stats window
shows how many charges have initiated.

### Verification (ArmorBench, 2.1 mm, advanced material models)

**Gurney plate velocities** (`ArmorBench --tile K --initiate`). A lone tile is
initiated at its centre, and the plate velocity is measured after 20 us:

| Tile | Precision | Predicted (Gurney sandwich) | Simulated | Energy closure |
|---|---|---|---|---|
| 4S20 element | 4.2 mm | 1,154 m/s both plates | 1,192 m/s (+3.3%) | +0.4% |
| 4S20 element | 2.1 mm | 1,154 m/s | 1,154 m/s (0.0%) | +0.3% |
| 4S20 element | 1.05 mm | 1,154 m/s | 1,148 m/s (-0.5%) | +1.3% |
| Kontakt-5 module | 2.1 mm | heavy lid 233 m/s; rear sheet 1,525 m/s | lid 223 m/s (-4%); the rear sheet strikes the box base 2 mm away and slows to 258 m/s | +0.9% |

The released energy is 4.9 MJ/kg of explosive: 3.25 MJ/kg goes to the plates
and products as kinetic energy, and the rest stays in the hot products.

**Shot comparisons** (residual penetration = deepest projectile material inside
the base armour, measured along the shot line from the block face, interior
columns only):

| Threat | Target (preset) | ERA initiation | Residual penetration | Change | Energy closure |
|---|---|---|---|---|---|
| Copper jet, 8 mm, 8 -> 2 km/s | bare RHA block (18) | - | 230.7 mm | - | -12.6% |
| same | Kontakt-1 container at 68 deg (17) | element A at 3.2 us, B at 6.5 us | 62.0 mm | **-73%** | -6.5% |
| same | NERA, 2 x 5 / 6 / 5 mm at 60 deg (21) | - | 143.2 mm | **-38%** | -18.9% |
| DM53-class rod, 25 x 680 mm, 1,670 m/s | bare RHA block (20) | - | 454.9 mm | - | -28.1% |
| same | Kontakt-5 module at 68 deg (19) | 46.6 us (~20 us after the rod reaches the lid) | 310.1 mm | **-32%** | -20.2% |
| 12.7 mm M2 AP, 887 m/s | Kontakt-1 container face-on (22) | **none** (fluence 0 in both elements) | stopped in the container | - | -4.2% |

Times are from the start of the run; the jet reaches the container at ~1 us,
the rod at ~25 us. The jet runs last 250 us and the rod runs 950 us, and every
penetration had levelled off by then.

**Against real-world figures:**
- **Kontakt-1 vs HEAT.** The manufacturer claims a 52 % cut in penetration for
  tank HEAT rounds (Wikipedia "Kontakt-1", citing btvt.info). The range quoted
  on national-armour.blogspot.com is 50-80 %. The simulated 73 % is inside
  that range but above the 52 % claim. The particulated, coarse jet (bare
  penetration 231 mm, against 427 mm hydrodynamic) is easier to disrupt than a
  real continuous jet.
- **Kontakt-5 vs APFSDS.** Quoted figures are a 20/25-38 % cut
  (national-armour.blogspot.com) and 200-250 mm RHA-equivalent against
  APFSDS (Wikipedia "Kontakt-5"), i.e. ~30-40 % of a ~650 mm round. The
  simulated value is 32 %, inside that band.
- **NERA vs jet.** No published figure exists for this exact configuration. The
  bulging sandwiches roughly halve the effect of the ERA, as expected for a
  non-energetic design.
- **12.7 mm AP vs Kontakt-1.** The elements are claimed not to react to small
  arms (Wikipedia "Kontakt-1"). That holds here, even face-on.

**Energy closure.** These are the full-ledger numbers
(input = initial KE + chemical release).
- The bare jet and rod references lose 13-28 %. That is the solver's erosion
  bookkeeping, see "Solver fixes" below.
- The Kontakt scenes close better than their references (-6.5 % against
  -12.6 %, and -20.2 % against -28.1 %).
- NERA loses another ~6 %. The rubber melts at 470 K, and the shear energy it
  then relaxes is not booked.
- The ERA mechanism itself closes to within 1.3 % in the Gurney tests.

### Limitations

- **Calibrated initiation.** The threshold pressure, E_c and d_c are tuned
  within published ranges, not measured for PVV-5A (no open data). They hold at
  2.1 mm precision and finer. At 4.2 mm a 12.7 mm bullet initiates the layer
  late, and plate velocities run ~3% fast.
- **Not modelled.** Deflagration (burning without detonation), cook-off and
  sympathetic initiation by air blast (only the plate, fragment and shock paths
  exist). Also not modelled: the products' gas pressure on the plates after the
  kick (the Gurney sandwich already includes the work it does) and the
  products' expansion into a gas.
- **Geometry.** Box and element geometry is partly estimated (see [E] above).
  The Kontakt-1 elements are parallel rather than 9 deg apart. The base armour
  is a witness block, not a vehicle hull.
- **Jet.** The shaped-charge jet is the existing pre-formed, particulated
  copper jet (formation and stretching from a liner are not simulated). At
  2.1 mm it is ~3 particles across, so absolute penetrations are low and only
  with/without comparisons at the same precision are meaningful.
- **Rubber.** NERA rubber is linear-elastic with a tiny shear modulus, not a
  hyperelastic (Mooney-Rivlin) solid.

### Solver fixes made along the way (they affect every scene)

- **Bond failure was not symmetric under parallel execution.** `shouldBreak`
  read the neighbour's dilatation, plastic strain and damage while pass B was
  overwriting them. A bond could therefore be cut at one end only, and the
  other end's energy jump was never booked. It now reads a snapshot taken in
  pass A. This removed a hidden energy source:
  - the bare-jet reference used to close at +67 % and now closes at -13 %;
  - the bullet through Kontakt-1 used to gain +81 %.

  It also unmasked a loss in eroding penetration that the source had been
  offsetting:
  - preset 0 (APFSDS into RHA, 8 mm, 300 us) now reaches 143 mm with -12 %
    closure, against 151 mm and +2.3 % before;
  - the 950 us rod run above closes at -28 %.

  **Open issue.** Booking the exact drop in deviatoric energy of the radial
  return, rather than t . de_p, swings preset 0 to +9 %. So at least one more
  term is unbalanced; the bond-failure debits total -5.6 MJ in that run. Until
  the ledger is fixed, compare penetrations at equal precision, not absolute
  energies.
- **Pairs bonded closer than one spacing (where two parts' lattices meet) now
  touch at their bond length instead of at one spacing.** Cutting such a bond
  used to hand a pre-loaded contact spring energy that cold particles could not
  pay from heat. Welded thin multi-part stacks then gained energy as they failed.
  A 12.7 mm bullet through one 4S20 element went from +86% to -1% closure. The
  composite-armour preset (4) moves from +0.2% to -2.0% closure (134 -> 141 mm
  at 200 us).

## Circuitry mode

`src/circuit/` is a compact OpenROAD-style flow on a built-in teaching library
(edu45: INV/BUF drives, NAND/NOR, AND/OR, XOR, AOI/OAI, MUX, DFF; metals M1-M6).

**The flow**
- **Front end:** a structural Verilog reader, plus an RTL synthesizer for
  `assign` and `always` (if/case, arithmetic, comparisons, shifts) with
  technology mapping.
- **Floorplan:** IO pins and a power grid.
- **Placement:** SimPL-style analytic global placement, Abacus legalisation and
  detailed refinement.
- **Clock tree:** balanced-bisection CTS.
- **Routing:** global routing with rip-up-and-reroute, then track-based detailed
  routing.
- **Analysis:** Elmore-delay STA (`report_checks` / WNS / TNS), event-driven
  simulation with waveforms, and activity-based power.
- **Export:** DEF, GDSII and Verilog.

**The UI** has flow buttons, a layout canvas (layers, critical-path highlight,
density and congestion heatmaps), timing and report tabs, and a Tcl-style
console that understands the OpenROAD command names (`read_verilog`,
`global_placement`, `detailed_route`, `report_checks`, `write_gds`, `run_flow`,
...). Example designs are in `assets/circuits/`, from an 8-bit adder up to a
17k-cell MAC array (full flow ~1.6 s).

**Simplified compared with OpenROAD**
- **Timing:** single corner, setup checks only, one clock.
- **Formats and synthesis:** no Liberty/LEF/SPEF; no Yosys-grade synthesis.
- **Placement:** not timing-driven.
- **Detailed routing:** a track assigner rather than TritonRoute. It still
  reports DRC shorts at crowded pin drops.
- **Simulation:** two-state.

`CircuitBench.exe` runs the whole flow headless on every example.

## Files

- `*.armor`: scene (parts, groups, projectile, electrics, settings, custom materials).
- `replays/*.armorreplay`: precomputed runs. These are random-access and
  compressed (Windows Compression API), with recovery after a crash.
- `screenshots/`: F12 captures.

## Command line (automation)

```
ArmorSim.exe --preset 1 --level 25 --run precompute --duration-us 250 --replay-frames 60 --screenshot shot.png
ArmorBench.exe --scene 0 --level 24 --time-us 400 --dump-projectile
ArmorBench.exe --scene 0 --level 25 --time-us 300 --legacy            # original failure-strain / Murnaghan models
ArmorSim.exe --preset 14 --spawn "t34:Turret armour;t34:Gun" --library --screenshot parts.png
ArmorSim.exe --preset 14 --spawn t34_wt --level 27 --screenshot t34_wt.png
ArmorSim.exe --preset 14 --spawn "maus:UFP_200mm_55deg" --standalone   # one plate, at the view centre
ArmorSim.exe --preset 17 --run precompute --duration-us 20 --replay-frame 18 --screenshot era.png  # Kontakt-1 vs jet
ArmorBench.exe --scene 17 --level 23 --time-us 250            # reactive armour: charge table + base-armour residual penetration
ArmorBench.exe --tile 0 --level 23 --initiate --time-us 20    # one 4S20 element fired at t = 0: plate velocity vs Gurney
ArmorBench.exe --scene 22 --level 23 --mat ERA initE 1e12     # initiation off: peak fluence each threat delivers
```

ArmorBench options for reactive armour: `--tile K` (one assembly, K = 0 4S20,
1 Kontakt-1 container, 2 Kontakt-5 module, 3 NERA; add `--tile-shot` to keep the
projectile), `--initiate`, `--no-projectile`, `--drop-base`, `--base NAME`,
`--mat NAME KEY VALUE` (any material-editor key, SI units) and
`--swap-material FROM TO`.

`--spawn` takes `vehicle`, `vehicle/armour`, `vehicle:Category` (prefixes work,
e.g. `t34:turret`) or `vehicle:obj1,obj2`. Separate several specs with `;`.
