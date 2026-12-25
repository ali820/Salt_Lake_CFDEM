# CFD–DEM Case Design and HPC Reproducibility

## 1. Solver stack and coupling

- OpenFOAM-6 (fluid solver `cfdemSolverPiso` from CFDEMcoupling-PUBLIC; Kloss et al., 2012)
- LIGGGHTS-PUBLIC 3.8.0 (discrete element solver)
- CFDEMcoupling-PUBLIC (unresolved coarse-grid coupling)
- Turbulence: $k$–$\varepsilon$ Reynolds-averaged closure (Launder and Spalding, 1974)
- Particle drag: Di Felice voidage function (Di Felice, 1994)
- Contact cohesion: simplified JKR contact model (`cohesionEnergyDensity` $\gamma$ in $\mathrm{J\,m^{-3}}$)
- Coupling exchange interval: every 500 DEM steps (`dt_DEM = 5 µs` -> 2.5 ms CFD step)
- CFD mesh: nominal cell size $\Delta x_{\mathrm{CFD}} = 0.075\ \mathrm{m}$ (40 × 40 × 13 cells over the periodic reach; vertical spacing $1/13\ \mathrm{m}$), particle diameter 25 mm (~3 cell-to-particle ratio)

## 2. Domain geometry and boundary conditions (verified against HPC production input files on 2026-12-25)

The settings below were checked directly against the production input files on the HPC archive (`bankSlope_v6_template/DEM/in.liggghts_run`, `bankSlope_v6_init_s{1,2,3}/DEM/in.liggghts_init` and `CFD/constant/*`, `CFD/0/*`, `CFD/system/blockMeshDict`), not only against summary notes.

- Streamwise ($x$): periodic length 3.0 m; cyclic inlet/outlet in OpenFOAM and `boundary p f f` in LIGGGHTS (`newton off`).
- Bank-normal ($y$): domain 0–3.0 m. **Both $y=0$ and $y=3.0\ \mathrm{m}$ are solid side walls in CFD and DEM** (`sides` wall patches with `noSlip` in CFD `0/U`; `wall/gran ... primitive yplane 0.0` and `yplane 3.0` in DEM). The flat bed ($z=0$) extends from $y=0$ to $y=0.6\ \mathrm{m}$; the 1V:3H slope ($z=(y-0.6)/3$) rises from $y=0.6$ to $y=3.0$ (local elevation $0.8\ \mathrm{m}$). Fluid and bank grains fill the wedge above $y=0.6\ \mathrm{m}$ inside the rectangular CFD bounding mesh (internal void/clear-cell classification determined by DEM volume fraction).
- Vertical ($z$): CFD domain height 1.0 m (`blockMesh` vertices z=0 to 1.0, 13 layers, 40×40×13 = 20,800 cells). Top boundary ($z=1.0\ \mathrm{m}$) is a rigid lid: `top` patch with `type slip` velocity condition in CFD `0/U` (`noSlip` not used at top), and `wall/gran ... primitive zplane 1.0` in DEM. Bottom ($z=0$) is `noSlip` in CFD and `zplane 0.0` in DEM.
- Coupling forces (`CFD/constant/couplingProperties`, `modelType "A"`): active force models are `DiFeliceDrag`, `gradPForce`, `viscForce`, `Archimedes` and `fieldStore`; momentum coupling is `implicitCouple`; void fraction model is `divided` (unsmoothed); solver is `cfdemSolverPiso` with implicit momentum coupling.
- Fluid properties (`transportProperties`, `0/rho`): `nu = 1e-06` m²/s (ambient water kinematic viscosity; earlier summary tables omitted this, verified here directly from HPC input file), `rho = 1000` kg/m³.
- Velocity forcing (`fvOptions`): `meanVelocityForce` (`selectionMode all`, `fields (U)`, `Ubar (U_target 0 0)`, `relaxation 1.0`). Initial `0/U` `internalField` is set uniformly to `(U_target 0 0)` at $t=0$ and acts immediately on the gravity-settled bed (**no flow ramp or pre-equilibrated fluid stage**).
- Flow stability (verified on the archived raw OpenFOAM fields `U` and `voidfraction` for thawed seed 1, $U_{\mathrm{target}}=2$ m s⁻¹, $t=10$ s): domain-averaged $U_x = 2.000000004\ \mathrm{m\,s^{-1}}$ (error $<10^{-8}$), maximum velocity magnitude $4.82\ \mathrm{m\,s^{-1}}$ (estimated max Courant number $\mathrm{Co}_{\max} \approx 4.82 \times 0.0025 / 0.075 \approx 0.16$), minimum `voidfraction` $= 0.341$ (1st percentile $= 0.394$, well above drag-model singularity).

### Initial packing protocol and seed independence (verified from `in.liggghts_init` logs)

Three independent RSA initial packings (`bankSlope_v6_init_s1/s2/s3`) were built with distinct insertion seeds:

| Seed case | Particle-distribution seed (`pdd`) | Placement seed (`insert/pack`) | Mean rolling friction during placement | Source particles ($1<x<2, y>0.65$) |
|---|---|---|---|---|
| s1 | 32,452,843 | 67,892,723 | 0.0 | 52,700 |
| s2 | 10,000,019 | 10,000,079 | 0.0 | 49,583 |
| s3 | 10,000,103 | 10,000,121 | 0.0 | 52,866 |

Insertion volume fraction 0.35 in wedge zone `fillzone` ($0.6\le y\le3.0\ \mathrm{m}$, bank profile lifted by +0.3 m). Settling protocol at `dt = 5 µs`: 0.75 s free deposition (`run 150000`), 0.25 s viscous quench (`fix vis all viscous 0.5`, `run 50000`), 0.125 s free relaxation after `unfix vis` (`run 25000`), then `write_restart`. Each seed's restart MD5 is distinct across seeds and identical across all cohesion states sharing that seed (verified by preflight hash gates and direct archive check).

Production `in.liggghts_run` starts with `velocity endfix set 0 0 0` and `fix frz endfix setforce 0 0 0` on freeze bands $x\in[0,0.3]$ and $x\in[2.7,3.0]$ m. Cohesion is injected by `make_bankSlope_v6_matrix.py` via `cohesionEnergyDensity peratomtypepair 1 {γ}` and `pair_style gran model hertz tangential history cohesion sjkr rolling_friction epsd2`; for `Tt` ($\gamma=0$) no `cohesionEnergyDensity` fix is injected and `pair_style gran model hertz tangential history rolling_friction epsd2` is used.

### SJKR cohesion mechanics (verified against LIGGGHTS source `src/cohesion_model_sjkr.h`)

Direct inspection of LIGGGHTS-PUBLIC `src/cohesion_model_sjkr.h` confirms:
- `Fn_coh = -cohEnergyDens[itype][jtype] * Acont`, where `Acont` is the cross-sectional area of the geometric overlap circle between two spheres (or contact disc for sphere–wall), so $\gamma$ (`cohesionEnergyDensity`) has units of $\mathrm{J\,m^{-3}}$ (= Pa, an equivalent cohesive pressure).
- **Reversible adhesion**: `surfacesClose()` clears contact flags and `Fn_coh` is zero once surfaces no longer intersect. SJKR is **not** a breakable-bond model (no permanent bond rupture).
- **Overlap-driven confinement amplification**: larger compression overlap increases `Acont`, increasing cohesive pull and explaining the Mohr slope steepening with $\gamma$ (0.75 → 1.52).
- **Hertz compatibility**: SJKR adds a normal attraction on top of the same Hertz normal, tangential history and rolling-friction models used at $\gamma=0$. Thus thawed cases run without `cohesion sjkr` are identical to $\gamma=0$ SJKR.

### Direct-shear input protocol (verified from `shearbox_v6/in.shear_v6`)

Box $0.40\times0.26\times0.40\ \mathrm{m}$ ($A_s = 0.104\ \mathrm{m^2}$), sphere radius 0.0125 m (diameter 25 mm), density 2500 kg m⁻³, $E = 1.0\times10^9\ \mathrm{Pa}$, $\nu = 0.3$, restitution 0.3, sliding friction 0.5, initial rolling friction 0.0 and initial $\gamma=0$ during compaction, using `pair_style gran model hertz tangential history cohesion sjkr rolling_friction epsd2`. Sequence: RSA placement ($v_f=0.37$) and gravity settling 0.6 s (`run 120000`) → servo top plate pre-consolidation at 400 kPa (`target_val -41600` N on 0.104 m²) for 2 s (`run 400000`) → unload to target normal stress (`-snf` N) for 1 s (`run 200000`) → activate rolling friction $\mu_r$ and cohesion $\gamma$ in 4 equal increments over 1 s (4 × `run 50000`) → shear upper mesh (`fix mvu all move/mesh mesh mu linear 0.02 0. 0.`) at $0.02\ \mathrm{m\,s^{-1}}$ for 3 s (`run 600000`, 60 mm true displacement). Shear output timestamps begin at $t=4.6025\ \mathrm{s}$ (shear start $t_0 = 4.600\ \mathrm{s}$), confirming that displacement $u_s = 0.02(t - 4.6)\ \mathrm{m}$ gives 30–50 mm strictly inside the full post-start plateau for all nine main calibration and Mohr runs (N = 399 samples per window).

## 3. Particle and contact parameters

- Diameter: 25 mm (particle-size sensitivity cases at 12.5 and 8.25 mm in direct-shear tests only)
- Density: 2500 kg m⁻³; Young's modulus: 1 GPa; Poisson's ratio: 0.3
- Restitution coefficient: 0.3; sliding friction coefficient: 0.5; rolling friction coefficient: 0.07
- Three prescribed cohesion states (assigned before run, constant throughout):
  - Frozen: $\gamma = 2.6\times10^{7}\ \mathrm{J\,m^{-3}}$ (label $-1\,^{\circ}\mathrm{C}$)
  - Nominal near-thaw: $\gamma = 1.38\times10^{7}\ \mathrm{J\,m^{-3}}$ (label $-0.3\,^{\circ}\mathrm{C}$)
  - Thawed: $\gamma = 0$

## 4. Simulation matrix (35 archived records; manuscript Table 1)

| Group | States | $U_{\mathrm{target}}$ (m s⁻¹) | Seeds | End time (s) | Runs |
|---|---|---|---|---|---|
| Core matrix | Frozen, Nominal near-thaw, Thawed | 1, 2, 3 | 1, 2, 3 | 10 | 27 |
| Additional thawed velocity | Thawed ($\gamma=0$) | 1.5 | 1, 2, 3 | 10 | 3 |
| Extended duration runs | Thawed ($\gamma=0$) | 3 | 1, 2, 3 | 20 | 3 |
| Combined-force ×10 perturbation | Frozen, Thawed (seed 1 only) | 2 | 1 | 10 | 2 |

Notes:
- The three 20 s runs use the same initial `restart` as the 10 s $U_{\mathrm{target}}=3$ m s⁻¹ runs with `endTime = 20` and were executed from initial packing (so $t \le 10\ \mathrm{s}$ is deterministically reproduced: 10,643 / 9,352 / 8,459 crossings at $t=10$ s for seeds 1–3).
- Initial source-particle counts ($1<x<2\ \mathrm{m}, y>0.65\ \mathrm{m}$) are 52,700 (seed 1), 49,583 (seed 2) and 52,866 (seed 3).
- The `scaleDrag=10` diagnostic scales Di Felice drag, pressure-gradient and viscous forces **jointly** by 10; it is not a drag-only test.

## 5. SLURM scripts and pipeline layout in `scripts/`

The `scripts/` directory contains the historical HPC pipeline scripts retained verbatim for provenance:

- `make_bankSlope_v6_matrix.py`, `chain_v62.sh`, `watch_v6_final.sh`, `guard_v6_matrix.sh` — matrix case generation, Slurm submission chains and release gates.
- `run_bankSlope_v6.slurm`, `run_shearbox_v6.slurm`, `build_*.slurm` — Slurm job templates for production runs and toolchain builds (`/path/to/cfdem` placeholders must be replaced for a specific cluster).
- `analyze_v6_matrix.py` — matrix crossing counter (`ds[::2]`, i.e. every second dump = 0.25 s).
- `preflight_audit_v6.py` and `scripts/release_gates.py` — seed/restart hash gates, core-matrix completeness gates and submission/watchdog gates.

### Known legacy-script caveats (use `algorithms/` instead for new analyses)
1. `scripts/analyze_shearbox_v6.py` estimates displacement from `t - (t_end - 3.0)` and falls back to a 20–55 mm window if <5 points lie in 30–50 mm. Use `algorithms.cohesion.shear_window_statistics` with **recorded displacement** so truncated runs are never mislabelled.
2. Legacy reduced JSON extraction with `stride=8` (`hpc_extract_v62.py` default) samples at 1.0 s, which undercounts first crossings relative to the 0.25 s matrix rule. Use `stride=2` (or `algorithms.particle_release` default `stride=2`) for all matrix and time-series comparisons.

## 6. Why unit tests do not reproduce full CFD–DEM physics

Full CFD–DEM reproduction requires the OpenFOAM/LIGGGHTS/CFDEM stack, case templates and multi-GB restart/dump archives. The tests in `tests/` verify the deterministic post-processing, statistics, geometric alignment and release-gate logic on synthetic inputs. They are software tests, not numerical convergence studies or field validations.
