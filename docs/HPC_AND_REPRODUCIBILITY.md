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

## 2. Domain geometry and boundary conditions

- Streamwise ($x$) periodic length: 3.0 m
- Flat bed extends to bank-normal coordinate $y = 0.6\ \mathrm{m}$ (toe break)
- Inclined bank face (1V:3H, slope angle 18.43°): $z = (y - 0.6)/3$, continued to the numerical cut wall at $y = 3.0\ \mathrm{m}$ (local elevation $0.8\ \mathrm{m}$)
- Waterline at $z = 1.0\ \mathrm{m}$ (would intersect an untruncated slope at $y = 3.6\ \mathrm{m}$)
- Rigid slip lid at $z = 1.0\ \mathrm{m}$: fully submerged window, no free-surface dynamics
- Particle columns at both streamwise ends immobilised; quantitative release metrics evaluated for $1 < x < 2\ \mathrm{m}$
- A body-force controller maintains domain-mean streamwise velocity at prescribed $U_{\mathrm{target}}$:
  - 1 m s⁻¹ target -> 3D clear-cell mean $U_x$ ≈ 1.31 m s⁻¹
  - 1.5 m s⁻¹ target -> ≈ 1.96 m s⁻¹
  - 2 m s⁻¹ target -> ≈ 2.60 m s⁻¹
  - 3 m s⁻¹ target -> 3.79–3.88 m s⁻¹ ($Fr = 1.21$–$1.24$ at $h = 1\ \mathrm{m}$; supercritical high-forcing stress tests inside a rigid-lid domain)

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
