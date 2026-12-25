# Salt_Lake_CFDEM

Algorithm and post-processing code for the manuscript:

> **Contact cohesion control on particle release and transport at a warm-permafrost channel bank toe: Field, laboratory and CFD–DEM study**
> Target journal: *Engineering Geology*

The study investigates how contact cementation controls particle release and delivery at a submerged bank toe along the Salt Lake Drainage Channel (Qinghai–Xizang Plateau), combining ground-temperature monitoring, repeat UAV surveys, direct-shear and unfrozen-water tests, and unresolved CFD–DEM simulations (OpenFOAM-6 + LIGGGHTS-PUBLIC 3.8.0 + CFDEMcoupling-PUBLIC).

This repository distributes **source code and unit tests only** (MIT License). **Data CSV files — including ground-temperature CSVs and laboratory test CSVs — are intentionally not tracked in this repository.**

---

## 1. Scope of the public repository (what is and is not public)

**Included here:**
- Clean, documented reference implementations of the core analysis algorithms (`algorithms/`), directly corresponding to the equations and methods of the manuscript.
- Historical CFD–DEM post-processing scripts, SLURM job drivers, HPC preflight/release gates and figure-generation scripts (`scripts/`).
- Automated unit tests (`tests/`) and synthetic end-to-end demos that run without any project monitoring or laboratory files.
- Detailed documentation on algorithms, input schemas and HPC case configuration (`docs/`).

**Intentionally NOT included (and blocked by `.gitignore`):**
- **Ground-temperature monitoring CSVs and Excel workbooks** — pending data-owner redistribution permission and final duplicate-timestamp clearance.
- **Third-party geotechnical test report data** (contract `SDK-2018-SY02`, direct-shear and unfrozen-water tables, `.docx`/`.xlsx`/`.pdf` originals or derived CSVs) — third-party report redistribution permission is not confirmed.
- UAV orthophoto and DSM rasters, multi-GB LIGGGHTS dumps and restart files.

`.gitignore` ignores `*.csv`, `*.xlsx`, `*.xls`, `*.docx`, `*.doc`, `*.tif`, `*.tiff`, `*.zip`, `*.pdf`, `*.liggghts_run` and `*.restart` globally, so running `git add .` cannot accidentally upload monitoring or laboratory CSVs. Full-time-series monitoring or laboratory data, if made available in the future under owner permission, will be released as a separate versioned data archive with its own DOI (not merged into this code history). See [`docs/DATA_SCHEMA.md`](docs/DATA_SCHEMA.md).

---

## 2. Repository layout

```
algorithms/                      # Clean, tested reference algorithms (recommended entry point)
  __init__.py                    # Public API re-exports
  particle_release.py            # Source-set mask, cumulative first crossings N(t), rates R_{a,b}, seed stats
  cohesion.py                    # Direct-shear window stats, Mohr fits, unfrozen-water scaling Eq. (9)
  section_datum.py               # Fixed-reference width W_ref, near-bench offset c_bench, channel RMSE
  thermal_thaw.py                # Daily & annual maximum thaw depth from temperature profiles
  orthophoto_alignment.py        # 2D similarity transform, application and leave-one-group-out RMSE

scripts/                         # HPC and historical post-processing scripts
  rebuild_paper_figures.py       # Clean Times New Roman figure builder (supports real CSVs & --demo-synthetic)
  analyze_v6_matrix.py           # Matrix crossing counter (ds[::2] -> 0.25 s sampling)
  make_bankSlope_v6_matrix.py    # Production case generator (three prescribed cohesion states)
  chain_v62.sh / *.slurm         # Slurm submission chains, job scripts and release gates
  release_gates.py               # Restart-hash and matrix-completeness validation gates
  coreg_sens.py                  # Corrected Nuth–Kääb co-registration routines
  figures_v62/                   # Historical R3 figure builders and source-value QA
  pipeline/                      # Matrix figure scripts

docs/
  ALGORITHMS.md                  # Detailed algorithm walkthrough linked to manuscript equations (1)–(15)
  DATA_SCHEMA.md                 # Exact input column schemas and non-redistribution policy
  HPC_AND_REPRODUCIBILITY.md     # Solver versions, boundary conditions, parameters and matrix details

tests/                           # Standard-library unittest suite (37 tests, no external data required)
examples/minimal_crossing_demo/  # Five-particle synthetic LIGGGHTS dump demo
.github/workflows/               # GitHub Actions CI (Python 3.11 and 3.12 on push/PR)
```

---

## 3. Algorithm summary and manuscript correspondence

Detailed derivations and verification numbers are in [`docs/ALGORITHMS.md`](docs/ALGORITHMS.md). In brief:

| Module / function | Manuscript section / Eq. | What it computes |
|---|---|---|
| `algorithms.particle_release.source_particle_ids` | §3.5 | Strict source window $1<x_{0}<2$ m, $y_{0}>0.65$ m |
| `algorithms.particle_release.track_first_crossings` | §3.5, Eq. (11) | Cumulative first observed crossings below $y<0.55$ m on sampled times $t_k$ |
| `algorithms.particle_release.interval_mean_rate` | §3.5, Eq. (12) | Interval mean rate $R_{a,b}=(N(b)-N(a))/(b-a)$ on the nearest sampled times |
| `algorithms.particle_release.summarise_seed_counts` | §3.5, Eq. (13) | Three-seed arithmetic mean and sample SD (`ddof=1`); descriptive only |
| `algorithms.cohesion.shear_window_statistics` | §3.2, Eqs. (6)–(7) | Mean and temporal SD over strict $30<d<50$ mm using recorded displacement |
| `algorithms.cohesion.mohr_envelope_fit` | §3.2, Eq. (8) | Apparent Mohr slope $\mu_{\mathrm{app}}$, intercept $c_{\mathrm{app}}$ and $\varphi_{\mathrm{app}}$ |
| `algorithms.cohesion.near_thaw_cohesion_from_samples` | §3.3, Eq. (9) | Unfrozen-water relative ice-content scaling computed per sample then averaged |
| `algorithms.section_datum.reference_crossing_width` | §2.3, §4.1 | Fixed-reference width $W_{\mathrm{ref}}$ on station-connected segment |
| `algorithms.section_datum.near_bench_vertical_offset` | §2.3, §4.1 | Near-bench median offset $c_{\mathrm{bench}}$ (15–50 m outside crossings, $z_{2022}>z_{\mathrm{ref}}+0.2$ m) |
| `algorithms.thermal_thaw.active_layer_thaw_depth` | §2.2, §4.1 | Maximum thaw depth via interpolated 0 °C crossings of adjacent non-NaN pairs |
| `algorithms.orthophoto_alignment.fit_similarity_transform` | §2.3, Note 1 | Least-squares 2D similarity fit $p_{23}=F(p_{22})$ and horizontal mapping |

### Key scientific scope reminders encoded in the code
1. **Constant prescribed cohesion**: each CFD–DEM simulation uses one fixed $\gamma$ assigned before the run ($2.6\times10^{7}$, $1.38\times10^{7}$ or $0\ \mathrm{J\,m^{-3}}$). The solver does not compute thermal weakening of bonds during a run.
2. **Effective calibration**: $\gamma = 2.6\times10^{7}\ \mathrm{J\,m^{-3}}$ is calibrated against the laboratory mean at nominal 200 kPa normal stress; $\pm13.60\ \mathrm{kPa}$ in the manuscript is temporal SD within one simulation window, not specimen scatter ($154.36\ \mathrm{kPa}$).
3. **0.25 s uniform crossing evaluation**: both the 10 s matrix counts and the time-resolved delivery series are evaluated on the 0.25 s sampled grid (every second 0.125 s dump), so the $t=10\ \mathrm{s}$ values match identically.
4. **Descriptive statistics, not hypothesis tests**: $n_s = 3$ packing seeds; reported $\pm$ values are sample standard deviations among seeds.
5. **Fixed-reference width sensitivity**: fixed-elevation widths on 1V:3H banks amplify residual vertical datum offsets. Near-bench alignment ($c_{\mathrm{bench}}$) is a local sensitivity diagnostic; without surveyed 3D ground control, SfM distortion, residual datum bias and real near-bank settlement cannot be separated.

---

## 4. Quick start

Requirements: Python 3.11 or 3.12.

```bash
# 1. Install core scientific dependencies (NumPy, SciPy, rasterio, matplotlib)
python -m pip install -r requirements-coreg.txt

# 2. Run the complete unit-test suite (37 tests; pure synthetic inputs, no project data needed)
python -m unittest discover -s tests -v

# 3. Run the original five-particle LIGGGHTS dump demo
python examples/minimal_crossing_demo/run_demo.py

# 4. Test the clean publication figure pipeline on synthetic data (writes to a directory of your choice)
python scripts/rebuild_paper_figures.py --demo-synthetic /tmp/slat_fig_demo
```

For reduced JSON/CSV post-processing the standard scientific stack is listed in `requirements-analysis.txt`.

---

## 5. Using the algorithms on your own data

### 5.1 Counting first crossings from a LIGGGHTS `DEM/post` directory

```bash
python -m algorithms.particle_release \
    --case-post-dir /path/to/cases/bankSlope_v6_Tt_U20_s1/DEM/post \
    --stride 2 --dt 5e-6 \
    --output-json N_t_U20_s1.json
```

`--stride 2` evaluates every second saved dump (0.25 s interval for 0.125 s dumps), matching the manuscript matrix counts.

### 5.2 Cohesion scaling from unfrozen-water measurements

```python
from algorithms.cohesion import near_thaw_cohesion_from_samples

# Unfrozen water (vol%) at measured temperatures (°C)
samples = {
    "sample_A": {-10: 5.98, -5: 7.10, -1: 10.69, -0.5: 13.12, -0.1: 17.22, 0.5: 20.53},
    "sample_B": {-10: 6.85, -5: 7.80, -1: 11.20, -0.5: 13.80, -0.1: 18.10, 0.5: 21.40},
}
res = near_thaw_cohesion_from_samples(samples, target_t_c=-0.3, gamma_ref_j_m3=2.6e7)
print(res["mean_gamma_j_m3"], res["sample_gammas_j_m3"])
```

### 5.3 Near-bench vertical-datum sensitivity on cross-section profiles

```python
import numpy as np
from algorithms.section_datum import reference_crossing_width, near_bench_vertical_offset, channel_morphology_residuals

# s: channel-normal distance (m), z22/z23: 2022 and horizontally aligned 2023 elevations (m)
# ref: fixed reference elevation (m); left22/right22: 2022 reference crossings (m)
w22 = reference_crossing_width(s, z22, ref)["width_m"]
off = near_bench_vertical_offset(s, z22, z23, left22, right22, ref)
z23_aligned = np.asarray(off["z_2023_aligned_m"])
w23_aligned = reference_crossing_width(s, z23_aligned, ref)["width_m"]
metrics = channel_morphology_residuals(s, z22, z23_aligned, left22, right22)
```

### 5.4 Rebuilding clean figures from reduced CSV tables

With permitted/reduced source CSVs conforming to `docs/DATA_SCHEMA.md`:

```bash
python scripts/rebuild_paper_figures.py --out-dir ./out_figures \
    --shear-csv path/to/shear_source.csv \
    --crossings-csv path/to/crossings_source.csv \
    --refined-json path/to/refined_rates.json \
    --thaw-csv path/to/thaw_summary.csv --coverage-csv path/to/coverage.csv
```

The script uses Times New Roman (mathtext STIX), saves 600 dpi PNG plus vector PDF/SVG, avoids grey footer notes and plots `—` for uncomputed combinations in the crossings heatmap.

---

## 6. Tests and continuous integration

GitHub Actions (`.github/workflows/release-gates.yml`) runs on Python 3.11 and 3.12:
- `python -m unittest discover -s tests -v` (37 tests: 26 release-gate / Nuth–Kääb / R3 provenance tests + 11 new reference-algorithm tests),
- AST parsing of every `.py` file in the repository,
- `bash -n` shell syntax checks on the SLURM driver scripts.

Release gates reject shared restart hashes across different packing seeds, incomplete 3-seed core matrices, partially present optional groups and failed Slurm submission/watchdog jobs.

---

## 7. Data availability and licensing

- **Code**: MIT License (see `LICENSE`).
- **Monitoring, laboratory and full simulation data**: not redistributed in this repository. Access conditions are described in the companion manuscript's `Data availability` statement and `docs/DATA_SCHEMA.md`. Ground-temperature CSVs and third-party laboratory CSVs are deliberately withheld from this code repository.
