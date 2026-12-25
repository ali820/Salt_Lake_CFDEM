# Input Data Schemas and Non-Redistribution Policy

## 1. What is and is not in this repository

This repository distributes **source code and unit-test scripts only** (MIT License).

**Data files intentionally excluded from public Git tracking:**

| Data category | Format | Why not in this public repository |
|---|---|---|
| Ground-temperature monitoring records | `.xlsx`, `.csv` | Raw monitoring records belong to the project monitoring owner; publication/redistribution permission and duplicate-timestamp rule confirmation must be completed before public release. **Not included by design.** |
| Geotechnical laboratory test data (direct shear Table 9, unfrozen water Table 5, full reports) | `.docx`, `.xlsx`, `.csv`, `.pdf` | Extracted from a third-party testing contract report (`SDK-2018-SY02`). Third-party report redistribution rights are not confirmed. **Not included by design.** |
| UAV orthophotos and DSMs | `.tif`, `.tiff` | Large imagery files (3.4 cm ground resolution) and site imagery permission clearance. **Not included.** |
| LIGGGHTS particle dumps and restart files | `dump*.liggghts_run`, `*.restart` | Multi-GB HPC simulation archives. **Not included.** |

**Anti-accidental-commit guard**: `.gitignore` explicitly ignores `*.csv`, `*.xls`, `*.xlsx`, `*.doc`, `*.docx`, `*.tif`, `*.tiff`, `*.zip`, `*.liggghts_run` and `*.restart`, in addition to `data/`, `cases/`, `figures/` and `outputs/`. Therefore running `git add .` on a working copy cannot silently commit ground-temperature CSVs or laboratory CSVs. Do **not** override `.gitignore` with `git add -f` for restricted data.

If data owners grant permission for derived summary tables to be shared later, that release should be published as a separate versioned data archive (for example on Zenodo or Science Data Bank with its own DOI and license) and linked from the manuscript `Data availability` statement.

---

## 2. Expected schemas for user-supplied inputs

The functions in `algorithms/` take NumPy arrays or standard Python dicts. If you have permission to use project data or reduced tables, the expected column formats are:

### 2.1 Unfrozen-water samples (`near_thaw_cohesion_from_samples`)
Input: Python dict `sample_id -> {temperature_C: unfrozen_water_vol_pct}` with temperature keys `-10.0, -5.0, -1.0, -0.5, -0.1, 0.5` (°C) and values in volume percent (`vol%`).
Equivalent long-table columns: `sample_id` (str), `T_degC` (float), `unfrozen_water_vol_pct` (float), `selected_in_model` (bool).

### 2.2 Numerical shear (`shear_window_statistics`, `mohr_envelope_fit`)
Columns expected by `scripts/rebuild_paper_figures.py --shear-csv`:
- `panel`: `"stress_displacement"` | `"mohr"` | `"particle_size"`
- `gamma_J_m3`: cohesion energy density (`J m^-3`)
- `particle_diameter_mm`: particle diameter (mm)
- `displacement_mm`: recorded shear displacement (mm)
- `shear_stress_kPa`, `normal_stress_kPa`: shear and normal stress (kPa)
- `temporal_sd_kPa`: window temporal standard deviation (used on `mohr` rows)
- `metric`: `"peak"` on particle-size peak rows

### 2.3 LIGGGHTS dump directories (`analyse_dump_directory`)
Files named `dump*.liggghts_run` in each case's `DEM/post/` directory, with `ITEM: ATOMS` columns including at least `id`, `x`, `y`. Initial dump `t=0` must contain the source configuration.

### 2.4 Crossings summary CSV (`plot_crossings_matrix`)
Columns: `thermal_state` (`Tf`, `Tm`, `Tt`), `U_target_m_s` (float: 1.0, 1.5, 2.0, 3.0), `first_observed_toe_crossings_by_10s` (float or int; three rows per simulated combination for seeds 1–3). Uncomputed combinations (e.g. frozen/near-thaw at 1.5 m s⁻¹) are simply omitted and rendered as `—`.

### 2.5 Refined rates JSON (`plot_temporal_delivery`)
JSON containing top-level key `"crossing_series"` mapping case IDs such as `"bankSlope_v6_Tt_U20_s1"` and `"bankSlope_v6_Tt_U30L_s1"` to objects with `"time_s"` (0.25 s spacing) and `"cumulative_first_crossings"` arrays.

### 2.6 Thaw depth summary CSV (`plot_thaw_depth`)
Columns: `site` (`"QSH-3#"` or `"QSH-4#"`), `position` (`"Bank shoulder"`, `"Bank toe"`, `"Channel center"`), `year` (int), `max_thaw_depth_m` (float, metres). Optional coverage metadata CSV (`--coverage-csv`) supplies `site` (`"QSH-3"`, `"QSH-4"`), `position`, `valid_start` and `valid_end` ISO timestamps to set partial-year open-symbol flags automatically.
