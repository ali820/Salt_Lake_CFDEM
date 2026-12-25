# Algorithm Reference

This document maps the clean reference modules in `algorithms/` to the equations and methods of the companion *Engineering Geology* manuscript:

> *Contact cohesion control on particle release and transport at a warm-permafrost channel bank toe: Field, laboratory and CFD–DEM study*

All modules use NumPy and plain Python data structures (JSON/CSV inputs via standard library or pandas where specified). None of the core functions require ground-temperature CSVs or laboratory report files to be present in the repository; unit tests in `tests/test_algorithms_reference.py` run on synthetic inputs.

---

## 1. CFD–DEM coupling and contact law (Sections 3.1–3.3, Eqs. 1–5)

Fluid motion is solved on the computational grid (OpenFOAM-6, `cfdemSolverPiso`, $k$–$\varepsilon$ closure, fluid density $1000\ \mathrm{kg\,m^{-3}}$) and particle motion by LIGGGHTS-PUBLIC 3.8.0:

$$\frac{\partial \varepsilon_f}{\partial t} + \nabla \cdot (\varepsilon_f \mathbf{u}_f) = 0 \tag{1}$$
$$\frac{\partial(\varepsilon_f \rho_f \mathbf{u}_f)}{\partial t} + \nabla \cdot (\varepsilon_f \rho_f \mathbf{u}_f \mathbf{u}_f) = -\varepsilon_f \nabla p + \nabla \cdot (\varepsilon_f \boldsymbol{\tau}_{\mathrm{eff}}) + \varepsilon_f \rho_f \mathbf{g} - \mathbf{F}_{\mathrm{fp}} \tag{2}$$

Particle translation and rotation (Eqs. 3–4) include cohesive contact, Di Felice drag, pressure-gradient, viscous and buoyancy forces (fluid-induced lift and torque are not included). Coupling exchange occurs every 500 DEM steps (`dt_DEM = 5 µs`, CFD step 2.5 ms).

Contact cementation uses the simplified JKR model (Johnson et al., 1971):

$$F_{\mathrm{coh}} = \gamma A_{\mathrm{cont}} \tag{5}$$

In LIGGGHTS `cohesionEnergyDensity`, $\gamma$ has units of $\mathrm{J\,m^{-3}}$. **Three discrete $\gamma$ states are hard-coded before each run and held constant during the simulation** (frozen $2.6\times10^{7}\ \mathrm{J\,m^{-3}}$ at nominal label $-1\,^{\circ}\mathrm{C}$; nominal near-thaw $1.38\times10^{7}\ \mathrm{J\,m^{-3}}$ at label $-0.3\,^{\circ}\mathrm{C}$; thawed $0$). The solver does not interpolate $\gamma(T)$ online and does not solve heat transfer.

---

## 2. Cohesion calibration and unfrozen-water scaling (`algorithms/cohesion.py`)

### 2.1 Shear window statistics (Eqs. 6–7)

$$\tau(t) = \frac{F_s(t)}{A_s},\qquad \sigma_n(t) = \frac{F_n(t)}{A_s} \tag{6}$$
$$\bar{\tau} = \frac{1}{N}\sum_{k=1}^{N}\tau_k,\qquad s_\tau = \sqrt{\frac{1}{N-1}\sum_{k=1}^{N}(\tau_k - \bar{\tau})^2} \tag{7}$$

`shear_window_statistics(displacement_mm, shear_stress_kpa)` selects **strictly** $30 < d < 50\ \mathrm{mm}$ (displacement in **mm**) and uses `ddof=1`.

* On the calibrated $\gamma = 2.6\times10^{7}\ \mathrm{J\,m^{-3}}$ run at nominal 200 kPa normal stress, this yields $N=399$, $\bar{\tau}=365.3781\ \mathrm{kPa}$, $s_\tau=13.6008\ \mathrm{kPa}$ (window mean measured normal stress $202.09\ \mathrm{kPa}$).
* Here $s_\tau$ is **temporal variability within one simulation window**, not specimen-to-specimen standard deviation ($154.36\ \mathrm{kPa}$ for the 26 laboratory table values).
* **Safety check against legacy script bug**: legacy `scripts/analyze_shearbox_v6.py` computes displacement from `t - (t_end - 3.0)`. For a truncated run that stops at 18.5 mm true displacement (e.g. the 8.25 mm particle sensitivity case), that formula mislabels initial loading data as the 30–50 mm window. `shear_window_statistics` requires recorded displacement and raises `ValueError` if fewer than `min_samples` points exist inside the strict window.

### 2.2 Mohr envelope fit (Eq. 8)

`mohr_envelope_fit(normal_stress_kpa, shear_stress_kpa)` fits $\bar{\tau} = c_{\mathrm{app}} + \mu_{\mathrm{app}}\bar{\sigma}_n$, $\mu_{\mathrm{app}} = \tan\varphi_{\mathrm{app}}$ by ordinary least squares.

With simplified JKR contacts, apparent friction increases with cohesion density: slopes are 0.7536 ($\gamma=0$), 1.1812 ($\gamma=1.3\times10^{7}$, offline intermediate sensitivity run) and 1.5204 ($\gamma=2.6\times10^{7}$). Fits are normal-stress dependent and calibration is anchored at nominal 200 kPa.

### 2.3 Unfrozen-water relative ice-content scaling (Eq. 9)

$$\gamma(T) = \gamma_{-1}\frac{w_{\mathrm{tot}} - w_u(T)}{w_{\mathrm{tot}} - w_u(-1\,^{\circ}\mathrm{C})} \tag{9}$$

`near_thaw_cohesion_from_samples(table, target_t_c=-0.3)`:
1. Linearly interpolates $w_u(T)$ between measured temperature nodes (`-10, -5, -1, -0.5, -0.1, +0.5 °C`, in `vol%`) for each sample.
2. Takes $w_{\mathrm{tot}} = w_u(+0.5\,^{\circ}\mathrm{C})$.
3. Applies Eq. (9) **per sample**, then averages $\gamma_i$ across samples (`pool_water_first=False`).

Verification values: four selected curves give $1.380\times10^{7}\ \mathrm{J\,m^{-3}}$; all ten curves give $1.641\times10^{7}\ \mathrm{J\,m^{-3}}$. Setting `pool_water_first=True` computes the sensitivity alternative (pooling $w_u$ first gives $1.391\times10^{7}$ and $1.525\times10^{7}\ \mathrm{J\,m^{-3}}$).

Offline continuous display curves set $\gamma = 0$ for $T \ge 0\,^{\circ}\mathrm{C}$ as an imposed melt cutoff; this cutoff is **not** an algebraic consequence of Eq. (9) and is not used by the CFD–DEM solver.

---

## 3. Particle release and delivery (`algorithms/particle_release.py`, Section 3.5, Eqs. 11–13)

* Source set $\mathcal{S}$: `source_particle_ids` selects unique IDs with $1 < x_{i,0} < 2\ \mathrm{m}$ and $y_{i,0} > 0.65\ \mathrm{m}$ (strict inequalities).
* Dump cadence: 25,000 DEM steps $\times\ 5\ \mu\mathrm{s} = 0.125\ \mathrm{s}$ per saved dump (81 dumps over 10 s).
* Crossings $N(t)$: `track_first_crossings` evaluates source particles **present in the domain** at sampled output times $t_k$ (default stride 2 dumps = 0.25 s) and accumulates the set of IDs observed with $y_i < 0.55\ \mathrm{m}$:

$$N(t) = \sum_{i \in \mathcal{S}} I\!\left[\min_{t_k \le t} y_i(t_k) < 0.55\ \mathrm{m}\right] \tag{11}$$

* Interval mean rate (Eq. 12): `interval_mean_rate(times_s, N, a_s, b_s)` computes $[N(t_{i1}) - N(t_{i0})]/(t_{i1}-t_{i0})$ at the nearest sampled output times to $a_s$ and $b_s$:
$$R_{a,b} = \frac{N(b) - N(a)}{b - a} \tag{12}$$
* Three-seed descriptive summary (Eq. 13): `summarise_seed_counts` returns mean and sample SD (`ddof=1`, $n_s=3$):
$$\bar{N} = \frac{1}{n_s}\sum_{s=1}^{n_s}N_s,\qquad s_N = \sqrt{\frac{1}{n_s-1}\sum_{s=1}^{n_s}(N_s-\bar{N})^2},\qquad n_s = 3 \tag{13}$$

**Uniform-resolution rule**: time-resolved plots and interval rates are computed on the 0.25 s sampled series (not a mix of 1.0 s and 0.25 s sampling). On that uniform series, cumulative counts at $t = 10\ \mathrm{s}$ equal the matrix summary exactly ($3564.3\pm607.9$ at 2 m s⁻¹ target, $9484.7\pm1098.0$ at 3 m s⁻¹ target).

Morphology metrics (Eqs. 14–15):
* $z_{95}(y_j)$ is the 95th percentile of particle $z$ in 0.1 m bank-normal bins ($1<x<2\ \mathrm{m}$, bins with <4 particles undefined):
$$z_{95}(y_j) = P_{95}\{z_i : 1<x_i<2\ \mathrm{m},\ y_j \le y_i < y_j+0.1\ \mathrm{m}\} \tag{14}$$
* Cross-sectional displacement excludes periodic streamwise $\Delta x$:
$$\Delta r_{i,yz} = \sqrt{[y_i(t)-y_i(0)]^2 + [z_i(t)-z_i(0)]^2} \tag{15}$$

---

## 4. Channel-normal geometry and vertical-datum sensitivity (`algorithms/section_datum.py`)

`reference_crossing_width(distances_m, elevations_m, reference_m, preferred_distance_m=0.0)`:
1. Finds contiguous runs of sample indices with $z < z_{\mathrm{ref}}$.
2. Selects the run nearest `preferred_distance_m` (station-connected channel segment).
3. Linearly interpolates both boundary crossings against adjacent points and returns $|s_{\mathrm{right}} - s_{\mathrm{left}}|$.

`near_bench_vertical_offset` computes $c_{\mathrm{bench}} = \mathrm{median}(z_{2023}-z_{2022})$ over points satisfying:
- $s \in [s_{\mathrm{left,22}}-50,\, s_{\mathrm{left,22}}-15] \cup [s_{\mathrm{right,22}}+15,\, s_{\mathrm{right,22}}+50]$ (m),
- $z_{2022} > z_{\mathrm{ref}} + 0.2\ \mathrm{m}$,
- at least 50 valid points.

It then shifts the 2023 profile by $-c_{\mathrm{bench}}$, and `channel_morphology_residuals` computes median $\Delta z$ and RMSE over $s \in [s_{\mathrm{left,22}},\, s_{\mathrm{right,22}}]$.

---

## 5. Active-layer maximum thaw depth (`algorithms/thermal_thaw.py`, Section 2.2)

`active_layer_thaw_depth` implements the exact rule used for Figure 6 (`scripts/analyze_thermal.py`):
- Sort profile by depth; iterate over adjacent pairs $(z_i, z_{i+1})$;
- Skip any pair containing a NaN (missing layers are **not** bridged);
- For $T_i > 0\,^{\circ}\mathrm{C}$ and $T_{i+1} \le 0\,^{\circ}\mathrm{C}$, compute linear crossing depth and take `max` across all such pairs; for $T_i > 0\,^{\circ}\mathrm{C}$ in the bottom pair, include $z_{i+1}$.
- Round daily values to 2 decimals; annual maximum is the maximum over valid days.

Calendar-year rule: 2020 records start on 18 September 2020 and some 2024 cable records end before 31 December (open symbols in Figure 6). Multi-year deepening comparisons use complete calendar years 2021–2024.

---

## 6. Orthophoto-assisted horizontal alignment (`algorithms/orthophoto_alignment.py`, Section 2.3, Note 1)

`fit_similarity_transform(src_xy, dst_xy)` fits a proper 2D similarity transform $\mathbf{p}_{23} = F(\mathbf{p}_{22}) = s R(\theta)\mathbf{p}_{22} + \mathbf{t}$ by least squares in local double-precision coordinates.

Aligned 2023 DSM elevations at 2022 reference coordinates $\mathbf{p}$ are sampled at $F(\mathbf{p})$ (`apply_similarity`), retaining the original vertical plane (no vertical shift fitted during horizontal alignment). `leave_one_group_out_similarity_rmse` computes k-fold (four-corner) hold-out RMSEs and returns both the mean of fold RMSEs and pooled RMSE. Feature extraction and SIFT matching use OpenCV/SIFT in the project preprocessing pipeline (`scripts/`); the geometric fitting and error propagation are isolated and tested here.
