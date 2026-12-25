"""Cohesion calibration, Mohr envelopes and unfrozen-water scaling (Sections 2.4, 3.2–3.3).

Manuscript equations
--------------------
* JKR normal attraction (Eq. 5): ``F_coh = gamma * A_cont``; ``gamma`` is LIGGGHTS
  cohesion energy density in ``J m^-3`` (LIGGGHTS ``cohesionEnergyDensity``).
* Shear and normal stress (Eq. 6): ``tau = F_s / A_s``, ``sigma_n = F_n / A_s``.
* Window mean and temporal standard deviation over ``30 < d < 50 mm`` (Eq. 7):
  ``mean(tau)`` and ``s_tau = sqrt(sum((tau_k - mean)^2) / (N - 1))`` (sample SD, ddof=1).
  Note: ``s_tau`` is temporal variability within one simulation window, NOT specimen scatter.
* Apparent Mohr envelope (Eq. 8):
  ``mean(tau) = c_app + mu_app * mean(sigma_n)``, ``mu_app = tan(varphi_app)``.
* Relative ice-content cohesion scaling (Eq. 9):
  ``gamma(T) = gamma_ref * [w_tot - w_u(T)] / [w_tot - w_u(-1 °C)]``,
  where ``w_u`` is unfrozen-water content (vol%) and ``w_tot`` is approximated by
  measured unfrozen water at ``+0.5 °C``. ``gamma`` is computed per sample first and
  then averaged across samples (not by averaging w_u across samples first).

IMPORTANT — why this module uses recorded displacement instead of legacy time mapping:
    Legacy script ``scripts/analyze_shearbox_v6.py`` estimates displacement from
    ``0.02 * (t - (t_end - 3.0))`` and falls back to a 20–55 mm window. For truncated
    simulations (e.g. an 8.25 mm-particle run stopping at ~18.5 mm true displacement)
    that formula mislabels early loading data as a 30–50 mm window. Always pass
    **measured/recorded shear displacement** (mm) to :func:`shear_window_statistics`.
"""

from __future__ import annotations

import math
from typing import Mapping, Sequence

import numpy as np


def shear_window_statistics(
    displacement_mm: Sequence[float],
    shear_stress_kpa: Sequence[float],
    d_min_mm: float = 30.0,
    d_max_mm: float = 50.0,
    min_samples: int = 5,
) -> dict[str, float]:
    """Mean and sample standard deviation of shear stress in a displacement window (Eq. 7).

    Uses the strict inequality ``d_min_mm < displacement_mm < d_max_mm`` matching the
    manuscript's 30–50 mm calibration window (N = 399 samples at nominal 200 kPa).
    """
    d = np.asarray(displacement_mm, dtype=float)
    tau = np.asarray(shear_stress_kpa, dtype=float)
    if d.shape != tau.shape:
        raise ValueError("displacement_mm and shear_stress_kpa must have equal shape")
    mask = np.isfinite(d) & np.isfinite(tau) & (d > d_min_mm) & (d < d_max_mm)
    n = int(np.count_nonzero(mask))
    if n < min_samples:
        raise ValueError(
            f"Only {n} samples strictly inside ({d_min_mm}, {d_max_mm}) mm; "
            f"need >= {min_samples}. Do NOT substitute an early loading window."
        )
    sel = tau[mask]
    mean = float(np.mean(sel))
    sd = float(np.std(sel, ddof=1)) if n > 1 else 0.0
    return {
        "n_samples": n,
        "mean_kpa": mean,
        "temporal_sd_kpa": sd,
        "d_min_mm": float(d_min_mm),
        "d_max_mm": float(d_max_mm),
    }


def mohr_envelope_fit(
    normal_stress_kpa: Sequence[float],
    shear_stress_kpa: Sequence[float],
) -> dict[str, float]:
    """Unconstrained linear Mohr envelope fit ``tau_bar = c_app + mu_app * sigma_n_bar`` (Eq. 8).

    Returns slope ``mu_app``, apparent friction angle ``varphi_app`` in degrees,
    intercept ``c_app`` (kPa), coefficient of determination ``r2``, and point count.
    Note that simplified JKR cohesion produces normal-stress-dependent apparent friction
    (slope increases with cohesion energy density), so ``c_app`` and ``varphi_app`` are
    envelope descriptors of the calibrated particle response, not pure Mohr–Coulomb constants.
    """
    s = np.asarray(normal_stress_kpa, dtype=float)
    t = np.asarray(shear_stress_kpa, dtype=float)
    if s.shape != t.shape or s.size < 2:
        raise ValueError("Need matching 1-D arrays with at least two (sigma_n, tau) points")
    slope, intercept = np.polyfit(s, t, 1)
    pred = slope * s + intercept
    ss_res = float(np.sum((t - pred) ** 2))
    ss_tot = float(np.sum((t - np.mean(t)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return {
        "mu_app": float(slope),
        "phi_app_deg": float(np.degrees(np.arctan(slope))),
        "c_app_kpa": float(intercept),
        "r2": r2,
        "n_levels": int(s.size),
    }


def gamma_from_relative_ice_content(
    w_u_t_vol_pct: float | np.ndarray,
    w_tot_vol_pct: float,
    w_u_ref_vol_pct: float,
    gamma_ref_j_m3: float = 2.6e7,
) -> float | np.ndarray:
    """Relative ice-content cohesion scaling (Eq. 9).

    Parameters
    ----------
    w_u_t_vol_pct : float or array
        Unfrozen-water content (vol%) at target temperature ``T``.
    w_tot_vol_pct : float
        Total water-content surrogate ``w_tot`` (measured unfrozen water at ``+0.5 °C``, vol%).
    w_u_ref_vol_pct : float
        Unfrozen-water content (vol%) at the reference temperature ``-1 °C``.
    gamma_ref_j_m3 : float
        Calibrated cohesion energy density at ``-1 °C`` (default ``2.6e7 J m^-3``).
    """
    denom = w_tot_vol_pct - w_u_ref_vol_pct
    if abs(denom) < 1e-12:
        raise ValueError("Zero denominator: w_tot equals w_u at reference temperature")
    return gamma_ref_j_m3 * (w_tot_vol_pct - np.asarray(w_u_t_vol_pct, dtype=float)) / denom


def near_thaw_cohesion_from_samples(
    unfrozen_water_table: Mapping[str, Mapping[float, float]],
    target_t_c: float = -0.3,
    t_ref_c: float = -1.0,
    t_tot_c: float = 0.5,
    gamma_ref_j_m3: float = 2.6e7,
    pool_water_first: bool = False,
) -> dict:
    """Estimate cohesion at ``target_t_c`` for a set of measured sample curves.

    Parameters
    ----------
    unfrozen_water_table : dict
        Mapping ``sample_id -> {temperature_C: unfrozen_water_vol_pct}`` for measured nodes.
    target_t_c : float
        Target temperature in °C (default ``-0.3 °C`` for nominal near-thaw). ``w_u(T)``
        is interpolated linearly between bracketing measured nodes for each sample.
    pool_water_first : bool
        If ``False`` (default, manuscript rule), compute ``gamma_i`` per sample using Eq. (9)
        and then average over samples. If ``True``, average ``w_u`` across samples first
        and then scale once (reported in Section 3.3 as a transparent sensitivity check).

    Returns
    -------
    dict with keys ``mean_gamma_j_m3``, ``sample_gammas_j_m3``, ``n_samples``, and
    ``target_t_c``.
    """
    sample_ids = sorted(unfrozen_water_table.keys())
    if not sample_ids:
        raise ValueError("unfrozen_water_table is empty")
    g_vals = []
    w_t_list, w_ref_list, w_tot_list = [], [], []
    for sid in sample_ids:
        tab = {float(k): float(v) for k, v in unfrozen_water_table[sid].items()}
        nodes_t = np.array(sorted(tab.keys()), dtype=float)
        nodes_w = np.array([tab[t] for t in nodes_t], dtype=float)
        if target_t_c < nodes_t.min() - 1e-9 or target_t_c > nodes_t.max() + 1e-9:
            raise ValueError(f"target_t_c={target_t_c} lies outside measured nodes [{nodes_t.min()}, {nodes_t.max()}] for {sid}")
        w_t = float(np.interp(target_t_c, nodes_t, nodes_w))
        w_ref = tab[t_ref_c]
        w_tot = tab[t_tot_c]
        w_t_list.append(w_t); w_ref_list.append(w_ref); w_tot_list.append(w_tot)
        g_vals.append(float(gamma_from_relative_ice_content(w_t, w_tot, w_ref, gamma_ref_j_m3)))

    if pool_water_first:
        mean_gamma = float(gamma_from_relative_ice_content(
            np.mean(w_t_list), float(np.mean(w_tot_list)), float(np.mean(w_ref_list)), gamma_ref_j_m3
        ))
    else:
        mean_gamma = float(np.mean(g_vals))

    return {
        "mean_gamma_j_m3": mean_gamma,
        "sample_gammas_j_m3": g_vals,
        "n_samples": len(sample_ids),
        "target_t_c": target_t_c,
        "pool_water_first": pool_water_first,
    }
