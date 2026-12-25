#!/usr/bin/env python3
"""Reproduce clean manuscript figures from reduced plotting CSV tables.

Design
------
* Font rule: Times New Roman for all English/number labels, STIX for mathtext,
  vector PDF/SVG plus 600 dpi PNG/TIFF.
* No grey footer footnotes inside figure frames; panel labels ``(a)``, ``(b)`` ...
  placed consistently; legends placed in plot whitespace.
* Source CSVs are read strictly **read-only**; outputs are written only to ``--out-dir``.
* Two input sources are supported for each plot function:
    - real reduced source CSVs via explicit paths (schemas documented in ``docs/DATA_SCHEMA.md``);
    - synthetic demonstration data via ``--demo-synthetic DIR`` so that reviewers can
      test the plotting pipeline without restricted monitoring or simulation data.

Run modes
---------
1. Synthetic end-to-end demonstration (writes only under the given directory):
       python scripts/rebuild_paper_figures.py --demo-synthetic /tmp/fig_demo

2. Individual real-data figures (any subset can be run independently):
       python scripts/rebuild_paper_figures.py --out-dir /path/to/out \
           --shear-csv Fig03_source.csv \
           --unfrozen-csv unfrozen_water_long.csv \
           --crossings-csv crossings_summary_source.csv \
           --refined-json refined_rates.json
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman"],
    "mathtext.fontset": "stix",
    "font.size": 10.0,
    "axes.labelsize": 10.0,
    "axes.titlesize": 10.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "legend.fontsize": 8.8,
    "axes.linewidth": 0.85,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

C_BLUE, C_RED, C_ORANGE, C_GRAY = "#1F6FB2", "#C43D2B", "#E6862A", "#6E6E6E"


def save_figure(fig: plt.Figure, out_dir: Path, stem: str, formats: tuple[str, ...] = ("png", "pdf", "svg")) -> list[Path]:
    """Save figure in vector + raster formats (600 dpi raster) and close it."""
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for ext in formats:
        p = out_dir / f"{stem}.{ext}"
        opts = {"bbox_inches": "tight", "pad_inches": 0.05}
        if ext in ("png", "tiff"):
            opts["dpi"] = 600
        fig.savefig(p, **opts)
        paths.append(p)
    plt.close(fig)
    return paths


def _tag(ax: plt.Axes, letter: str, y: float = 0.97) -> None:
    ax.text(0.03, y, f"({letter})", transform=ax.transAxes, ha="left", va="top",
            fontsize=11, fontweight="bold", zorder=30,
            bbox={"boxstyle": "round,pad=0.1", "facecolor": "white", "edgecolor": "none", "alpha": 0.94})


def plot_shear_calibration(shear_csv: Path | str, out_dir: Path) -> list[Path]:
    """Figure 3: numerical direct-shear stress–displacement, Mohr envelope fits and peak sensitivity.

    Expected CSV columns: ``panel``, ``gamma_J_m3``, ``particle_diameter_mm``,
    ``displacement_mm``, ``shear_stress_kPa``, ``normal_stress_kPa``, ``temporal_sd_kPa``, ``metric``.
    Panel (c) plots peak shear stress only (never a 30–50 mm window mean from truncated runs).
    """
    df = pd.read_csv(shear_csv)
    fig = plt.figure(figsize=(6.8, 2.75), facecolor="white")
    ax1 = fig.add_axes([0.075, 0.20, 0.265, 0.68])
    ax2 = fig.add_axes([0.405, 0.20, 0.265, 0.68])
    ax3 = fig.add_axes([0.735, 0.20, 0.25, 0.68])

    sd_sub = df[df["panel"] == "stress_displacement"]
    ax1.axhline(373.27, color=C_RED, ls="--", lw=1.2, zorder=2)
    for g, col, lab in [(0.0, C_GRAY, r"$\gamma=0$"), (1.3e7, C_ORANGE, r"$1.3\times10^{7}$"),
                        (2.6e7, C_BLUE, r"$2.6\times10^{7}\ \mathrm{J\,m^{-3}}$")]:
        sub = sd_sub[np.isclose(sd_sub["gamma_J_m3"], g)].sort_values("displacement_mm")
        if len(sub):
            ax1.plot(sub["displacement_mm"], sub["shear_stress_kPa"], color=col, lw=1.5, label=lab, zorder=4)
    ax1.legend(loc="lower right", ncol=2, frameon=True, framealpha=0.96, edgecolor="none", fontsize=7.0, borderpad=0.25)
    ax1.set_xlabel("Shear displacement (mm)"); ax1.set_ylabel(r"Shear stress $\tau$ (kPa)")
    ax1.set_title("Stress–displacement"); _tag(ax1, "a")

    mohr = df[df["panel"] == "mohr"]
    for g, col in ((0.0, C_GRAY), (1.3e7, C_ORANGE), (2.6e7, C_BLUE)):
        sub = mohr[np.isclose(mohr["gamma_J_m3"], g)].sort_values("normal_stress_kPa")
        if len(sub) >= 2:
            x, y, err = sub["normal_stress_kPa"].values, sub["shear_stress_kPa"].values, sub["temporal_sd_kPa"].fillna(0).values
            coef = np.polyfit(x, y, 1)
            ax2.errorbar(x, y, yerr=err, fmt="o", color=col, ecolor=col, markersize=5.5, capsize=2.5, lw=1.0, zorder=5)
            ax2.plot(np.linspace(0, 225, 50), np.polyval(coef, np.linspace(0, 225, 50)), color=col, lw=1.5, zorder=3)
    ax2.set_xlabel(r"Window mean $\sigma_n$ (kPa)"); ax2.set_ylabel(r"Window mean $\bar{\tau}$ (kPa)")
    ax2.set_title("Mohr fits (30–50 mm)"); _tag(ax2, "b")

    ps = df[df["panel"] == "particle_size"]
    peaks = []
    diams = [25.0, 12.5, 8.25]
    for d in diams:
        r = ps[(np.isclose(ps["particle_diameter_mm"], d)) & (ps["metric"] == "peak")]["shear_stress_kPa"].values
        peaks.append(float(r[0]) if len(r) else 0.0)
    ax3.bar(np.arange(3), peaks, width=0.5, color=C_BLUE, edgecolor="black", lw=0.6, zorder=3)
    for xi, pv in zip(np.arange(3), peaks):
        ax3.text(xi, pv + 10, f"{pv:.1f}", ha="center", va="bottom", fontsize=8.5)
    ax3.set_xticks(np.arange(3), ["25", "12.5", "8.25"])
    ax3.set_ylim(0, max(peaks) * 1.2 if max(peaks) > 0 else 100)
    ax3.set_xlabel("Particle diameter (mm)"); ax3.set_ylabel("Peak shear stress (kPa)")
    ax3.set_title("Particle-size peaks"); _tag(ax3, "c")
    return save_figure(fig, out_dir, "Fig03_shear_calibration")


def plot_crossings_matrix(crossings_csv: Path | str, out_dir: Path) -> list[Path]:
    """Figure 8: 3-seed mean±SD heatmap (4 velocity columns, '—' for unrun cells) and seed scatter.

    Expected CSV columns: ``thermal_state`` (Tf/Tm/Tt), ``U_target_m_s``,
    ``first_observed_toe_crossings_by_10s``.
    """
    df = pd.read_csv(crossings_csv)
    fig = plt.figure(figsize=(6.8, 2.85), facecolor="white")
    ax1 = fig.add_axes([0.16, 0.19, 0.31, 0.65])
    ax2 = fig.add_axes([0.66, 0.19, 0.32, 0.65])
    states = [("Tf", "Frozen\n(−1 °C)"), ("Tm", "Near-thaw\n(−0.3 °C)"), ("Tt", "Thawed\n(γ = 0)")]
    us = [1.0, 1.5, 2.0, 3.0]
    mat = np.full((3, 4), np.nan)
    for i, (st, _) in enumerate(states):
        for j, u in enumerate(us):
            vals = df[(df["thermal_state"] == st) & np.isclose(df["U_target_m_s"], u)]["first_observed_toe_crossings_by_10s"].values
            if len(vals):
                mat[i, j] = np.mean(vals)
    im = ax1.imshow(np.where(np.isnan(mat), 1.0, mat + 1.0), cmap="cividis", norm=LogNorm(vmin=1, vmax=10000), aspect="auto")
    for i in range(3):
        for j in range(4):
            if np.isnan(mat[i, j]):
                ax1.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor="#F2F2F2", edgecolor="white", lw=1, zorder=3))
                ax1.text(j, i, "—", ha="center", va="center", fontsize=12, color="#777777", zorder=4)
            else:
                vals = df[(df["thermal_state"] == states[i][0]) & np.isclose(df["U_target_m_s"], us[j])]["first_observed_toe_crossings_by_10s"].values
                m, sdv = np.mean(vals), np.std(vals, ddof=1)
                txt = "0" if m == 0 else f"{m:.1f}\n± {sdv:.1f}"
                ax1.text(j, i, txt, ha="center", va="center", fontsize=8.4, fontweight="bold",
                         color="white" if (mat[i, j] + 1) < 200 else "black", linespacing=1.15, zorder=6)
    ax1.set_xticks(range(4), ["1", "1.5", "2", "3"])
    ax1.set_yticks(range(3), [s[1] for s in states], fontsize=9.0)
    ax1.set_xlabel(r"$U_{\mathrm{target}}$ (m s$^{-1}$)"); ax1.set_title("Mean first crossings by 10 s", pad=6)
    ax1.text(0.0, 1.02, "(a)", transform=ax1.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom", clip_on=False)
    cax = fig.add_axes([0.49, 0.19, 0.015, 0.65])
    cb = fig.colorbar(im, cax=cax)
    cb.set_ticks([1, 10, 100, 1000, 10000]); cb.ax.set_yticklabels(["1", "10", "100", "1000", "10k"], fontsize=8)
    cb.set_label("Mean + 1", fontsize=8.5)

    for code, col, mk, lab in (("Tf", C_BLUE, "o", "Frozen"), ("Tm", C_ORANGE, "s", "Nominal near-thaw"), ("Tt", C_RED, "^", "Thawed")):
        xs, ym = [], []
        for j, u in enumerate(us):
            vals = df[(df["thermal_state"] == code) & np.isclose(df["U_target_m_s"], u)]["first_observed_toe_crossings_by_10s"].values
            if len(vals):
                ax2.plot([j] * len(vals), np.log10(vals + 1), marker=mk, ls="none", color=col, markersize=5.5, label=lab if j == 0 else None, zorder=4)
                ax2.plot([j - 0.08, j + 0.08], [np.log10(np.mean(vals) + 1)] * 2, color="black", lw=1.6, zorder=6)
                xs.append(j); ym.append(np.log10(np.mean(vals) + 1))
        ax2.plot(xs, ym, color=col, lw=1.2, alpha=0.8, zorder=3)
    ax2.set_yticks(np.log10(np.array([0, 10, 100, 1000, 10000]) + 1), ["0", "10", "100", "1k", "10k"])
    ax2.set_xticks(range(4), ["1", "1.5", "2", "3"])
    ax2.set_ylabel(r"First crossings, $N_{10}$"); ax2.set_xlabel(r"$U_{\mathrm{target}}$ (m s$^{-1}$)")
    ax2.set_title("Seed values and means", pad=6)
    ax2.text(0.0, 1.02, "(b)", transform=ax2.transAxes, fontsize=11, fontweight="bold", ha="left", va="bottom", clip_on=False)
    ax2.legend(loc="upper left", frameon=True, framealpha=0.96, edgecolor="none", fontsize=8.0)
    return save_figure(fig, out_dir, "Fig08_bank_toe_crossings")


def plot_temporal_delivery(refined_json: Path | str, out_dir: Path) -> list[Path]:
    """Figure 9: temporal delivery computed on one uniform sampling grid (0.25 s).

    Expected JSON structure: ``{ "bankSlope_v6_Tt_U20_s1": {"time_s": [...], "cumulative_first_crossings": [...]}, ... }``
    for seeds 1–3 at ``U20`` (10 s) and ``U30L`` (20 s). Uses uniform 0.25 s sampled series
    so that the cumulative count at t = 10 s matches the matrix summary identically.
    """
    p2 = json.loads(Path(refined_json).read_text(encoding="utf-8"))["crossing_series"] if isinstance(refined_json, (str, Path)) else refined_json
    fig = plt.figure(figsize=(6.8, 2.8), facecolor="white")
    ax1 = fig.add_axes([0.09, 0.20, 0.39, 0.66])
    ax2 = fig.add_axes([0.60, 0.20, 0.37, 0.66])
    ax1.axvspan(10, 20.6, color="#F3F3F3", zorder=0)
    for prefix, tmax, col, lab in [("bankSlope_v6_Tt_U20_s", 10.0, C_ORANGE, r"$U_{\mathrm{target}} = 2$ m s$^{-1}$"),
                                   ("bankSlope_v6_Tt_U30L_s", 20.0, C_RED, r"$U_{\mathrm{target}} = 3$ m s$^{-1}$")]:
        ts_l, cs_l = [], []
        for s in (1, 2, 3):
            rec = p2[f"{prefix}{s}"]
            t = np.asarray(rec["time_s"], dtype=float)
            c = np.asarray(rec["cumulative_first_crossings"], dtype=float)
            keep = t <= tmax + 1e-6
            ts_l.append(t[keep]); cs_l.append(c[keep])
            ax1.plot(t[keep], c[keep], color=col, lw=0.9, alpha=0.35, zorder=2)
        ax1.plot(ts_l[0], np.mean(np.vstack(cs_l), axis=0), color=col, lw=2.2, label=lab, zorder=5)
        # Interval rates directly from cumulative differences at t=0,5,10,20 on the same series
        for a, b in ((0.0, 5.0), (5.0, 10.0)) + (((10.0, 20.0),) if tmax > 15 else ()):
            rates = []
            for t_arr, c_arr in zip(ts_l, cs_l):
                i0 = int(np.argmin(np.abs(t_arr - a))); i1 = int(np.argmin(np.abs(t_arr - b)))
                rates.append((c_arr[i1] - c_arr[i0]) / (t_arr[i1] - t_arr[i0]))
            u_pos = 2.0 if tmax < 15 else 3.0
            off = {(0.0, 5.0): -0.18, (5.0, 10.0): (0.18 if tmax < 15 else 0.0), (10.0, 20.0): 0.18}[(a, b)]
            xpos = u_pos + off
            mk = {(0.0, 5.0): "o", (5.0, 10.0): "s", (10.0, 20.0): "^"}[(a, b)]
            ax2.plot([xpos] * len(rates), rates, marker=mk, ls="none", color=col, markersize=6, zorder=5)
            ax2.errorbar([xpos], [np.mean(rates)], yerr=float(np.std(rates, ddof=1)), fmt="none", ecolor="black", capsize=3, zorder=6)
    ax1.axvline(10, color="0.45", ls="--", lw=1.0, zorder=3)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.96, edgecolor="none", fontsize=8.6)
    ax1.set_xlim(0, 20.6); ax1.set_ylim(bottom=0)
    ax1.set_xlabel("Elapsed simulation time (s)"); ax1.set_ylabel("Cumulative first crossings")
    ax1.set_title("Thawed cumulative crossings"); _tag(ax1, "a")

    ax2.legend(handles=[
        Line2D([], [], marker="o", ls="none", color="0.35", label="0–5 s"),
        Line2D([], [], marker="s", ls="none", color="0.35", label="5–10 s"),
        Line2D([], [], marker="^", ls="none", color="0.35", label="10–20 s"),
    ], loc="upper left", ncol=3, frameon=True, framealpha=0.96, edgecolor="none", fontsize=8.4)
    ax2.set_xticks([2, 3], [r"$U_{\mathrm{target}} = 2$", r"$U_{\mathrm{target}} = 3$"])
    ax2.set_xlabel(r"Target velocity, $U_{\mathrm{target}}$ (m s$^{-1}$)")
    ax2.set_ylabel(r"Mean crossing rate (grains s$^{-1}$)")
    ax2.set_title("Interval-mean delivery rates"); _tag(ax2, "b", y=0.82)
    return save_figure(fig, out_dir, "Fig09_thawed_delivery_temporal")


def plot_thaw_depth(thaw_csv: Path | str, coverage_csv: Path | str | None, out_dir: Path) -> list[Path]:
    """Figure 6: maximum thaw depth per year with partial calendar-year windows as open symbols.

    Expected CSV columns: ``site`` (QSH-3#/QSH-4# or QSH-3/QSH-4), ``position``,
    ``year``, ``max_thaw_depth_m``.
    """
    df = pd.read_csv(thaw_csv)
    fig = plt.figure(figsize=(6.8, 2.8), facecolor="white")
    ax1 = fig.add_axes([0.09, 0.19, 0.38, 0.69])
    ax2 = fig.add_axes([0.56, 0.19, 0.38, 0.69])
    cov = pd.read_csv(coverage_csv) if coverage_csv is not None else None

    def full_year(site: str, pos: str, yr: int) -> bool:
        if cov is None:
            return yr != 2020
        r = cov[(cov["site"] == site) & (cov["position"] == pos)].iloc[0]
        vs, ve = pd.Timestamp(r["valid_start"]), pd.Timestamp(r["valid_end"])
        return vs <= pd.Timestamp(f"{yr}-01-01 23:00:00") and ve >= pd.Timestamp(f"{yr}-12-30 00:00:00")

    for ax, site, letter in ((ax1, "QSH-3#", "a"), (ax2, "QSH-4#", "b")):
        site_clean = site.replace("#", "")
        sub_site = df[df["site"].isin((site, site_clean))]
        for pos, col, mk, lab in [("Bank shoulder", C_BLUE, "o", "Bank shoulder"), ("Bank toe", C_RED, "s", "Bank toe"), ("Channel center", "#1B9E77", "^", "Channel centre")]:
            sub = sub_site[sub_site["position"] == pos].sort_values("year")
            if not len(sub):
                continue
            xs, ys = sub["year"].values.astype(int), sub["max_thaw_depth_m"].values
            full = np.array([full_year(site_clean, pos, int(y)) for y in xs], dtype=bool)
            ax.plot(xs, ys, color=col, lw=1.6, zorder=2)
            ax.plot(xs[full], ys[full], ls="none", marker=mk, color=col, markersize=7, label=lab, zorder=4)
            ax.plot(xs[~full], ys[~full], ls="none", marker=mk, markerfacecolor="white", markeredgecolor=col, markeredgewidth=1.6, markersize=7, zorder=4)
        ax.set_title("QSH-3" if site == "QSH-3#" else "QSH-4")
        ax.set_xlabel("Year"); ax.set_xticks([2020, 2021, 2022, 2023, 2024]); _tag(ax, letter)
    ax1.set_ylabel("Maximum thaw depth (m)")
    handles, labels = ax1.get_legend_handles_labels()
    handles.append(Line2D([], [], marker="o", ls="none", markerfacecolor="white", markeredgecolor="0.25", markersize=7, label="Partial-year window"))
    labels.append("Partial-year window")
    ax1.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.11, 1.0), frameon=True, framealpha=0.96, edgecolor="none", fontsize=8.2)
    return save_figure(fig, out_dir, "Fig06_maximum_thaw_depth")


def make_synthetic_demo(demo_dir: Path) -> list[Path]:
    """Generate synthetic (non-project) input tables and run four figure pipelines end-to-end."""
    demo_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(0)
    # 1. Synthetic shear curves
    rows = []
    for g, scale in ((0.0, 0.35), (1.3e7, 0.72), (2.6e7, 1.0)):
        for d in np.linspace(0, 60, 200):
            rows.append({"panel": "stress_displacement", "gamma_J_m3": g, "particle_diameter_mm": 25.0,
                         "displacement_mm": d, "shear_stress_kPa": scale * 370 * (1 - math.exp(-d / 12.0)),
                         "normal_stress_kPa": 200.0, "temporal_sd_kPa": np.nan, "metric": ""})
    for g, slope, c in ((0.0, 0.75, -2.0), (1.3e7, 1.18, 13.0), (2.6e7, 1.52, 58.0)):
        for sn in (85.0, 126.0, 202.0):
            rows.append({"panel": "mohr", "gamma_J_m3": g, "particle_diameter_mm": 25.0, "displacement_mm": np.nan,
                         "shear_stress_kPa": c + slope * sn, "normal_stress_kPa": sn, "temporal_sd_kPa": 8.0, "metric": ""})
    for d_mm, pk in ((25.0, 396.6), (12.5, 390.6), (8.25, 316.7)):
        rows.append({"panel": "particle_size", "gamma_J_m3": np.nan, "particle_diameter_mm": d_mm, "displacement_mm": np.nan,
                     "shear_stress_kPa": pk, "normal_stress_kPa": np.nan, "temporal_sd_kPa": np.nan, "metric": "peak"})
    shear_path = demo_dir / "synthetic_shear.csv"
    pd.DataFrame(rows).to_csv(shear_path, index=False)
    paths = plot_shear_calibration(shear_path, demo_dir)

    # 2. Synthetic crossings
    c_rows = []
    base_map = {("Tf", 1.0): 3, ("Tf", 2.0): 3, ("Tf", 3.0): 5, ("Tm", 1.0): 0, ("Tm", 2.0): 0, ("Tm", 3.0): 2300,
                ("Tt", 1.0): 11, ("Tt", 1.5): 830, ("Tt", 2.0): 3560, ("Tt", 3.0): 9500}
    for (st, u), mu in base_map.items():
        for val in [max(0.0, mu + rng.normal(0, 0.1 * max(mu, 1))) for _ in range(3)]:
            c_rows.append({"thermal_state": st, "U_target_m_s": u, "first_observed_toe_crossings_by_10s": val})
    c_path = demo_dir / "synthetic_crossings.csv"
    pd.DataFrame(c_rows).to_csv(c_path, index=False)
    paths += plot_crossings_matrix(c_path, demo_dir)

    # 3. Synthetic temporal series
    ts10 = np.round(np.arange(0, 10.01, 0.25), 3).tolist()
    ts20 = np.round(np.arange(0, 20.01, 0.25), 3).tolist()
    series = {}
    for s, mult in ((1, 1.1), (2, 0.96), (3, 0.86)):
        series[f"bankSlope_v6_Tt_U20_s{s}"] = {"time_s": ts10, "cumulative_first_crossings": [3500 * mult * (1 - math.exp(-t / 4.5)) for t in ts10]}
        series[f"bankSlope_v6_Tt_U30L_s{s}"] = {"time_s": ts20, "cumulative_first_crossings": [15000 * mult * (1 - math.exp(-t / 6.0)) for t in ts20]}
    rj_path = demo_dir / "synthetic_refined.json"
    rj_path.write_text(json.dumps({"crossing_series": series}), encoding="utf-8")
    paths += plot_temporal_delivery(rj_path, demo_dir)

    # 4. Synthetic thaw depth
    th_rows = []
    for site, vals in (("QSH-3#", {"Bank shoulder": [3.46, 4.13, 4.15, 4.47, 5.08], "Bank toe": [2.05, 2.49, 2.98, 3.70, 5.21]}),
                       ("QSH-4#", {"Bank shoulder": [2.97, 3.11, 3.34, 3.08, 3.12], "Bank toe": [2.20, 2.76, 2.77, 2.79, 2.91]})):
        for pos, arr in vals.items():
            for yr, v in zip(range(2020, 2025), arr):
                th_rows.append({"site": site, "position": pos, "year": yr, "max_thaw_depth_m": v})
    th_path = demo_dir / "synthetic_thaw.csv"
    pd.DataFrame(th_rows).to_csv(th_path, index=False)
    paths += plot_thaw_depth(th_path, None, demo_dir)

    (demo_dir / "DEMO_README.txt").write_text(
        "All input files in this directory are SYNTHETIC demonstration data generated by a fixed random seed.\n"
        "They are for software testing of plotting functions only and contain no project observations.\n",
        encoding="utf-8",
    )
    return paths


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reproduce clean manuscript figures from reduced source CSVs or synthetic demo data.")
    parser.add_argument("--out-dir", type=Path, help="Output directory for rendered figures")
    parser.add_argument("--demo-synthetic", type=Path, help="Generate synthetic inputs and test plotting functions inside this directory")
    parser.add_argument("--shear-csv", type=Path, help="Reduced shear calibration CSV")
    parser.add_argument("--crossings-csv", type=Path, help="Reduced crossings CSV (thermal_state, U_target_m_s, first_observed_toe_crossings_by_10s)")
    parser.add_argument("--refined-json", type=Path, help="Reduced refined rates JSON containing 'crossing_series'")
    parser.add_argument("--thaw-csv", type=Path, help="Annual maximum thaw depth CSV")
    parser.add_argument("--coverage-csv", type=Path, default=None, help="Optional ground-temperature coverage metadata CSV for partial-year flags")
    args = parser.parse_args(argv)

    if args.demo_synthetic:
        out_paths = make_synthetic_demo(args.demo_synthetic)
        print(f"Synthetic demo generated {len(out_paths)} files under {args.demo_synthetic}")
        return 0

    if args.out_dir is None:
        parser.error("--out-dir is required when --demo-synthetic is not specified")
    n_out = 0
    if args.shear_csv:
        n_out += len(plot_shear_calibration(args.shear_csv, args.out_dir))
    if args.crossings_csv:
        n_out += len(plot_crossings_matrix(args.crossings_csv, args.out_dir))
    if args.refined_json:
        n_out += len(plot_temporal_delivery(args.refined_json, args.out_dir))
    if args.thaw_csv:
        n_out += len(plot_thaw_depth(args.thaw_csv, args.coverage_csv, args.out_dir))
    print(f"Saved {n_out} figure files to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
