#!/usr/bin/env python3
"""Rebuild the locally reproducible v6.2 figure package.

Inputs are either original compact products (CSV/NPY/XLSX/OpenFOAM fields) or
read-only reduced extracts generated from the production HPC cases.  Existing
figures are never overwritten; outputs are versioned under
``figures/v62_redraw_2026-08-24``.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
HPC = DATA / "hpc_reduced"
SNAPSHOT = ROOT / "hpc_snapshot_2026-08-24"
OUT = ROOT / "figures" / "v62_redraw_2026-08-24"
OUT.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
SINGLE = 85 * MM
DOUBLE = 174 * MM
CB = {
    "blue": "#0077BB",
    "cyan": "#33BBEE",
    "teal": "#009988",
    "orange": "#EE7733",
    "red": "#CC3311",
    "magenta": "#EE3377",
    "grey": "#BBBBBB",
    "black": "#000000",
}

matplotlib.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "font.size": 8,
        "axes.labelsize": 9,
        "axes.titlesize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 7.5,
        "axes.linewidth": 0.7,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "figure.dpi": 300,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.03,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)

MANIFEST: dict[str, object] = {
    "schema": "cfdem-v62-figure-build/1",
    "output_directory": str(OUT),
    "figures": [],
}


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def json_ready(value):
    if isinstance(value, dict):
        return {str(key): json_ready(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_ready(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, Path):
        return str(value)
    return value


def save_figure(fig, stem: str, sources: list[Path], metrics=None, note: str = ""):
    png = OUT / f"{stem}.png"
    pdf = OUT / f"{stem}.pdf"
    fig.savefig(png)
    fig.savefig(pdf)
    plt.close(fig)
    entry = {
        "stem": stem,
        "png": str(png),
        "pdf": str(pdf),
        "png_sha256": file_sha256(png),
        "pdf_sha256": file_sha256(pdf),
        "sources": [
            {
                "path": str(path),
                "sha256": file_sha256(path),
            }
            for path in sources
        ],
        "metrics": json_ready(metrics or {}),
        "note": note,
    }
    MANIFEST["figures"].append(entry)
    print(f"saved {png.name} / {pdf.name}")


def panel_label(ax, label: str):
    ax.text(
        0.01,
        0.99,
        label,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9,
        fontweight="bold",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.75, "pad": 1.2},
        zorder=10,
    )


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def plot_dsm_sections():
    source = HPC / "uav_dsm_cross_sections_verified.json"
    payload = load_json(source)

    def make_site(site: str, stem: str, main: bool):
        records = payload["sections"][site]["sections"]
        if main:
            records = [item for item in records if item["top_width_change_m"] is not None]
        fig, axes = plt.subplots(2, 2 if main else 3, figsize=(DOUBLE, 92 * MM), sharey=True)
        axes = np.asarray(axes).ravel()
        changes = []
        for index, (ax, record) in enumerate(zip(axes, records)):
            x22 = np.asarray(record["distance_2022_m"], dtype=float)
            z22 = np.asarray(record["elevation_2022_m"], dtype=float)
            x23 = np.asarray(record["distance_2023_m"], dtype=float)
            z23 = np.asarray(record["elevation_2023_aligned_m"], dtype=float)
            order22 = np.argsort(x22)
            order23 = np.argsort(x23)
            ax.plot(x22[order22], z22[order22], color=CB["blue"], lw=1.1, label="2022")
            ax.plot(x23[order23], z23[order23], color=CB["red"], lw=1.1, label="2023 aligned")
            ax.axvline(0, color="0.55", ls=":", lw=0.7)
            ax.grid(axis="both", color="0.88", lw=0.5)
            panel_label(ax, f"({chr(97 + index)})")
            ax.set_title(f"Easting {record['easting_m']:.0f} m", loc="center", fontsize=8.5)
            change = record["top_width_change_m"]
            if change is None:
                ax.text(0.98, 0.08, "width unavailable", transform=ax.transAxes, ha="right", fontsize=7)
            else:
                changes.append(change)
                ax.text(
                    0.98,
                    0.08,
                    f"ΔW = {change:.2f} m",
                    transform=ax.transAxes,
                    ha="right",
                    fontsize=7,
                    color=CB["red"] if change > 0 else CB["blue"],
                )
            ax.set_xlim(-130, 130)
        for ax in axes[len(records) :]:
            ax.axis("off")
        for ax in axes[-(2 if main else 3) :]:
            if ax.axison:
                ax.set_xlabel("Cross-channel distance from 2022 local thalweg (m)")
        for ax in axes[:: (2 if main else 3)]:
            if ax.axison:
                ax.set_ylabel("Elevation (m)")
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="upper center", ncol=2, frameon=False)
        fig.subplots_adjust(top=0.90, hspace=0.27, wspace=0.14)
        alignment = payload["sections"][site]["alignment"]
        save_figure(
            fig,
            stem,
            [source],
            metrics={
                "valid_width_changes_m": changes,
                "mean_width_change_m": float(np.mean(changes)) if changes else None,
                "sample_sd_width_change_m": float(np.std(changes, ddof=1)) if len(changes) > 1 else None,
                "alignment_corner_residual_rmse_m": alignment["corner_residual_rmse_m"],
            },
            note="Thalweg uses a valid-data corridor and np.nanargmin; the former np.argmin/NaN axis bug is removed.",
        )

    make_site("QSH-3", "Fig02_DSM_sections_redraw", main=True)
    make_site("QSH-4", "FigS01_DSM_sections_QSH4", main=False)


def load_cable(path: Path, sheet: str, keyword: str):
    header = pd.read_excel(path, sheet_name=sheet, header=None, nrows=4)
    frame = pd.read_excel(path, sheet_name=sheet, header=None, skiprows=3)
    dates = pd.to_datetime(frame[0], errors="coerce")
    groups = header.iloc[0].ffill()
    depths = header.iloc[2]
    for column in range(1, header.shape[1]):
        if keyword not in str(groups[column]):
            continue
        columns = [idx for idx in range(1, header.shape[1]) if str(groups[idx]) == str(groups[column])]
        pairs = []
        for idx in columns:
            try:
                depth = float(depths[idx])
            except (TypeError, ValueError):
                continue
            if np.isfinite(depth):
                pairs.append((idx, depth))
        indices = [idx for idx, _ in pairs]
        depth_values = np.asarray([depth for _, depth in pairs], dtype=float)
        matrix = frame[indices].apply(pd.to_numeric, errors="coerce")
        matrix.index = dates
        matrix = matrix[matrix.index.notna()].sort_index()
        order = np.argsort(depth_values)
        return depth_values[order], matrix.iloc[:, order]
    return None, None


def plot_ground_temperature():
    source3 = HPC / "ground_temperature" / "QSH-3_ground_temperature_daily.xlsx"
    source4 = HPC / "ground_temperature" / "QSH-4_ground_temperature_daily.xlsx"

    def make(path: Path, sheet: str, site: str, stem: str):
        panels = [("三号电缆", "Bank shoulder"), ("四号电缆", "Bank toe"), ("五号电缆", "Channel center")]
        fig, axes = plt.subplots(3, 1, figsize=(DOUBLE, 116 * MM), sharex=True)
        mesh = None
        coverage = {}
        for index, (ax, (keyword, label)) in enumerate(zip(axes, panels)):
            depth, matrix = load_cable(path, sheet, keyword)
            if depth is None:
                ax.text(0.5, 0.5, "No valid data", transform=ax.transAxes, ha="center")
                continue
            matrix = matrix[(matrix.index >= "2020-01-01") & (matrix.index <= "2024-12-31")]
            if site == "QSH-3" and label == "Channel center":
                matrix = matrix[matrix.index <= "2024-09-30"]
            values = matrix.T.to_numpy(dtype=float)
            mesh = ax.pcolormesh(matrix.index, depth, values, cmap="RdBu_r", vmin=-8, vmax=12, shading="auto")
            if np.nanmin(values) <= 0 <= np.nanmax(values):
                ax.contour(matrix.index, depth, values, levels=[0], colors="black", linewidths=0.8)
            ax.set_ylim(8, 0)
            ax.set_ylabel("Depth (m)")
            ax.set_title(label, loc="left")
            panel_label(ax, f"({chr(97 + index)})")
            coverage[label] = {
                "start": matrix.index.min().date().isoformat(),
                "end": matrix.index.max().date().isoformat(),
                "depth_count": int(len(depth)),
            }
        axes[-1].set_xlabel("Date")
        axes[-1].xaxis.set_major_locator(mdates.YearLocator())
        axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        if mesh is not None:
            # Reserve a dedicated strip so the colour bar cannot cover the
            # three time-depth panels or their tick labels.
            cax = fig.add_axes([0.895, 0.16, 0.018, 0.72])
            colorbar = fig.colorbar(mesh, cax=cax)
            colorbar.set_label("Ground temperature (°C)")
        fig.subplots_adjust(left=0.10, right=0.86, bottom=0.10, top=0.96, hspace=0.24)
        save_figure(
            fig,
            stem,
            [path],
            metrics={"site": site, "coverage": coverage},
            note="Black contour is 0 °C. Analysis is restricted to 2020-2024; known failed/partial records are excluded.",
        )

    make(source3, "日均值", "QSH-3", "Fig03_ground_temperature_QSH3")
    make(source4, "日平均值", "QSH-4", "FigS02_ground_temperature_QSH4")


def plot_thaw_depth():
    source = DATA / "max_thaw_depth_summary.csv"
    frame = pd.read_csv(source)
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 63 * MM), sharey=True)
    specifications = {
        "QSH-3#": [
            ("三号电缆", "Bank shoulder", "o", CB["blue"]),
            ("四号电缆", "Bank toe", "s", CB["red"]),
            ("五号电缆", "Channel center", "^", CB["teal"]),
        ],
        "QSH-4#": [
            ("三号电缆", "Bank shoulder", "o", CB["blue"]),
            ("四号电缆", "Bank toe", "s", CB["red"]),
        ],
    }
    metrics = {}
    for panel_index, (ax, site) in enumerate(zip(axes, ("QSH-3#", "QSH-4#"))):
        metrics[site] = {}
        for cable, label, marker, color in specifications[site]:
            subset = frame[(frame.site == site) & (frame.cable == cable) & (frame.year <= 2024)].copy()
            if label == "Channel center":
                subset = subset[subset.year <= 2023]
            ax.plot(subset.year, subset.max_thaw_depth_m, marker=marker, color=color, lw=1.3, ms=4.5, label=label)
            metrics[site][label] = dict(zip(subset.year.astype(int), subset.max_thaw_depth_m.astype(float)))
        ax.set_title(f"Section {site.replace('QSH-', '').replace('#', '')}", loc="left")
        panel_label(ax, f"({chr(97 + panel_index)})")
        ax.set_xlabel("Year")
        ax.set_xticks(np.arange(2020, 2025))
        ax.grid(axis="y", color="0.88", lw=0.5)
        ax.legend(loc="upper left")
    axes[0].set_ylabel("Maximum seasonal thaw depth (m)")
    axes[0].set_ylim(1.5, 5.6)
    fig.tight_layout()
    save_figure(
        fig,
        "Fig04_thaw_depth_redraw",
        [source],
        metrics=metrics,
        note="2025 is excluded because the source table contains incomplete/invalid sensor values; QSH-3 center is truncated before the documented failure.",
    )


def read_vector_field(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;", text, re.S)
    if not match:
        raise ValueError(f"Cannot parse vector field {path}")
    rows = re.findall(r"\(([^)]+)\)", match.group(2))
    return np.asarray([row.split() for row in rows], dtype=float)


def read_scalar_field(path: Path):
    text = path.read_text(encoding="utf-8", errors="replace")
    match = re.search(r"internalField\s+nonuniform\s+List<\w+>\s+(\d+)\s*\((.*?)\)\s*;", text, re.S)
    if not match:
        raise ValueError(f"Cannot parse scalar field {path}")
    return np.fromstring(match.group(2), sep=" ")


def plot_flow_field():
    directory = HPC / "flowfield_Tt_U20_s1_t10"
    source_u = directory / "U"
    source_vf = directory / "voidfraction"
    velocity = read_vector_field(source_u)
    void_fraction = read_scalar_field(source_vf)
    nx, ny, nz = 40, 40, 13
    ux = velocity.reshape(nz, ny, nx, 3)[:, :, :, 0].mean(axis=2)
    vf = void_fraction.reshape(nz, ny, nx).mean(axis=2)
    y = (np.arange(ny) + 0.5) * 3.0 / ny
    z = (np.arange(nz) + 0.5) * 1.0 / nz
    clear = vf > 0.95
    clear_mean = float(np.mean(ux[clear]))

    fig, ax = plt.subplots(figsize=(DOUBLE * 0.72, 72 * MM))
    mesh = ax.pcolormesh(y, z, ux, cmap="viridis", vmin=0, vmax=2.6, shading="auto")
    ax.contourf(y, z, vf, levels=[0, 0.90], colors=["0.82"], alpha=0.75)
    ax.contour(y, z, vf, levels=[0.90], colors="black", linewidths=1.0)
    contours = ax.contour(y, z, ux, levels=[0.5, 1.0, 1.5, 2.0, 2.5], colors="white", linewidths=0.6)
    ax.clabel(contours, fmt="%.1f", fontsize=7)
    ax.set_xlabel("Bank-normal coordinate, y (m)")
    ax.set_ylabel("Elevation, z (m)")
    ax.text(
        0.02,
        0.97,
        "Forcing target: domain-average U = 2 m/s\nContours show local streamwise $U_x$",
        transform=ax.transAxes,
        va="top",
        fontsize=7.5,
        bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"},
    )
    colorbar = fig.colorbar(mesh, ax=ax, pad=0.02)
    colorbar.set_label("Streamwise velocity, $U_x$ (m/s)")
    fig.tight_layout()
    save_figure(
        fig,
        "Fig05b_flowfield_redraw",
        [source_u, source_vf],
        metrics={"max_Ux_m_s": float(np.max(ux)), "clear_water_mean_Ux_m_s": clear_mean},
        note="The label distinguishes the domain-mean forcing target from the local clear-water velocity field.",
    )


def load_shear(folder: str, gamma: str, normal_force: str = "20800"):
    path = HPC / folder / f"shear_result_v6_{gamma}_0.07_{normal_force}.txt"
    array = np.loadtxt(path)
    time, shear, normal = array[:, 0], array[:, 1] / 1e3, array[:, 2] / 1e3
    start = time[-1] - 3.0
    displacement = 0.02 * (time - start) * 1000
    return path, displacement, shear, normal


def plot_shear_calibration():
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 63 * MM))
    gamma_specs = [
        ("0.0", CB["grey"], "γ = 0"),
        ("1.3e7", CB["orange"], r"$\gamma = 1.3\times10^7$"),
        ("2.6e7", CB["blue"], r"$\gamma = 2.6\times10^7$ J m$^{-3}$"),
    ]
    sources = []
    metrics = {"mohr_fits": {}, "particle_size": {}}

    ax = axes[0]
    for gamma, color, label in gamma_specs:
        path, displacement, shear, _ = load_shear("shearbox_v6", gamma)
        sources.append(path)
        ax.plot(displacement, shear, color=color, lw=1.1, label=label)
    ax.axhline(373, color=CB["red"], ls="--", lw=1.0, label="Laboratory mean")
    ax.set_xlabel("Shear displacement (mm)")
    ax.set_ylabel("Shear stress, τ (kPa)")
    ax.set_title("Stress–displacement curves", loc="center")
    panel_label(ax, "(a)")
    ax.legend(loc="lower right", fontsize=6.8)
    ax.grid(axis="y", color="0.90", lw=0.5)

    ax = axes[1]
    for gamma, color, label in gamma_specs:
        points = []
        for normal_force in ("5200", "10400", "20800"):
            path, displacement, shear, normal = load_shear("shearbox_v6", gamma, normal_force)
            sources.append(path)
            late = (displacement > 30) & (displacement < 50)
            points.append((float(np.mean(normal[late])), float(np.mean(shear[late])), float(np.std(shear[late], ddof=1))))
        points_array = np.asarray(points)
        fit = np.polyfit(points_array[:, 0], points_array[:, 1], 1)
        metrics["mohr_fits"][gamma] = {"slope": fit[0], "intercept_kPa": fit[1], "points": points}
        line_x = np.linspace(0, 225, 50)
        ax.errorbar(
            points_array[:, 0],
            points_array[:, 1],
            yerr=points_array[:, 2],
            fmt="o",
            ms=4,
            capsize=2,
            color=color,
            label=label,
        )
        ax.plot(line_x, np.polyval(fit, line_x), color=color, lw=1.0)
        ax.text(120, np.polyval(fit, 120) + 7, f"slope = {fit[0]:.2f}", color=color, fontsize=6.8)
    ax.plot(200, 373, marker="*", color=CB["red"], ms=9, label="Laboratory anchor")
    ax.set_xlabel(r"Measured normal stress, $\sigma_n$ (kPa)")
    ax.set_ylabel("Late-window shear stress, τ (kPa)")
    ax.set_xlim(0, 230)
    ax.set_ylim(0, 430)
    ax.set_title("Mohr envelopes", loc="center")
    panel_label(ax, "(b)")
    ax.grid(axis="both", color="0.90", lw=0.5)
    ax.legend(
        loc="lower right",
        fontsize=5.5,
        labelspacing=0.22,
        handlelength=1.35,
        handletextpad=0.35,
        borderpad=0.30,
    )

    ax = axes[2]
    sizes = [("shearbox_v6", "25"), ("shearbox_v6_d12", "12.5"), ("shearbox_v6_d08", "8.25")]
    peaks, late_values = [], []
    for folder, label in sizes:
        path, displacement, shear, _ = load_shear(folder, "2.6e7")
        sources.append(path)
        late = (displacement > 30) & (displacement < 50)
        peaks.append(float(np.max(shear)))
        late_values.append(float(np.mean(shear[late])))
        metrics["particle_size"][label] = {"peak_kPa": peaks[-1], "late_window_kPa": late_values[-1]}
    x = np.arange(len(sizes))
    ax.bar(x - 0.18, peaks, 0.36, color=CB["blue"], label="Peak")
    ax.bar(x + 0.18, late_values, 0.36, color=CB["cyan"], hatch="//", edgecolor="black", lw=0.5, label="30–50 mm mean")
    ax.axhline(373, color=CB["red"], ls="--", lw=1.0)
    ax.set_xticks(x, [f"{label} mm" for _, label in sizes])
    ax.set_xlabel("Particle diameter")
    ax.set_ylabel("Shear stress, τ (kPa)")
    ax.set_ylim(0, 450)
    ax.set_title("Particle-size sensitivity", loc="center")
    panel_label(ax, "(c)")
    ax.legend(loc="upper right", fontsize=6.8)
    ax.grid(axis="y", color="0.90", lw=0.5)
    ax.annotate(
        "8.25 mm curve not saturated\n(value is a lower bound)",
        xy=(2.05, late_values[2]),
        xytext=(0.85, 205),
        fontsize=6.8,
        arrowprops={"arrowstyle": "->", "lw": 0.7},
    )
    fig.tight_layout()
    save_figure(
        fig,
        "Fig06_shear_calibration_redraw",
        sorted(set(sources)),
        metrics=metrics,
        note="Panel (c) is labelled sensitivity rather than convergence because the 8.25 mm cohesive curve had not plateaued.",
    )


def gamma_samples_from_script(path: Path):
    tree = ast.parse(path.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(target, ast.Name) and target.id == "samples" for target in node.targets):
            return ast.literal_eval(node.value)
    raise ValueError("samples assignment not found")


def plot_gamma_temperature():
    source_curve = DATA / "gamma_T_model.csv"
    source_script = SNAPSHOT / "scripts" / "build_gamma_T.py"
    curve = pd.read_csv(source_curve)
    samples = gamma_samples_from_script(source_script)
    temperature_measured = np.array([-10, -5, -1, -0.5, -0.1, 0.5], dtype=float)
    gamma_star = 2.6e7
    linear = curve.gamma_J_per_m3.to_numpy(dtype=float)
    temperature = curve.T_degC.to_numpy(dtype=float)
    ratio = np.clip(linear / gamma_star, 0, None)
    power = gamma_star * ratio**1.91
    gamma_linear_critical = float(np.interp(-0.3, temperature, linear))
    gamma_power_critical = float(np.interp(-0.3, temperature, power))

    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 62 * MM))
    ax = axes[0]
    for (name, values), color, marker in zip(samples.items(), [CB["blue"], CB["orange"], CB["teal"], CB["red"]], ["o", "s", "^", "D"]):
        ax.plot(temperature_measured, values, marker=marker, color=color, lw=1.0, ms=3.8, label=name)
    ax.axvspan(-1, 0, color=CB["orange"], alpha=0.10)
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("Unfrozen-water content (vol%)")
    ax.set_title("Measured unfrozen water", loc="left")
    panel_label(ax, "(a)")
    ax.legend(fontsize=6.4)
    ax.grid(axis="both", color="0.90", lw=0.5)

    ax = axes[1]
    ax.plot(temperature, linear / 1e7, color=CB["blue"], lw=1.5)
    ax.scatter([-1, -0.3], [2.6, gamma_linear_critical / 1e7], color=[CB["blue"], CB["orange"]], s=28, zorder=3)
    ax.axvline(0, color="0.5", ls=":", lw=0.8)
    ax.annotate("Shear anchor", xy=(-1, 2.6), xytext=(-2.6, 3.2), fontsize=6.8, arrowprops={"arrowstyle": "->", "lw": 0.7})
    ax.annotate("Nominal critical state", xy=(-0.3, gamma_linear_critical / 1e7), xytext=(-1.45, 0.65), fontsize=6.8, arrowprops={"arrowstyle": "->", "lw": 0.7})
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel(r"Cohesion parameter, $\gamma$ ($\times10^7$ J m$^{-3}$)")
    ax.set_title(r"Adopted $\gamma(T)$", loc="center")
    panel_label(ax, "(b)")
    ax.grid(axis="both", color="0.90", lw=0.5)

    ax = axes[2]
    focus = (temperature >= -1.2) & (temperature <= 0.05)
    ax.plot(temperature[focus], linear[focus] / 1e7, color=CB["blue"], lw=1.4, label="Linear scaling")
    ax.plot(temperature[focus], power[focus] / 1e7, color=CB["red"], lw=1.4, ls="--", label="Power scaling, exponent 1.91")
    ax.axvspan(-0.8, 0.0, color=CB["orange"], alpha=0.10)
    ax.scatter([-0.3, -0.3], [gamma_linear_critical / 1e7, gamma_power_critical / 1e7], color=[CB["blue"], CB["red"]], s=22)
    ax.set_xlim(-1.2, 0.05)
    ax.set_ylim(0, 3.1)
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel(r"Cohesion parameter, $\gamma$ ($\times10^7$ J m$^{-3}$)")
    ax.set_title("Scaling sensitivity", loc="center")
    panel_label(ax, "(c)")
    ax.legend(fontsize=5.7, loc="upper right", labelspacing=0.25, handlelength=1.5)
    ax.text(
        0.97,
        0.72,
        "−0.3 ± 0.5 °C\nparameter range",
        transform=ax.transAxes,
        ha="right",
        fontsize=5.9,
        color=CB["orange"],
    )
    ax.text(0.03, 0.05, "Parameterization only;\nno erosion response simulated", transform=ax.transAxes, fontsize=6.5)
    ax.grid(axis="both", color="0.90", lw=0.5)
    fig.tight_layout()
    save_figure(
        fig,
        "Fig07_gamma_temperature_redraw",
        [source_curve, source_script],
        metrics={
            "gamma_linear_at_minus_0p3": gamma_linear_critical,
            "gamma_power_1p91_at_minus_0p3": gamma_power_critical,
            "relative_change": gamma_power_critical / gamma_linear_critical - 1,
        },
        note="Panel (c) exposes constitutive uncertainty and does not substitute for a targeted CFD-DEM sensitivity run.",
    )


def plot_laboratory_evidence_audit():
    source_unfrozen = HPC / "laboratory_unfrozen_water_table5.csv"
    source_shear = HPC / "laboratory_direct_shear_table9.csv"
    source_audit = HPC / "test_report_table_audit.json"
    source_docx = HPC / "勘察" / "可可西里地区水患应急工程测试报告-最终-mu.docx"
    unfrozen = pd.read_csv(source_unfrozen)
    shear = pd.read_csv(source_shear)
    audit = load_json(source_audit)
    selected = set(audit["unfrozen_water"]["selected_for_current_gamma_model"])
    per_sample_gamma = audit["unfrozen_water"]["per_sample_gamma_minus_0p3_J_m3"]

    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 68 * MM))

    ax = axes[0]
    selected_label_used = False
    other_label_used = False
    for sample, group in unfrozen.groupby("sample_id", sort=False):
        is_selected = sample in selected
        label = None
        if is_selected and not selected_label_used:
            label = "Four curves used in current γ(T)"
            selected_label_used = True
        elif not is_selected and not other_label_used:
            label = "Other curves in Table 5"
            other_label_used = True
        ax.plot(
            group.T_degC,
            group.unfrozen_water_vol_pct,
            marker="o" if is_selected else None,
            ms=2.7,
            lw=1.1 if is_selected else 0.75,
            color=CB["blue"] if is_selected else "0.68",
            alpha=0.82 if is_selected else 0.65,
            label=label,
        )
    ax.axvspan(-0.8, 0.0, color=CB["orange"], alpha=0.08)
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("Unfrozen-water content (vol%)")
    ax.set_title("All tabulated water curves", loc="center")
    panel_label(ax, "(a)")
    ax.legend(fontsize=5.7, loc="upper left")
    ax.grid(axis="both", color="0.90", lw=0.5)

    ax = axes[1]
    sample_ids = list(per_sample_gamma)
    gamma_values = np.asarray([per_sample_gamma[sample] for sample in sample_ids], dtype=float) / 1e7
    colors = [CB["blue"] if sample in selected else "0.62" for sample in sample_ids]
    ax.scatter(np.arange(len(sample_ids)), gamma_values, color=colors, edgecolor="black", linewidth=0.35, s=28, zorder=3)
    selected_mean = audit["unfrozen_water"]["gamma_minus_0p3_selected_mean_J_m3"] / 1e7
    all_mean = audit["unfrozen_water"]["gamma_minus_0p3_all_mean_J_m3"] / 1e7
    ax.axhline(selected_mean, color=CB["blue"], lw=1.2, label=f"Four-curve mean = {selected_mean:.2f}")
    ax.axhline(all_mean, color="black", lw=1.0, ls="--", label=f"All-curve mean = {all_mean:.2f}")
    ax.set_xticks(np.arange(len(sample_ids)), sample_ids, rotation=55, ha="right", fontsize=6.0)
    ax.set_ylabel(r"Implied $\gamma(-0.3\,^{\circ}\mathrm{C})$ ($\times10^7$ J m$^{-3}$)")
    ax.set_title("Sample-selection sensitivity", loc="center")
    panel_label(ax, "(b)")
    ax.legend(fontsize=5.7, loc="upper left")
    ax.grid(axis="y", color="0.90", lw=0.5)

    ax = axes[2]
    lab_values = shear.shear_strength_kPa.to_numpy(dtype=float)
    jitter = np.linspace(-0.16, 0.16, len(lab_values))
    ax.scatter(jitter, lab_values, color="0.70", edgecolor="black", linewidth=0.3, s=18, alpha=0.85)
    lab_mean = float(np.mean(lab_values))
    lab_sd = float(np.std(lab_values, ddof=1))
    ax.errorbar(0, lab_mean, yerr=lab_sd, fmt="D", color=CB["red"], capsize=3, ms=5, label="Table mean ± sample SD")
    dem_mean = 365.3780748916644
    dem_window_sd = 13.600841269824341
    ax.errorbar(1, dem_mean, yerr=dem_window_sd, fmt="o", color=CB["blue"], capsize=3, ms=6, label="DEM 30–50 mm mean ± temporal SD")
    ax.set_xticks([0, 1], ["Laboratory table", "DEM late window"])
    ax.set_xlim(-0.45, 1.45)
    ax.set_ylim(0, 950)
    ax.set_ylabel("Shear strength/stress (kPa)")
    ax.set_title("Calibration-anchor variability", loc="center")
    panel_label(ax, "(c)")
    ax.text(
        0.98,
        0.97,
        "Report text: n = 25\nTable 9: 26 entries\nZK5Y-2 is duplicated",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=5.9,
        bbox={"facecolor": "white", "edgecolor": "0.8", "alpha": 0.86, "pad": 2},
    )
    ax.legend(fontsize=5.4, loc="lower right")
    ax.grid(axis="y", color="0.90", lw=0.5)

    fig.tight_layout()
    save_figure(
        fig,
        "FigS06_laboratory_evidence_audit",
        [source_docx, source_unfrozen, source_shear, source_audit],
        metrics={
            "unfrozen_water_audit": audit["unfrozen_water"],
            "direct_shear_audit": audit["direct_shear"],
            "dem_late_window_mean_kPa": dem_mean,
            "dem_late_window_temporal_sd_kPa": dem_window_sd,
        },
        note="Hold from submission until the Table 9 n=25 versus 26-entry discrepancy and the rationale for selecting four of ten unfrozen-water curves are resolved.",
    )


def morphology_sources():
    source = HPC / "v62_reduced_extract.json"
    return source, load_json(source)["morphology"]


MORPH_CASES = [
    ("bankSlope_v6_Tf_U20_s1", "Frozen, U = 2 m/s"),
    ("bankSlope_v6_Tm_U20_s1", "Critical, U = 2 m/s"),
    ("bankSlope_v6_Tm_U30_s1", "Critical, U = 3 m/s"),
    ("bankSlope_v6_Tt_U20_s1", "Thawed, U = 2 m/s"),
    ("bankSlope_v6_Tt_U30_s1", "Thawed, U = 3 m/s"),
]


def array_with_nan(values):
    return np.asarray([[np.nan if item is None else item for item in row] for row in values], dtype=float)


def plot_morphology_profiles():
    source, morphology = morphology_sources()
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 102 * MM), sharex=True, sharey=True)
    axes = axes.ravel()
    metrics = {}
    for index, (case, label) in enumerate(MORPH_CASES):
        ax = axes[index]
        record = morphology[case]
        y0 = np.asarray(record["initial_profile"]["y_m"], dtype=float)
        z0 = np.asarray([np.nan if value is None else value for value in record["initial_profile"]["surface_z95_m"]])
        y1 = np.asarray(record["final_profile"]["y_m"], dtype=float)
        z1 = np.asarray([np.nan if value is None else value for value in record["final_profile"]["surface_z95_m"]])
        ax.plot(y0, z0, color=CB["black"], lw=1.2, label="Initial")
        ax.plot(y1, z1, color=CB["red"], lw=1.2, label="10 s")
        ax.fill_between(y0, z0, z1, where=np.isfinite(z0) & np.isfinite(z1), color=CB["red"], alpha=0.12)
        ax.axvline(0.6, color="0.5", ls=":", lw=0.7)
        ax.set_title(label, loc="center", fontsize=8.2)
        panel_label(ax, f"({chr(97 + index)})")
        ax.grid(axis="both", color="0.90", lw=0.5)
        metrics[case] = {"duration_s": record["duration_s"]}
    axes[5].axis("off")
    handles, labels = axes[0].get_legend_handles_labels()
    axes[5].legend(handles, labels, loc="upper left", frameon=False)
    axes[5].text(0.02, 0.62, "Profiles are illustrative\nseed-1 morphology.\nRegime statistics use n = 3.", transform=axes[5].transAxes, fontsize=8)
    for ax in axes[3:5]:
        ax.set_xlabel("Bank-normal coordinate, y (m)")
    for ax in axes[[0, 3]]:
        ax.set_ylabel("Surface elevation, z (m)")
    fig.tight_layout()
    save_figure(
        fig,
        "Fig08_bank_profiles_redraw",
        [source],
        metrics=metrics,
        note="Surface is the 95th-percentile particle elevation in 0.1 m bins; morphology panels show seed 1 only.",
    )


def plot_displacement_grids():
    source, morphology = morphology_sources()
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 101 * MM), sharex=True, sharey=True)
    axes = axes.ravel()
    mesh = None
    metrics = {}
    for index, (case, label) in enumerate(MORPH_CASES):
        ax = axes[index]
        grid = morphology[case]["displacement_grid"]
        y_edges = np.asarray(grid["y_edges_m"], dtype=float)
        z_edges = np.asarray(grid["z_edges_m"], dtype=float)
        p95 = array_with_nan(grid["p95_displacement_m"])
        masked = np.ma.masked_invalid(np.maximum(p95, 1e-5))
        mesh = ax.pcolormesh(y_edges, z_edges, masked, cmap="viridis", norm=LogNorm(vmin=1e-4, vmax=1.0), shading="auto")
        ax.axvline(0.6, color="white", ls=":", lw=0.8)
        ax.set_title(label, fontsize=8.2)
        panel_label(ax, f"({chr(97 + index)})")
        metrics[case] = {
            "max_binned_p95_displacement_m": float(np.nanmax(p95)),
            "median_binned_p95_displacement_m": float(np.nanmedian(p95)),
        }
    axes[5].axis("off")
    axes[5].text(0.02, 0.82, "Binned 95th percentile\nof particle displacement\n(seed 1, initial positions)", transform=axes[5].transAxes, fontsize=8)
    for ax in axes[3:5]:
        ax.set_xlabel("Initial bank-normal y (m)")
    for ax in axes[[0, 3]]:
        ax.set_ylabel("Initial elevation z (m)")
    if mesh is not None:
        cax = axes[5].inset_axes([0.05, 0.19, 0.90, 0.11])
        colorbar = fig.colorbar(mesh, cax=cax, orientation="horizontal")
        colorbar.set_label("95th-percentile displacement (m)")
    fig.subplots_adjust(left=0.09, right=0.99, bottom=0.10, top=0.95, hspace=0.27, wspace=0.15)
    save_figure(
        fig,
        "Fig09_displacement_grid_redraw",
        [source],
        metrics=metrics,
        note="The reduced binned field replaces dense rasterized particle scatter while preserving the displacement contrast.",
    )


def load_matrix():
    source = DATA / "v6_matrix.npy"
    return source, np.load(source, allow_pickle=True).item()


def plot_regime_map():
    source, results = load_matrix()
    states = ["Tf", "Tm", "Tt"]
    state_labels = ["Frozen\n−1 °C", "Critical\n−0.3 °C", "Thawed\n≥0 °C"]
    velocities = ["U10", "U20", "U30"]
    velocity_values = {"U10": 1.0, "U15": 1.5, "U20": 2.0, "U30": 3.0}
    seeds = ("s1", "s2", "s3")
    means = np.zeros((3, 3))
    sample_sd = np.zeros((3, 3))
    raw = {}
    for row, state in enumerate(states):
        for column, velocity in enumerate(velocities):
            values = np.asarray([results[(state, velocity, seed)]["cross"] for seed in seeds], dtype=float)
            raw[(state, velocity)] = values
            means[row, column] = np.mean(values)
            sample_sd[row, column] = np.std(values, ddof=1)

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(DOUBLE, 69 * MM), gridspec_kw={"width_ratios": [1.18, 1]})
    log_values = np.log10(means + 1)
    image = ax.imshow(log_values, cmap="cividis", aspect="auto", vmin=0, vmax=np.log10(np.max(means) + 1))
    for row, state in enumerate(states):
        for column, velocity in enumerate(velocities):
            values = raw[(state, velocity)]
            line1 = "0" if np.all(values == 0) else f"{means[row, column]:.1f} ± {sample_sd[row, column]:.1f}"
            color = "white" if log_values[row, column] > 2.3 else "black"
            ax.text(column, row, line1, ha="center", va="center", fontsize=7.0, color=color)
    ax.set_xticks(range(3), ["1", "2", "3"])
    ax.set_yticks(range(3), state_labels)
    ax.set_xlabel("Mean-flow forcing target, U (m/s)")
    ax.set_title("First-crossing count in 10 s", loc="center")
    panel_label(ax, "(a)")
    colorbar = fig.colorbar(image, ax=ax, pad=0.02)
    ticks = np.array([0, 1, 10, 100, 1000, 10000])
    colorbar.set_ticks(np.log10(ticks + 1), labels=[str(value) for value in ticks])
    colorbar.set_label(r"First-crossing grains, $N_{10}$")

    state_specs = {
        "Tf": (CB["blue"], "o", "Frozen"),
        "Tm": (CB["orange"], "s", "Critical"),
        "Tt": (CB["red"], "^", "Thawed"),
    }
    offsets = np.array([-0.035, 0.0, 0.035])
    frozen_noise_max = max(results[("Tf", velocity, seed)]["cross"] for velocity in velocities for seed in seeds)
    for state, (color, marker, label) in state_specs.items():
        available = [velocity for velocity in ("U10", "U15", "U20", "U30") if all((state, velocity, seed) in results for seed in seeds)]
        x_mean, y_mean = [], []
        for velocity in available:
            values = np.asarray([results[(state, velocity, seed)]["cross"] for seed in seeds], dtype=float)
            x = velocity_values[velocity]
            transformed = np.log10(values + 1)
            ax2.scatter(x + offsets, transformed, color=color, marker=marker, s=24, edgecolor="black", linewidth=0.35, zorder=3)
            x_mean.append(x)
            y_mean.append(np.log10(np.mean(values) + 1))
        ax2.plot(x_mean, y_mean, color=color, lw=1.1, label=label)
        ax2.text(
            x_mean[-1] + 0.045,
            y_mean[-1],
            label,
            color=color,
            fontsize=6.5,
            va="center",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.72, "pad": 0.4},
        )
    ax2.axhspan(0, np.log10(frozen_noise_max + 1), color="0.75", alpha=0.25)
    ax2.text(1.02, np.log10(frozen_noise_max + 1) * 0.55, f"Frozen-state envelope\n0–{int(frozen_noise_max)} grains", fontsize=6.7)
    tick_counts = np.array([0, 1, 10, 100, 1000, 10000])
    ax2.set_yticks(np.log10(tick_counts + 1), [str(value) for value in tick_counts])
    ax2.set_xlim(0.86, 3.38)
    ax2.set_xlabel("Mean-flow forcing target, U (m/s)")
    ax2.set_ylabel(r"First-crossing grains, $N_{10}$")
    ax2.set_title("Seed-resolved response", loc="center")
    panel_label(ax2, "(b)")
    ax2.grid(axis="y", color="0.90", lw=0.5)
    fig.tight_layout()
    save_figure(
        fig,
        "Fig10_regime_map_redraw",
        [source],
        metrics={
            "means": means,
            "sample_sd": sample_sd,
            "frozen_noise_max_grains": frozen_noise_max,
            "sd_definition": "sample SD, ddof=1",
        },
        note="Raw seeds are shown. U=1 m/s thawed values overlap the frozen numerical envelope, so onset is bracketed rather than asserted at U=1.",
    )


def merged_crossing_series():
    base_path = HPC / "v62_reduced_extract.json"
    refined_path = HPC / "v62_refined_rates.json"
    base = load_json(base_path)["crossing_series"]
    base.update(load_json(refined_path)["crossing_series"])
    return [base_path, refined_path], base


def plot_capacity_scenario():
    sources, series = merged_crossing_series()
    particle_volume = 4 / 3 * np.pi * 0.0125**3
    cases = [f"bankSlope_v6_Tt_U20_s{seed}" for seed in (1, 2, 3)]
    grain_rates = np.asarray([series[case]["interval_5_10_s"]["mean_rate_grains_s"] for case in cases])
    q = grain_rates * particle_volume
    q_mean = float(np.mean(q))
    q_sd = float(np.std(q, ddof=1))
    q_min, q_max = float(np.min(q)), float(np.max(q))
    t_critical = 4.302652729911275
    q_ci_low = max(1e-12, q_mean - t_critical * q_sd / math.sqrt(len(q)))
    q_ci_high = q_mean + t_critical * q_sd / math.sqrt(len(q))
    bank_heights = (4.7, 6.0)
    per_bank_target = (1.3, 5.2)
    observed_total = (2.54, 2.86)
    seed_window = (
        per_bank_target[0] * bank_heights[0] / (q_max * 3600),
        per_bank_target[1] * bank_heights[1] / (q_min * 3600),
    )
    ci_window = (
        per_bank_target[0] * bank_heights[0] / (q_ci_high * 3600),
        per_bank_target[1] * bank_heights[1] / (q_ci_low * 3600),
    )

    hours = np.linspace(0, 7, 200)
    fig, ax = plt.subplots(figsize=(DOUBLE * 0.72, 88 * MM))
    lower = q_min * hours * 3600 / bank_heights[1]
    upper = q_max * hours * 3600 / bank_heights[0]
    ax.fill_between(hours, lower, upper, color=CB["blue"], alpha=0.15, label="Seed × height envelope")
    for height, color, linestyle in [(4.7, CB["blue"], "-"), (6.0, CB["grey"], "--")]:
        retreat = q_mean * hours * 3600 / height
        ax.plot(hours, retreat, color=color, ls=linestyle, lw=1.5, label=f"Mean q, H = {height:g} m")
    ax.axhspan(*per_bank_target, color=CB["red"], alpha=0.07, label="Per-bank registration range")
    ax.axhspan(*observed_total, color=CB["red"], alpha=0.17, label="Observed total-width change")
    ax.axvspan(*ci_window, color="0.65", alpha=0.10)
    ax.axvspan(*seed_window, color="0.35", alpha=0.10)
    ax.axvline(seed_window[0], color="0.35", ls=":", lw=0.8)
    ax.axvline(seed_window[1], color="0.35", ls=":", lw=0.8)
    ax.text(
        np.mean(seed_window),
        10.7,
        f"Seed-range closure\n{seed_window[0]:.1f}–{seed_window[1]:.1f} h/yr",
        ha="center",
        fontsize=7.2,
    )
    ax.text(
        min(6.6, ci_window[1]),
        11.65,
        f"Mean-q t95 span\n{ci_window[0]:.1f}–{ci_window[1]:.1f} h/yr (n = 3)",
        ha="right",
        va="top",
        fontsize=6.4,
        color="0.35",
    )
    ax.text(
        0.98,
        0.04,
        "Capacity scenario only; not an annual forecast",
        transform=ax.transAxes,
        ha="right",
        fontsize=7.2,
        fontstyle="italic",
    )
    ax.set_xlim(0, 7)
    ax.set_ylim(0, 12.5)
    ax.set_xlabel("Erosion-active flow duration (h/yr)")
    ax.set_ylabel("Equivalent one-bank retreat (m/yr)")
    ax.grid(axis="both", color="0.90", lw=0.5)
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.015),
        ncol=2,
        fontsize=5.8,
        frameon=False,
        columnspacing=0.9,
        handletextpad=0.45,
    )
    fig.subplots_adjust(left=0.14, right=0.98, bottom=0.13, top=0.78)
    save_figure(
        fig,
        "Fig11_capacity_scenario_redraw",
        sources,
        metrics={
            "late_window": "5-10 s at U=2 m/s",
            "grain_rates_per_s": grain_rates,
            "q_m3_s_m": q,
            "q_mean_m3_s_m": q_mean,
            "q_sample_sd_m3_s_m": q_sd,
            "seed_range_closure_h_a": seed_window,
            "t95_mean_q_closure_h_a": ci_window,
        },
        note="The conversion is a hypothetical capacity-demand consistency calculation. It does not use observed event duration and is not model validation.",
    )


def plot_transport_timeseries():
    sources, series = merged_crossing_series()
    velocity_cases = {
        "U = 1.0 m/s": ("U10", CB["blue"]),
        "U = 1.5 m/s": ("U15", CB["teal"]),
        "U = 2.0 m/s": ("U20", CB["orange"]),
        "U = 3.0 m/s": ("U30L", CB["red"]),
    }
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 67 * MM))
    metrics = {}
    for label, (velocity, color) in velocity_cases.items():
        records = [series[f"bankSlope_v6_Tt_{velocity}_s{seed}"] for seed in (1, 2, 3)]
        time = np.asarray(records[0]["time_s"], dtype=float)
        counts = np.asarray([record["cumulative_first_crossings"] for record in records], dtype=float)
        transformed = np.log10(counts + 1)
        axes[0].plot(time, np.mean(transformed, axis=0), color=color, lw=1.4, label=label)
        axes[0].fill_between(time, np.min(transformed, axis=0), np.max(transformed, axis=0), color=color, alpha=0.12)
        intervals = {
            "0–5": [record["interval_0_5_s"]["mean_rate_grains_s"] for record in records],
            "5–10": [record["interval_5_10_s"]["mean_rate_grains_s"] for record in records],
        }
        if "interval_10_20_s" in records[0]:
            intervals["10–20"] = [record["interval_10_20_s"]["mean_rate_grains_s"] for record in records]
        metrics[label] = intervals
    count_ticks = np.array([0, 1, 10, 100, 1000, 10000])
    axes[0].set_yticks(np.log10(count_ticks + 1), [str(value) for value in count_ticks])
    axes[0].set_xlabel("Elapsed simulation time (s)")
    axes[0].set_ylabel("Cumulative first crossings")
    axes[0].set_title("Seed envelope of cumulative delivery", loc="center")
    panel_label(axes[0], "(a)")
    axes[0].grid(axis="both", color="0.90", lw=0.5)
    axes[0].legend(fontsize=6.7)

    ax = axes[1]
    velocity_x = {
        "U = 1.0 m/s": 1.0,
        "U = 1.5 m/s": 1.5,
        "U = 2.0 m/s": 2.0,
        "U = 3.0 m/s": 3.0,
    }
    interval_specs = {
        "0–5": ("o", -0.055),
        "5–10": ("s", 0.0),
        "10–20": ("^", 0.055),
    }
    for label, (_, color) in velocity_cases.items():
        for interval, values in metrics[label].items():
            marker, interval_offset = interval_specs[interval]
            values = np.asarray(values, dtype=float)
            x_center = velocity_x[label] + interval_offset
            ax.errorbar(
                x_center,
                np.mean(values),
                yerr=np.std(values, ddof=1),
                fmt=marker,
                color=color,
                markeredgecolor="black",
                markeredgewidth=0.45,
                capsize=2.5,
                ms=5,
                zorder=3,
            )
            ax.scatter(
                x_center + np.array([-0.018, 0, 0.018]),
                values,
                marker=marker,
                color="white",
                edgecolor=color,
                linewidth=0.9,
                s=17,
                zorder=4,
            )
    interval_handles = [
        ax.scatter([], [], marker=marker, color="white", edgecolor="black", s=22, label=f"{interval} s")
        for interval, (marker, _) in interval_specs.items()
    ]
    ax.set_yscale("symlog", linthresh=1, linscale=0.8)
    ax.set_xticks([1.0, 1.5, 2.0, 3.0], ["1.0", "1.5", "2.0", "3.0"])
    ax.set_xlim(0.78, 3.18)
    ax.set_xlabel("Mean-flow forcing target, U (m/s)")
    ax.set_ylabel("Interval-average delivery (grains/s)")
    ax.set_title("Early and late transport windows", loc="center")
    panel_label(ax, "(b)")
    ax.grid(axis="y", color="0.90", lw=0.5)
    ax.legend(
        handles=interval_handles,
        loc="upper center",
        bbox_to_anchor=(0.55, 0.99),
        ncol=3,
        fontsize=5.8,
        frameon=False,
        columnspacing=0.8,
        handletextpad=0.25,
    )
    fig.tight_layout()
    save_figure(
        fig,
        "FigS03_transport_time_windows",
        sources,
        metrics=metrics,
        note="Cumulative curves use first crossings. U=3 m/s is the 20 s extension; late transport remains non-zero through 20 s.",
    )


def plot_seed_normalization():
    matrix_source, results = load_matrix()
    series_sources, series = merged_crossing_series()
    seeds = ("s1", "s2", "s3")
    source_counts = np.asarray([series[f"bankSlope_v6_Tt_U20_{seed}"]["source_particles_initial"] for seed in seeds], dtype=float)
    cases = [
        ("Tm", "U30", "Critical, U=3"),
        ("Tt", "U15", "Thawed, U=1.5"),
        ("Tt", "U20", "Thawed, U=2"),
        ("Tt", "U30", "Thawed, U=3"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 63 * MM), gridspec_kw={"width_ratios": [0.72, 1.4]})
    axes[0].bar(np.arange(3), source_counts, color=[CB["blue"], CB["orange"], CB["teal"]], edgecolor="black", lw=0.5)
    axes[0].set_xticks(np.arange(3), ["Seed 1", "Seed 2", "Seed 3"])
    axes[0].set_ylabel("Initial source particles\n(central 1 m window)")
    axes[0].set_title("Actual normalization denominator", loc="center")
    panel_label(axes[0], "(a)")
    axes[0].grid(axis="y", color="0.90", lw=0.5)

    ax = axes[1]
    metrics = {"source_particles": dict(zip(seeds, source_counts.astype(int)))}
    case_positions = np.arange(len(cases))
    for case_index, (state, velocity, label) in enumerate(cases):
        raw = np.asarray([results[(state, velocity, seed)]["cross"] for seed in seeds], dtype=float)
        normalized = raw / source_counts * 10000
        ax.scatter(case_index + np.array([-0.08, 0, 0.08]), normalized, color=[CB["blue"], CB["orange"], CB["teal"]], edgecolor="black", lw=0.4, s=26)
        ax.plot([case_index - 0.18, case_index + 0.18], [np.mean(normalized)] * 2, color="black", lw=1.0)
        metrics[label] = {
            "raw_counts": raw,
            "normalized_per_10000": normalized,
            "raw_cv": float(np.std(raw, ddof=1) / np.mean(raw)),
            "normalized_cv": float(np.std(normalized, ddof=1) / np.mean(normalized)),
        }
    ax.set_xticks(case_positions, [label.replace(", ", "\n") for _, _, label in cases])
    ax.set_ylabel("First crossings per 10,000 source particles")
    ax.set_yscale("log")
    ax.set_title("Seed-resolved normalized response", loc="center")
    panel_label(ax, "(b)")
    ax.grid(axis="y", which="both", color="0.90", lw=0.5)
    fig.tight_layout()
    save_figure(
        fig,
        "FigS04_seed_normalization",
        [matrix_source, *series_sources],
        metrics=metrics,
        note="Denominators are source particles in x=1-2 m and y>0.65 m at the first saved frame, not stale whole-bank counts from earlier notes.",
    )


def plot_dod():
    source, morphology = morphology_sources()
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 106 * MM), sharex=True, sharey=True)
    axes = axes.ravel()
    mesh = None
    metrics = {}
    for index, (case, label) in enumerate(MORPH_CASES):
        ax = axes[index]
        record = morphology[case]["dod"]
        x_edges = np.asarray(record["x_edges_m"], dtype=float)
        y_edges = np.asarray(record["y_edges_m"], dtype=float)
        change = array_with_nan(record["initial_minus_final_z_m"])
        mesh = ax.pcolormesh(x_edges, y_edges, change, cmap="RdBu_r", vmin=-0.08, vmax=0.08, shading="auto")
        ax.axhline(0.6, color="black", ls="--", lw=0.7)
        ax.axvline(1.0, color="0.45", ls=":", lw=0.6)
        ax.axvline(2.0, color="0.45", ls=":", lw=0.6)
        ax.set_title(label, fontsize=8.2)
        panel_label(ax, f"({chr(97 + index)})")
        x_centres = 0.5 * (x_edges[:-1] + x_edges[1:])
        y_centres = 0.5 * (y_edges[:-1] + y_edges[1:])
        xx, yy = np.meshgrid(x_centres, y_centres)
        analysis = (xx > 1.0) & (xx < 2.0) & (yy > 0.65) & np.isfinite(change)
        metrics[case] = {
            "mean_initial_minus_final_z_m": float(np.nanmean(change[analysis])),
            "positive_surface_change_volume_proxy_m3": float(np.nansum(np.clip(change[analysis], 0, None)) * 0.075**2),
        }
    axes[5].axis("off")
    axes[5].text(0.02, 0.82, "Δz = initial − final\nRed: surface lowering\nBlue: surface raising\n(seed 1)", transform=axes[5].transAxes, fontsize=8)
    for ax in axes[3:5]:
        ax.set_xlabel("Flow-direction x (m)")
    for ax in axes[[0, 3]]:
        ax.set_ylabel("Bank-normal y (m)")
    if mesh is not None:
        cax = axes[5].inset_axes([0.05, 0.19, 0.90, 0.11])
        colorbar = fig.colorbar(mesh, cax=cax, orientation="horizontal")
        colorbar.set_label("Surface elevation change, Δz (m)")
    fig.subplots_adjust(left=0.09, right=0.99, bottom=0.10, top=0.95, hspace=0.25, wspace=0.13)
    save_figure(
        fig,
        "FigDoD_surface_change_redraw",
        [source],
        metrics=metrics,
        note="DoD uses a 95th-percentile particle surface and is a morphology diagnostic, not an independent mass-balance measurement.",
    )


def plot_bedshear_diagnostics():
    source_shields = DATA / "bedShearP_v6_shields.csv"
    source_p = SNAPSHOT / "analysis_output" / "bedShearP_v6_transport.csv"
    source_y = DATA / "bedShearY_v6_transport.csv"
    shields = pd.read_csv(source_shields)
    transport_p = pd.read_csv(source_p)
    transport_y = pd.read_csv(source_y)
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 59 * MM))

    axes[0].plot(transport_p.Ubar, transport_p.theta, "o-", color=CB["blue"], label="Periodic-x bed")
    axes[0].plot(transport_y.Ubar, transport_y.theta, "s--", color=CB["orange"], label="Periodic-y thin bed")
    axes[0].set_xlabel("Imposed mean velocity (m/s)")
    axes[0].set_ylabel("Shields parameter, θ")
    axes[0].set_yscale("log")
    axes[0].set_title("Hydraulic forcing", loc="center")
    panel_label(axes[0], "(a)")
    axes[0].legend(fontsize=6.4)

    axes[1].plot(transport_p.theta, transport_p.qs_m2_per_s, "o-", color=CB["blue"], label="Periodic-x bed")
    axes[1].plot(transport_y.theta, transport_y.qs_m2_per_s, "s--", color=CB["orange"], label="Periodic-y thin bed")
    axes[1].axhline(0, color="black", lw=0.7)
    axes[1].set_xlabel("Shields parameter, θ")
    axes[1].set_ylabel(r"Signed transport proxy, $q_s$ (m$^2$/s)")
    axes[1].set_xscale("log")
    axes[1].set_yscale("symlog", linthresh=1e-7)
    axes[1].set_title("Configuration sensitivity", loc="center")
    panel_label(axes[1], "(b)")

    fraction = shields.N_entrained / shields.N_entrained.max()
    axes[2].plot(shields.theta, fraction, "D-", color=CB["teal"])
    axes[2].set_xlabel("Shields parameter, θ")
    axes[2].set_ylabel("Fraction of maximum entrained count")
    axes[2].set_xscale("log")
    axes[2].set_ylim(0, 1.08)
    axes[2].set_title("Flat-bed entrainment diagnostic", loc="center")
    panel_label(axes[2], "(c)")
    for ax in axes:
        ax.grid(axis="both", which="both", color="0.90", lw=0.5)
    fig.tight_layout()
    save_figure(
        fig,
        "FigS05_bedshear_diagnostics",
        [source_shields, source_p, source_y],
        metrics={"periodic_x_rows": len(transport_p), "periodic_y_rows": len(transport_y)},
        note="The two bed configurations are diagnostics with different artefacts and are not combined into a quantitative threshold calibration.",
    )


def main():
    plot_dsm_sections()
    plot_ground_temperature()
    plot_thaw_depth()
    plot_flow_field()
    plot_shear_calibration()
    plot_gamma_temperature()
    plot_laboratory_evidence_audit()
    plot_morphology_profiles()
    plot_displacement_grids()
    plot_regime_map()
    plot_capacity_scenario()
    plot_transport_timeseries()
    plot_seed_normalization()
    plot_dod()
    plot_bedshear_diagnostics()
    manifest_path = OUT / "figure_build_manifest.json"
    manifest_path.write_text(json.dumps(MANIFEST, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"saved {manifest_path}")


if __name__ == "__main__":
    main()
