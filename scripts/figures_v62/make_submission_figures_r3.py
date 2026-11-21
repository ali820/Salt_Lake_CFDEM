#!/usr/bin/env python3
"""Build the second, scope-audited submission figure package.

This script intentionally leaves the earlier redraws untouched.  It imports
only parsing helpers/constants from ``make_publication_figures.py`` and writes
new figures, plotted-data tables, and a machine-readable build manifest under
``figures/v62_submission_r3_2026-11-21``.
"""

from __future__ import annotations

import hashlib
import json
import math
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

import make_publication_figures as base


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
HPC = DATA / "hpc_reduced"
SNAPSHOT = ROOT / "hpc_snapshot_2026-08-24"
OUT = ROOT / "figures" / "v62_submission_r3_2026-11-21"
SOURCE_OUT = OUT / "source_data"
OUT.mkdir(parents=True, exist_ok=True)
SOURCE_OUT.mkdir(parents=True, exist_ok=True)

MM = 1 / 25.4
FIG_WIDTH_MM = 183
DOUBLE = FIG_WIDTH_MM * MM
CB = base.CB

matplotlib.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "font.size": 8.2,
        "axes.labelsize": 8.5,
        "axes.titlesize": 8.5,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "legend.fontsize": 7.4,
        "axes.linewidth": 0.7,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "figure.dpi": 300,
        "savefig.dpi": 600,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.035,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)

MANIFEST: dict[str, object] = {
    "schema": "cfdem-v62-submission-figure-build/3",
    "build_date": "2026-11-21",
    "backend": "python/matplotlib",
    "output_directory": str(OUT),
    "scope_statement": (
        "Figures distinguish forcing targets from local clear-water velocity, "
        "diagnostics from validation, and partial records from complete years."
    ),
    "figures": [],
}


def sha256(path: Path) -> str:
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
        return None if not np.isfinite(value) else float(value)
    if isinstance(value, Path):
        return str(value)
    return value


def panel_label(ax, label: str):
    ax.text(
        0.012,
        0.985,
        label,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9.0,
        fontweight="bold",
        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.78, "pad": 1.0},
        zorder=20,
    )


def source_table(stem: str, frame: pd.DataFrame) -> Path:
    path = SOURCE_OUT / f"{stem}_source.csv"
    frame.to_csv(path, index=False, encoding="utf-8-sig")
    return path


def save_figure(
    fig,
    stem: str,
    sources: list[Path],
    *,
    metrics=None,
    note: str,
    scientific_status: str = "PASS_WITH_SCOPE",
):
    paths = {
        "png": OUT / f"{stem}.png",
        "pdf": OUT / f"{stem}.pdf",
        "svg": OUT / f"{stem}.svg",
        "tiff": OUT / f"{stem}.tiff",
    }
    fig.savefig(paths["png"], dpi=600)
    fig.savefig(paths["pdf"])
    fig.savefig(paths["svg"])
    fig.savefig(paths["tiff"], dpi=600, format="tiff", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    unique_sources = list(dict.fromkeys(Path(path) for path in sources))
    MANIFEST["figures"].append(
        {
            "stem": stem,
            "scientific_status": scientific_status,
            "files": {
                key: {"path": str(path), "sha256": sha256(path)} for key, path in paths.items()
            },
            "sources": [
                {"path": str(path), "sha256": sha256(path)} for path in unique_sources if path.exists()
            ],
            "metrics": json_ready(metrics or {}),
            "scope_note": note,
        }
    )
    print(f"saved {stem} [PNG/PDF/SVG/TIFF]")


def copy_corrected_fig05():
    source_dir = ROOT / "figures" / "Fig05_corrected_2026-08-24"
    stem = "Fig05_toe_window_flowfield_corrected"
    copied = {}
    for suffix in ("png", "pdf", "svg", "tiff"):
        source = source_dir / f"{stem}.{suffix}"
        destination = OUT / source.name
        shutil.copy2(source, destination)
        copied[suffix] = {"path": str(destination), "sha256": sha256(destination)}
    plotted_source = source_dir / f"{stem}_source.csv"
    copied_source = SOURCE_OUT / plotted_source.name
    shutil.copy2(plotted_source, copied_source)
    MANIFEST["figures"].append(
        {
            "stem": stem,
            "scientific_status": "PASS_WITH_SCOPE",
            "files": copied,
            "sources": [
                {"path": str(plotted_source), "sha256": sha256(plotted_source)},
                {"path": str(source_dir / f"{stem}_manifest.json"), "sha256": sha256(source_dir / f"{stem}_manifest.json")},
            ],
            "metrics": {"assembled_from_verified_correction": True},
            "scope_note": (
                "Toe-window rigid-lid flow diagnostic; U_target=2 m/s. "
                "It is not an overtopping or free-surface simulation."
            ),
        }
    )
    print(f"copied verified {stem}")


def plot_dsm_sections():
    source = HPC / "uav_dsm_cross_sections_verified.json"
    payload = base.load_json(source)

    def make(site: str, stem: str, main: bool):
        records = payload["sections"][site]["sections"]
        if main:
            records = [record for record in records if record["top_width_change_m"] is not None]
        columns = 2 if main else 3
        fig, axes = plt.subplots(2, columns, figsize=(DOUBLE, (91 if main else 92) * MM), sharey=True)
        axes = np.asarray(axes).ravel()
        plotted_rows = []
        changes = []
        for index, (ax, record) in enumerate(zip(axes, records)):
            x22 = np.asarray(record["distance_2022_m"], dtype=float)
            z22 = np.asarray(record["elevation_2022_m"], dtype=float)
            x23 = np.asarray(record["distance_2023_m"], dtype=float)
            z23 = np.asarray(record["elevation_2023_aligned_m"], dtype=float)
            order22, order23 = np.argsort(x22), np.argsort(x23)
            ax.plot(x22[order22], z22[order22], color=CB["blue"], lw=1.05, label="2022")
            ax.plot(x23[order23], z23[order23], color=CB["red"], lw=1.05, label="Vertical-plane-corrected 2023")
            reference = float(record["width_reference_elevation_m"])
            ax.axhline(reference, color="0.25", ls="--", lw=0.75, label="Width reference elevation" if index == 0 else None)
            ax.axvline(0, color="0.55", ls=":", lw=0.65)
            ax.set_xlim(-120, 120)
            ax.grid(axis="both", color="0.90", lw=0.45)
            ax.set_title(f"Easting {record['easting_m']:.0f} m", fontsize=8.0)
            panel_label(ax, f"({chr(97 + index)})")
            change = record["top_width_change_m"]
            if change is None:
                annotation = "Wref unavailable"
            else:
                changes.append(float(change))
                w22 = float(record["top_width_2022"]["width_m"])
                w23 = float(record["top_width_2023"]["width_m"])
                annotation = f"Wref: {w22:.1f} → {w23:.1f} m\nΔWref = {change:+.1f} m"
            ax.text(
                0.98,
                0.05,
                annotation,
                transform=ax.transAxes,
                ha="right",
                va="bottom",
                fontsize=7.2,
                color="0.15",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.76, "pad": 1.0},
            )
            for year, xx, zz in ((2022, x22, z22), (2023, x23, z23)):
                plotted_rows.extend(
                    {
                        "site": site,
                        "easting_m": record["easting_m"],
                        "year": year,
                        "cross_channel_distance_m": x,
                        "elevation_m": z,
                        "width_reference_elevation_m": reference,
                        "width_change_at_reference_m": change,
                    }
                    for x, z in zip(xx, zz)
                )
        for ax in axes[len(records) :]:
            ax.axis("off")
        for ax in axes[-columns:]:
            if ax.axison:
                ax.set_xlabel("Cross-channel distance (m)")
        for ax in axes[::columns]:
            if ax.axison:
                ax.set_ylabel("Elevation (m)")
        handles, labels = axes[0].get_legend_handles_labels()
        if main:
            fig.legend(handles, labels, loc="upper center", ncol=3, frameon=False, fontsize=7.2)
            fig.text(
                0.5,
                0.012,
                "Widths were calculated on the original DSM grid at zref = local 2022 thalweg + 3.0 m; profiles are decimated for display.",
                ha="center",
                fontsize=7.2,
            )
            fig.subplots_adjust(left=0.09, right=0.99, bottom=0.13, top=0.91, hspace=0.30, wspace=0.17)
        else:
            axes[5].legend(handles, labels, loc="upper left", frameon=False, fontsize=7.2)
            axes[5].text(
                0.02,
                0.56,
                "Wref is evaluated at local 2022 thalweg + 3.0 m.\nProfiles are decimated for display; widths use the\noriginal DSM grid. The isolated +3.9 m section is a\ndiagnostic, not proof of site-wide widening.",
                transform=axes[5].transAxes,
                va="top",
                fontsize=7.2,
            )
            fig.subplots_adjust(left=0.09, right=0.99, bottom=0.10, top=0.94, hspace=0.33, wspace=0.17)
        plotted = source_table(stem, pd.DataFrame(plotted_rows))
        alignment = payload["sections"][site]["alignment"]
        save_figure(
            fig,
            stem,
            [source, plotted],
            metrics={
                "width_definition": "fixed elevation = local 2022 thalweg + 3.0 m",
                "valid_width_changes_m": changes,
                "mean_width_change_m": float(np.mean(changes)) if changes else None,
                "sample_sd_width_change_m": float(np.std(changes, ddof=1)) if len(changes) > 1 else None,
                "vertical_plane_corner_residual_rmse_m": alignment["corner_residual_rmse_m"],
            },
            note=(
                "This is fixed-reference-elevation width change, not natural top width. "
                "The 2023 DSM has vertical plane correction only; no independent horizontal coregistration or reference-height sensitivity is claimed."
            ),
            scientific_status="PASS_WITH_LIMITATION" if main else "DIAGNOSTIC_ONLY",
        )

    make("QSH-3", "Fig02_reference_elevation_width_QSH3_r3", main=True)
    make("QSH-4", "FigS01_reference_elevation_width_QSH4_r3", main=False)


def plot_ground_temperature():
    definitions = [
        ("三号电缆", "Bank shoulder"),
        ("四号电缆", "Bank toe"),
        ("五号电缆", "Channel center"),
    ]

    def make(path: Path, sheet: str, site: str, stem: str):
        fig, axes = plt.subplots(3, 1, figsize=(DOUBLE, 116 * MM), sharex=True)
        mesh = None
        coverage = {}
        source_rows = []
        x_start = pd.Timestamp("2020-09-01")
        analysis_end = pd.Timestamp("2024-12-31")
        x_end = pd.Timestamp("2025-01-05")
        for index, (ax, (keyword, label)) in enumerate(zip(axes, definitions)):
            depth, matrix = base.load_cable(path, sheet, keyword)
            if depth is None:
                ax.text(0.5, 0.5, "No parsed record", transform=ax.transAxes, ha="center")
                continue
            matrix = matrix[(matrix.index >= x_start) & (matrix.index <= analysis_end)].copy()
            upper = np.asarray(depth) <= 8.0
            depth_upper = np.asarray(depth)[upper]
            matrix_upper = matrix.iloc[:, np.flatnonzero(upper)]
            values = matrix_upper.T.to_numpy(dtype=float)
            valid_rows = np.isfinite(values).any(axis=0)
            valid_dates = matrix_upper.index[valid_rows]
            first = valid_dates.min()
            last = valid_dates.max()
            valid_fraction = float(np.isfinite(values).sum() / values.size)
            mesh = ax.pcolormesh(matrix_upper.index, depth_upper, values, cmap="RdBu_r", vmin=-8, vmax=12, shading="auto")
            if np.isfinite(values).any() and np.nanmin(values) <= 0 <= np.nanmax(values):
                ax.contour(matrix_upper.index, depth_upper, values, levels=[0], colors="black", linewidths=0.75)
            ax.axvspan(x_start, first, color="0.84", alpha=0.38, lw=0)
            ax.axvspan(last, x_end, color="0.84", alpha=0.38, lw=0)
            ax.set_xlim(x_start, x_end)
            ax.set_ylim(8, 0)
            ax.set_ylabel("Depth (m)")
            ax.set_title(label, loc="left")
            panel_label(ax, f"({chr(97 + index)})")
            ax.text(
                0.995,
                0.96,
                f"valid: {first:%Y-%m-%d} to {last:%Y-%m-%d}",
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=7.2,
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.75, "pad": 0.8},
            )
            coverage[label] = {
                "valid_start": first.date().isoformat(),
                "valid_end": last.date().isoformat(),
                "valid_value_fraction_in_display_window": valid_fraction,
                "display_depth_m": [0, 8],
            }
            for date, row in matrix_upper.iterrows():
                for dep, value in zip(depth_upper, row.to_numpy(dtype=float)):
                    source_rows.append(
                        {"site": site, "position": label, "date": date.date().isoformat(), "depth_m": dep, "temperature_degC": value}
                    )
        axes[-1].set_xlabel("Date")
        axes[-1].xaxis.set_major_locator(mdates.YearLocator())
        axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        if mesh is not None:
            cax = fig.add_axes([0.89, 0.16, 0.018, 0.72])
            colorbar = fig.colorbar(mesh, cax=cax)
            colorbar.set_label("Ground temperature (°C)")
        fig.text(0.48, 0.015, "Upper 8 m shown; black contour = 0 °C; grey blocks = outside valid record span.", ha="center", fontsize=7.2)
        fig.subplots_adjust(left=0.09, right=0.85, bottom=0.11, top=0.95, hspace=0.24)
        plotted = source_table(stem, pd.DataFrame(source_rows))
        save_figure(
            fig,
            stem,
            [path, plotted],
            metrics={"site": site, "coverage": coverage},
            note="Coverage is based on non-NaN values in the displayed upper 8 m, not on spreadsheet row indices. Missing/partial spans remain visible.",
        )

    make(HPC / "ground_temperature" / "QSH-3_ground_temperature_daily.xlsx", "日均值", "QSH-3", "Fig03_ground_temperature_QSH3_r3")
    make(HPC / "ground_temperature" / "QSH-4_ground_temperature_daily.xlsx", "日平均值", "QSH-4", "FigS02_ground_temperature_QSH4_r3")


def plot_thaw_depth():
    source = DATA / "max_thaw_depth_summary.csv"
    frame = pd.read_csv(source)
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
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 66 * MM), sharey=True)
    metrics = {}
    rows = []
    for index, (ax, site) in enumerate(zip(axes, ("QSH-3#", "QSH-4#"))):
        metrics[site] = {}
        for cable, label, marker, color in specifications[site]:
            subset = frame[(frame.site == site) & (frame.cable == cable) & (frame.year <= 2024)].copy()
            subset = subset[subset.year >= 2020]
            if label == "Channel center":
                subset = subset[subset.year >= 2021]
            years = subset.year.to_numpy(dtype=int)
            values = subset.max_thaw_depth_m.to_numpy(dtype=float)
            ax.plot(years, values, color=color, lw=1.2, label=label, zorder=2)
            complete = np.ones(len(subset), dtype=bool)
            complete[years == 2020] = False
            if site == "QSH-3#" and label == "Channel center":
                complete[years == 2024] = False
            ax.scatter(years[complete], values[complete], marker=marker, s=28, color=color, edgecolor="white", lw=0.5, zorder=3)
            ax.scatter(years[~complete], values[~complete], marker=marker, s=31, facecolor="white", edgecolor=color, lw=1.1, zorder=4)
            for year, value, is_complete in zip(years, values, complete):
                rows.append({"site": site, "position": label, "year": year, "max_thaw_depth_m": value, "record_status": "complete-year" if is_complete else "partial-year"})
            metrics[site][label] = {str(year): value for year, value in zip(years, values)}
        ax.set_title(f"Section {site.replace('QSH-', '').replace('#', '')}")
        panel_label(ax, f"({chr(97 + index)})")
        ax.set_xlabel("Year")
        ax.set_xticks(np.arange(2020, 2025))
        ax.grid(axis="y", color="0.90", lw=0.5)
        ax.legend(loc="upper left", frameon=False)
    axes[0].set_ylabel("Maximum seasonal thaw depth (m)")
    axes[0].set_ylim(1.5, 5.55)
    partial_handle = Line2D([], [], marker="o", markerfacecolor="white", markeredgecolor="0.25", linestyle="none", label="Partial-year maximum")
    handles, labels = axes[1].get_legend_handles_labels()
    axes[1].legend(handles + [partial_handle], labels + ["Partial-year maximum"], loc="upper left", frameon=False)
    fig.text(0.5, 0.018, "2020 begins on 18 September; QSH-3 channel-center 2024 ends on 1 October.", ha="center", fontsize=7.2)
    fig.subplots_adjust(left=0.09, right=0.99, bottom=0.20, top=0.95, wspace=0.16)
    plotted = source_table("Fig04_thaw_depth_r3", pd.DataFrame(rows))
    save_figure(
        fig,
        "Fig04_thaw_depth_r3",
        [source, plotted],
        metrics=metrics,
        note="Open markers are observation-window maxima, not complete annual maxima. The invalid 2025 values are excluded; the QSH-3 center 2024 value is retained as partial-to-October evidence.",
    )


def plot_shear_calibration():
    laboratory_source = HPC / "laboratory_direct_shear_table9.csv"
    laboratory = pd.read_csv(laboratory_source)
    laboratory_values = laboratory.shear_strength_kPa.to_numpy(dtype=float)
    lab_mean = float(np.mean(laboratory_values))
    lab_sd = float(np.std(laboratory_values, ddof=1))
    lab_q1, lab_q3 = np.quantile(laboratory_values, [0.25, 0.75])

    gamma_specs = [
        ("0.0", CB["grey"], "γ = 0"),
        ("1.3e7", CB["orange"], "γ = 1.3e7"),
        ("2.6e7", CB["blue"], "γ = 2.6e7 J/m³"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 73 * MM))
    sources: list[Path] = [laboratory_source]
    plotted_rows = []
    metrics = {
        "laboratory_table": {
            "numeric_entries": int(len(laboratory)),
            "unique_sample_ids": int(laboratory.sample_id.nunique()),
            "mean_kPa": lab_mean,
            "sample_sd_kPa": lab_sd,
            "iqr_kPa": [float(lab_q1), float(lab_q3)],
            "range_kPa": [float(np.min(laboratory_values)), float(np.max(laboratory_values))],
        },
        "mohr_fits": {},
        "particle_size": {},
    }

    ax = axes[0]
    for gamma, color, label in gamma_specs:
        path, displacement, shear, normal = base.load_shear("shearbox_v6", gamma)
        sources.append(path)
        visible = (displacement >= 0) & (displacement <= 60)
        ax.plot(displacement[visible], shear[visible], color=color, lw=1.05, label=label)
        plotted_rows.extend(
            {
                "panel": "stress_displacement",
                "gamma_J_m3": float(gamma),
                "particle_diameter_mm": 25.0,
                "displacement_mm": d,
                "shear_stress_kPa": tau,
                "normal_stress_kPa": sig,
            }
            for d, tau, sig in zip(displacement[visible], shear[visible], normal[visible])
        )
    ax.axhspan(lab_q1, lab_q3, color=CB["red"], alpha=0.10, label="Table IQR (26 entries)")
    ax.axhline(lab_mean, color=CB["red"], ls="--", lw=0.9, label="Table mean (provisional)")
    ax.set_xlim(0, 60)
    ax.set_xlabel("Shear displacement (mm)")
    ax.set_ylabel("Shear stress, τ (kPa)")
    ax.set_title("Stress–displacement curves")
    panel_label(ax, "(a)")
    ax.grid(axis="y", color="0.90", lw=0.45)
    ax.legend(loc="lower right", fontsize=7.2, frameon=False, labelspacing=0.3)

    ax = axes[1]
    for gamma, color, label in gamma_specs:
        points = []
        for normal_force in ("5200", "10400", "20800"):
            path, displacement, shear, normal = base.load_shear("shearbox_v6", gamma, normal_force)
            sources.append(path)
            late = (displacement > 30) & (displacement < 50)
            point = (
                float(np.mean(normal[late])),
                float(np.mean(shear[late])),
                float(np.std(shear[late], ddof=1)),
            )
            points.append(point)
            plotted_rows.append(
                {
                    "panel": "mohr",
                    "gamma_J_m3": float(gamma),
                    "particle_diameter_mm": 25.0,
                    "normal_stress_kPa": point[0],
                    "shear_stress_kPa": point[1],
                    "temporal_sd_kPa": point[2],
                }
            )
        points_array = np.asarray(points)
        fit = np.polyfit(points_array[:, 0], points_array[:, 1], 1)
        metrics["mohr_fits"][gamma] = {"slope": fit[0], "intercept_kPa": fit[1], "points": points}
        line_x = np.linspace(0, 225, 100)
        ax.errorbar(
            points_array[:, 0],
            points_array[:, 1],
            yerr=points_array[:, 2],
            fmt="o",
            ms=3.8,
            capsize=2,
            color=color,
            label=label,
        )
        ax.plot(line_x, np.polyval(fit, line_x), color=color, lw=0.95)
    ax.errorbar(
        200,
        lab_mean,
        yerr=np.asarray([[lab_mean - lab_q1], [lab_q3 - lab_mean]]),
        fmt="D",
        color=CB["red"],
        markeredgecolor="black",
        markeredgewidth=0.4,
        capsize=3,
        ms=5.2,
        label=None,
    )
    ax.annotate(
        "Provisional laboratory\ntable mean ± IQR",
        xy=(200, lab_mean),
        xytext=(112, 485),
        fontsize=7.2,
        color=CB["red"],
        arrowprops={"arrowstyle": "->", "lw": 0.7, "color": CB["red"]},
    )
    ax.set_xlim(0, 275)
    ax.set_ylim(0, 600)
    ax.set_xlabel(r"Measured normal stress, $\sigma_n$ (kPa)")
    ax.set_ylabel("30–50 mm mean τ (kPa)")
    ax.set_title("Three-stress Mohr fits")
    panel_label(ax, "(b)")
    ax.grid(axis="both", color="0.90", lw=0.45)
    ax.text(0.25, 0.97, "Colours as in (a); bars = temporal SD\n(three stresses; no replicate CI)", transform=ax.transAxes, va="top", fontsize=7.2)

    ax = axes[2]
    sizes = [("shearbox_v6", 25.0), ("shearbox_v6_d12", 12.5), ("shearbox_v6_d08", 8.25)]
    peaks, late_values = [], []
    for folder, diameter in sizes:
        path, displacement, shear, _ = base.load_shear(folder, "2.6e7")
        sources.append(path)
        late = (displacement > 30) & (displacement < 50)
        peak = float(np.max(shear))
        late_value = float(np.mean(shear[late]))
        peaks.append(peak)
        late_values.append(late_value)
        metrics["particle_size"][str(diameter)] = {"peak_kPa": peak, "late_window_mean_kPa": late_value}
        plotted_rows.extend(
            [
                {"panel": "particle_size", "particle_diameter_mm": diameter, "metric": "peak", "shear_stress_kPa": peak},
                {"panel": "particle_size", "particle_diameter_mm": diameter, "metric": "30-50_mm_mean", "shear_stress_kPa": late_value},
            ]
        )
    x = np.arange(len(sizes))
    ax.bar(x - 0.18, peaks, 0.36, color=CB["blue"], label="Peak")
    ax.bar(x + 0.18, late_values, 0.36, color=CB["cyan"], hatch="//", edgecolor="black", lw=0.45, label="Late-window mean (30–50 mm)")
    ax.axhspan(lab_q1, lab_q3, color=CB["red"], alpha=0.10)
    ax.axhline(lab_mean, color=CB["red"], ls="--", lw=0.9)
    ax.set_xticks(x, [f"{diameter:g}" for _, diameter in sizes])
    ax.set_xlabel("Particle diameter (mm)")
    ax.set_ylabel("Shear stress, τ (kPa)")
    ax.set_ylim(0, 600)
    ax.set_title("Particle-size sensitivity")
    panel_label(ax, "(c)")
    ax.grid(axis="y", color="0.90", lw=0.45)
    ax.legend(loc="upper left", fontsize=7.2, frameon=False)
    ax.annotate(
        "8.25 mm curve not saturated\n(lower-bound sensitivity)",
        xy=(2.15, late_values[2]),
        xytext=(0.55, 135),
        fontsize=7.2,
        arrowprops={"arrowstyle": "->", "lw": 0.7},
    )
    fig.text(
        0.5,
        0.015,
        "Laboratory reference is provisional: report prose states n=25, but Table 9 contains 26 values and repeats sample ID ZK5Y-2.",
        ha="center",
        fontsize=7.2,
        color=CB["red"],
    )
    fig.subplots_adjust(left=0.075, right=0.995, bottom=0.17, top=0.96, wspace=0.32)
    plotted = source_table("Fig06_shear_calibration_r3", pd.DataFrame(plotted_rows))
    save_figure(
        fig,
        "Fig06_shear_calibration_r3",
        [*sources, plotted, HPC / "test_report_table_audit.json"],
        metrics=metrics,
        note="The laboratory anchor is a provisional table summary, not a resolved independent validation target. DEM error bars are within-run temporal variability, not replicate uncertainty.",
        scientific_status="PROVISIONAL_SOURCE_RECONCILIATION_REQUIRED",
    )


def plot_gamma_temperature():
    source_lab = HPC / "laboratory_unfrozen_water_table5.csv"
    source_model = DATA / "gamma_T_model.csv"
    source_script = SNAPSHOT / "scripts" / "build_gamma_T.py"
    audit_source = HPC / "test_report_table_audit.json"
    lab = pd.read_csv(source_lab)
    audit = base.load_json(audit_source)
    selected = set(audit["unfrozen_water"]["selected_for_current_gamma_model"])
    pivot = lab.pivot(index="T_degC", columns="sample_id", values="unfrozen_water_vol_pct").sort_index()
    temperatures_measured = pivot.index.to_numpy(dtype=float)
    gamma_star = 2.6e7
    gamma_measured = {}
    for sample in pivot.columns:
        water = pivot[sample].to_numpy(dtype=float)
        total = float(np.interp(0.5, temperatures_measured, water))
        ice = total - water
        anchor_ice = float(np.interp(-1.0, temperatures_measured, ice))
        gamma_measured[sample] = gamma_star * ice / anchor_ice

    dense_temperature = np.linspace(-3.0, 0.5, 351)
    gamma_dense = {}
    for sample, values in gamma_measured.items():
        dense = np.interp(dense_temperature, temperatures_measured, values)
        dense[dense_temperature >= -1e-12] = 0.0
        gamma_dense[sample] = dense
    selected_array = np.vstack([gamma_dense[sample] for sample in pivot.columns if sample in selected])
    all_array = np.vstack([gamma_dense[sample] for sample in pivot.columns])
    selected_mean = selected_array.mean(axis=0)
    all_mean = all_array.mean(axis=0)
    all_min, all_max = all_array.min(axis=0), all_array.max(axis=0)
    selected_model = pd.read_csv(source_model)
    model_at_dense = np.interp(dense_temperature, selected_model.T_degC, selected_model.gamma_J_per_m3)
    model_difference = float(np.nanmax(np.abs(model_at_dense - selected_mean)))
    selected_power = gamma_star * np.clip(selected_mean / gamma_star, 0, None) ** 1.91
    critical = -0.3
    critical_selected = float(np.interp(critical, dense_temperature, selected_mean))
    critical_all = float(np.interp(critical, dense_temperature, all_mean))
    critical_power = float(np.interp(critical, dense_temperature, selected_power))

    selected_colors = dict(zip(sorted(selected), [CB["blue"], CB["orange"], CB["teal"], CB["magenta"]]))
    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 72 * MM))
    plotted_rows = []

    ax = axes[0]
    other_label_used = False
    for sample in pivot.columns:
        values = pivot[sample].to_numpy(dtype=float)
        if sample in selected:
            ax.plot(temperatures_measured, values, marker="o", ms=3.1, lw=1.0, color=selected_colors[sample], label=f"{sample} (selected)")
        else:
            ax.plot(temperatures_measured, values, marker="o", ms=2.3, lw=0.7, color="0.70", alpha=0.75, label="Other six samples" if not other_label_used else None)
            other_label_used = True
        plotted_rows.extend(
            {"panel": "measured_unfrozen_water", "sample_id": sample, "selected_in_model": sample in selected, "temperature_degC": t, "value": v}
            for t, v in zip(temperatures_measured, values)
        )
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel("Unfrozen-water content (vol%)")
    ax.set_title("All ten measured samples")
    panel_label(ax, "(a)")
    ax.grid(axis="both", color="0.90", lw=0.45)
    ax.legend(loc="upper left", fontsize=7.2, frameon=False, labelspacing=0.2)

    ax = axes[1]
    for sample in pivot.columns:
        curve = gamma_dense[sample] / 1e7
        ax.plot(dense_temperature, curve, color=selected_colors.get(sample, "0.75"), lw=0.75 if sample not in selected else 0.9, alpha=0.75)
        plotted_rows.extend(
            {"panel": "derived_gamma", "sample_id": sample, "selected_in_model": sample in selected, "temperature_degC": t, "value": g}
            for t, g in zip(dense_temperature, gamma_dense[sample])
        )
    ax.fill_between(dense_temperature, all_min / 1e7, all_max / 1e7, color="0.65", alpha=0.16, label="All-sample range")
    ax.plot(dense_temperature, selected_mean / 1e7, color=CB["blue"], lw=1.6, label="Selected-four mean (model)")
    ax.plot(dense_temperature, all_mean / 1e7, color="black", lw=1.25, ls="--", label="All-ten mean")
    ax.axvline(0, color="0.35", ls=":", lw=0.8)
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel(r"Cohesion parameter, $\gamma$ ($\times10^7$ J m$^{-3}$)")
    ax.set_title("Sample-selection sensitivity")
    panel_label(ax, "(b)")
    ax.grid(axis="both", color="0.90", lw=0.45)
    ax.legend(loc="upper right", fontsize=7.2, frameon=False)
    ax.text(0.03, 0.04, "γ = 0 for T ≥ 0 °C is prescribed,\nnot inferred from the six-point curves.", transform=ax.transAxes, fontsize=7.2)

    ax = axes[2]
    focus = (dense_temperature >= -1.2) & (dense_temperature <= 0.05)
    ax.fill_between(dense_temperature[focus], all_min[focus] / 1e7, all_max[focus] / 1e7, color="0.65", alpha=0.18, label="All-sample range")
    ax.plot(dense_temperature[focus], selected_mean[focus] / 1e7, color=CB["blue"], lw=1.45, label="Selected-four linear")
    ax.plot(dense_temperature[focus], all_mean[focus] / 1e7, color="black", lw=1.1, ls=":", label="All-ten linear")
    ax.plot(dense_temperature[focus], selected_power[focus] / 1e7, color=CB["red"], lw=1.25, ls="--", label="Power exponent 1.91")
    ax.axvspan(-0.8, 0.0, color=CB["orange"], alpha=0.09)
    ax.axvline(0, color="0.35", ls=":", lw=0.8)
    ax.scatter([critical] * 3, np.asarray([critical_selected, critical_all, critical_power]) / 1e7, color=[CB["blue"], "black", CB["red"]], s=18, zorder=4)
    ax.set_xlim(-1.2, 0.05)
    ax.set_ylim(0, 3.2)
    ax.set_xlabel("Temperature (°C)")
    ax.set_ylabel(r"Cohesion parameter, $\gamma$ ($\times10^7$ J m$^{-3}$)")
    ax.set_title("Constitutive sensitivity near thaw")
    panel_label(ax, "(c)")
    ax.grid(axis="both", color="0.90", lw=0.45)
    ax.legend(loc="upper right", fontsize=7.2, frameon=False, labelspacing=0.22)
    ax.text(0.03, 0.05, "Parameterization only;\nno erosion-response sensitivity run", transform=ax.transAxes, fontsize=7.2)

    fig.text(
        0.5,
        0.015,
        r"Every curve is normalized to $\gamma(-1\ ^\circ\mathrm{C}) = 2.6 \times 10^7$ J m$^{-3}$; that shear anchor remains provisional pending Table 9 reconciliation.",
        ha="center",
        fontsize=7.2,
        color=CB["red"],
    )
    fig.subplots_adjust(left=0.075, right=0.995, bottom=0.17, top=0.96, wspace=0.32)
    plotted = source_table("Fig07_gamma_temperature_r3", pd.DataFrame(plotted_rows))
    save_figure(
        fig,
        "Fig07_gamma_temperature_r3",
        [source_lab, source_model, source_script, audit_source, plotted],
        metrics={
            "sample_count": int(len(pivot.columns)),
            "selected_sample_count": int(len(selected)),
            "gamma_minus_0p3_selected_mean_J_m3": critical_selected,
            "gamma_minus_0p3_all_mean_J_m3": critical_all,
            "gamma_minus_0p3_power_1p91_J_m3": critical_power,
            "max_abs_difference_rebuilt_vs_saved_selected_model_J_m3": model_difference,
        },
        note="All ten laboratory curves and the four-sample selection are exposed. The zero-at-thaw rule and exponent-1.91 branch are model assumptions; no erosion-response robustness is claimed.",
        scientific_status="PROVISIONAL_PARAMETERIZATION",
    )


MORPH_CASES = [
    ("bankSlope_v6_Tf_U20_s1", "Frozen (−1 °C)\n" + r"$U_{target}=2$ m s$^{-1}$"),
    ("bankSlope_v6_Tm_U20_s1", "Nominal near-thaw\n(−0.3 °C)\n" + r"$U_{target}=2$ m s$^{-1}$"),
    ("bankSlope_v6_Tm_U30_s1", "Nominal near-thaw\n(−0.3 °C)\n" + r"$U_{target}=3$ m s$^{-1}$†"),
    ("bankSlope_v6_Tt_U20_s1", r"Thawed ($\gamma=0$)" + "\n" + r"$U_{target}=2$ m s$^{-1}$"),
    ("bankSlope_v6_Tt_U30_s1", r"Thawed ($\gamma=0$)" + "\n" + r"$U_{target}=3$ m s$^{-1}$†"),
]


def morphology_source():
    source = HPC / "v62_reduced_extract.json"
    return source, base.load_json(source)["morphology"]


def plot_morphology_profiles():
    source, morphology = morphology_source()
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 101 * MM), sharex=True, sharey=True)
    axes = axes.ravel()
    rows = []
    metrics = {}
    for index, (case, label) in enumerate(MORPH_CASES):
        ax = axes[index]
        record = morphology[case]
        y0 = np.asarray(record["initial_profile"]["y_m"], dtype=float)
        z0 = np.asarray([np.nan if value is None else value for value in record["initial_profile"]["surface_z95_m"]], dtype=float)
        y1 = np.asarray(record["final_profile"]["y_m"], dtype=float)
        z1 = np.asarray([np.nan if value is None else value for value in record["final_profile"]["surface_z95_m"]], dtype=float)
        ax.plot(y0, z0, color="black", lw=1.15, label="Initial")
        ax.plot(y1, z1, color=CB["red"], lw=1.15, label=f"Final ({record['duration_s']:g} s)")
        if np.array_equal(y0, y1):
            ax.fill_between(y0, z0, z1, where=np.isfinite(z0) & np.isfinite(z1), color=CB["red"], alpha=0.12)
        ax.axvline(0.60, color="0.4", ls="--", lw=0.7)
        ax.text(0.615, 0.045, "toe line", rotation=90, rotation_mode="anchor", fontsize=7.2, color="0.35", va="bottom", ha="center")
        ax.set_xlim(0.5, 3.0)
        ax.set_ylim(0, 0.60)
        ax.set_title(label, fontsize=7.8)
        panel_label(ax, f"({chr(97 + index)})")
        ax.grid(axis="both", color="0.90", lw=0.45)
        metrics[case] = {"duration_s": record["duration_s"], "seed": 1, "surface_statistic": "z95 in 0.1 m y bins over x=1-2 m"}
        rows.extend(
            {"case": case, "time": "initial", "bank_normal_y_m": y, "surface_z95_m": z}
            for y, z in zip(y0, z0)
        )
        rows.extend(
            {"case": case, "time": "final", "bank_normal_y_m": y, "surface_z95_m": z}
            for y, z in zip(y1, z1)
        )
    axes[5].axis("off")
    handles, labels = axes[0].get_legend_handles_labels()
    axes[5].legend(handles, labels, loc="upper left", frameon=False, fontsize=7.2)
    axes[5].text(
        0.03,
        0.57,
        "Seed 1 morphology only\nSurface = z95 in 0.1 m y bins\ncomputed over x = 1–2 m\n\n† " + r"$U_{target}=3$ m s$^{-1}$" + " is a\nrigid-lid high-forcing sensitivity.",
        transform=axes[5].transAxes,
        va="top",
        fontsize=7.2,
    )
    for ax in axes[3:5]:
        ax.set_xlabel("Bank-normal coordinate, y (m)")
    for ax in axes[[0, 3]]:
        ax.set_ylabel("Surface elevation, z (m)")
    fig.subplots_adjust(left=0.08, right=0.995, bottom=0.10, top=0.96, hspace=0.31, wspace=0.16)
    plotted = source_table("Fig08_bank_profiles_r3", pd.DataFrame(rows))
    save_figure(
        fig,
        "Fig08_bank_profiles_r3",
        [source, plotted],
        metrics=metrics,
        note="The profiles are seed-1 z95 morphology diagnostics. They do not represent an ensemble mean, a mass balance, or free-surface overtopping.",
        scientific_status="DIAGNOSTIC_SEED1",
    )


def plot_displacement_grids():
    source, morphology = morphology_source()
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 101 * MM), sharex=True, sharey=True)
    axes = axes.ravel()
    mesh = None
    metrics = {}
    rows = []
    for index, (case, label) in enumerate(MORPH_CASES):
        ax = axes[index]
        grid = morphology[case]["displacement_grid"]
        y_edges = np.asarray(grid["y_edges_m"], dtype=float)
        z_edges = np.asarray(grid["z_edges_m"], dtype=float)
        p95 = base.array_with_nan(grid["p95_displacement_m"])
        count = np.asarray(grid["particle_count"], dtype=int)
        mask = ~np.isfinite(p95) | (count < 20)
        displayed = np.ma.masked_where(mask, np.maximum(p95, 1e-4))
        mesh = ax.pcolormesh(y_edges, z_edges, displayed, cmap="viridis", norm=LogNorm(vmin=1e-3, vmax=2.0), shading="auto")
        ax.axvline(0.60, color="white", ls="--", lw=0.75)
        ax.set_xlim(0.5, 3.0)
        ax.set_ylim(0, 0.65)
        ax.set_title(label, fontsize=7.8)
        panel_label(ax, f"({chr(97 + index)})")
        metrics[case] = {
            "max_binned_p95_cross_sectional_displacement_m": float(np.nanmax(p95)),
            "cells_above_1m": int(np.sum(p95 > 1.0)),
            "cells_masked_below_20_particles": int(np.sum(np.isfinite(p95) & (count < 20))),
            "definition": "sqrt(delta_y^2 + delta_z^2); delta_x excluded",
        }
        y_mid = 0.5 * (y_edges[:-1] + y_edges[1:])
        z_mid = 0.5 * (z_edges[:-1] + z_edges[1:])
        for row_index, z in enumerate(z_mid):
            for column_index, y in enumerate(y_mid):
                rows.append(
                    {
                        "case": case,
                        "initial_y_m": y,
                        "initial_z_m": z,
                        "p95_cross_sectional_displacement_m": p95[row_index, column_index],
                        "particle_count": count[row_index, column_index],
                        "displayed": not mask[row_index, column_index],
                    }
                )
    axes[5].axis("off")
    axes[5].text(
        0.03,
        0.88,
        r"$\Delta r_{yz}=\sqrt{\Delta y^2+\Delta z^2}$" + "\n95th percentile by initial-position bin\nseed 1; cells with n < 20 masked\n\nColour range extends to 2 m.\n† " + r"$U_{target}=3$ m s$^{-1}$" + ": rigid-lid\nhigh-forcing sensitivity.",
        transform=axes[5].transAxes,
        va="top",
        fontsize=7.2,
    )
    for ax in axes[3:5]:
        ax.set_xlabel("Initial bank-normal y (m)")
    for ax in axes[[0, 3]]:
        ax.set_ylabel("Initial elevation z (m)")
    if mesh is not None:
        cax = axes[5].inset_axes([0.06, 0.22, 0.88, 0.08])
        colorbar = fig.colorbar(mesh, cax=cax, orientation="horizontal")
        colorbar.set_label("p95 cross-sectional Δr_yz (m)", labelpad=2)
    fig.subplots_adjust(left=0.08, right=0.995, bottom=0.10, top=0.96, hspace=0.31, wspace=0.16)
    plotted = source_table("Fig09_displacement_grid_r3", pd.DataFrame(rows))
    save_figure(
        fig,
        "Fig09_displacement_grid_r3",
        [source, plotted],
        metrics=metrics,
        note="Displacement is cross-sectional sqrt(dy²+dz²), not 3-D displacement; periodic streamwise dx is intentionally excluded. Colour limits include all finite binned p95 values.",
        scientific_status="DIAGNOSTIC_SEED1",
    )


def load_matrix():
    source = DATA / "v6_matrix.npy"
    return source, np.load(source, allow_pickle=True).item()


def plot_regime_map():
    source, results = load_matrix()
    forcing_source = HPC / "flow_forcing_audit_2026-08-24.csv"
    forcing = pd.read_csv(forcing_source)
    states = ["Tf", "Tm", "Tt"]
    state_labels = ["Frozen\n−1 °C", "Nominal near-thaw\n−0.3 °C", "Thawed\nγ = 0"]
    velocities = ["U10", "U20", "U30"]
    velocity_values = {"U10": 1.0, "U15": 1.5, "U20": 2.0, "U30": 3.0}
    seeds = ("s1", "s2", "s3")
    means = np.zeros((3, 3))
    sample_sd = np.zeros((3, 3))
    raw = {}
    rows = []
    for row_index, state in enumerate(states):
        for column_index, velocity in enumerate(velocities):
            values = np.asarray([results[(state, velocity, seed)]["cross"] for seed in seeds], dtype=float)
            raw[(state, velocity)] = values
            means[row_index, column_index] = np.mean(values)
            sample_sd[row_index, column_index] = np.std(values, ddof=1)
            rows.extend(
                {"thermal_state": state, "velocity_case": velocity, "U_target_m_s": velocity_values[velocity], "seed": seed, "first_observed_toe_crossings_by_10s": value}
                for seed, value in zip(seeds, values)
            )

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(DOUBLE, 73 * MM), gridspec_kw={"width_ratios": [1.18, 1]})
    # Counts are non-negative and use a documented +1 pseudocount before log10.
    log_values = np.log10(means + 1)
    image = ax.imshow(log_values, cmap="cividis", aspect="auto", vmin=0, vmax=np.log10(np.max(means) + 1))
    for row_index, state in enumerate(states):
        for column_index, velocity in enumerate(velocities):
            values = raw[(state, velocity)]
            annotation = "0" if np.all(values == 0) else f"{means[row_index, column_index]:.1f} ± {sample_sd[row_index, column_index]:.1f}"
            color = "white" if log_values[row_index, column_index] > 2.3 else "black"
            ax.text(column_index, row_index, annotation, ha="center", va="center", fontsize=7.2, color=color)
    ax.axvspan(1.5, 2.5, facecolor="none", edgecolor=CB["red"], hatch="////", linewidth=0.8)
    ax.set_xticks(range(3), ["1", "2", "3†"])
    ax.set_yticks(range(3), state_labels)
    ax.set_xlabel(r"Forcing target, $U_{target}$ (m s$^{-1}$)")
    ax.set_title("First observed toe-line crossings by 10 s")
    panel_label(ax, "(a)")
    colorbar = fig.colorbar(image, ax=ax, pad=0.02)
    count_ticks = np.array([0, 1, 10, 100, 1000, 10000])
    colorbar.set_ticks(np.log10(count_ticks + 1), labels=[str(value) for value in count_ticks])
    colorbar.ax.set_title(r"$N_{10}$", fontsize=7.2, pad=3)

    state_specs = {
        "Tf": (CB["blue"], "o", "Frozen"),
        "Tm": (CB["orange"], "s", "Nominal\nnear-thaw"),
        "Tt": (CB["red"], "^", "Thawed"),
    }
    offsets = np.asarray([-0.035, 0.0, 0.035])
    frozen_noise_max = max(results[("Tf", velocity, seed)]["cross"] for velocity in velocities for seed in seeds)
    for state, (color, marker, label) in state_specs.items():
        available = [velocity for velocity in ("U10", "U15", "U20", "U30") if all((state, velocity, seed) in results for seed in seeds)]
        x_values, y_values = [], []
        for velocity in available:
            values = np.asarray([results[(state, velocity, seed)]["cross"] for seed in seeds], dtype=float)
            x = velocity_values[velocity]
            ax2.scatter(x + offsets, np.log10(values + 1), color=color, marker=marker, s=23, edgecolor="black", linewidth=0.35, zorder=3)
            x_values.append(x)
            y_values.append(np.log10(np.mean(values) + 1))
            if velocity == "U15":
                rows.extend(
                    {"thermal_state": state, "velocity_case": velocity, "U_target_m_s": x, "seed": seed, "first_observed_toe_crossings_by_10s": value}
                    for seed, value in zip(seeds, values)
                )
        ax2.plot(x_values, y_values, color=color, lw=1.1, label=label)
    ax2.axhspan(0, np.log10(frozen_noise_max + 1), color="0.75", alpha=0.25)
    ax2.text(1.02, np.log10(frozen_noise_max + 1) * 0.52, f"Frozen envelope: 0–{int(frozen_noise_max)}", fontsize=7.2)
    ax2.axvspan(2.92, 3.08, facecolor="none", edgecolor=CB["red"], hatch="////", linewidth=0.8)
    ax2.set_yticks(np.log10(count_ticks + 1), [str(value) for value in count_ticks])
    ax2.set_xlim(0.86, 3.15)
    ax2.set_xlabel(r"Forcing target, $U_{target}$ (m s$^{-1}$)")
    ax2.set_ylabel(r"First-crossing grains, $N_{10}$")
    ax2.set_title("Three seeds and arithmetic means")
    panel_label(ax2, "(b)")
    ax2.grid(axis="y", color="0.90", lw=0.45)
    ax2.legend(loc="upper left", frameon=False)
    clear_means = forcing.groupby("U_target_m_s").U_clear_mean_m_s.mean()
    top = ax2.twiny()
    top.set_xlim(ax2.get_xlim())
    targets = [1.0, 1.5, 2.0, 3.0]
    top.set_xticks(targets, [f"{clear_means.loc[target]:.2f}" for target in targets])
    top.set_xlabel(r"Mean clear-cell $U_x$ at 10 s (m s$^{-1}$; seed 1 audit)", fontsize=7.2, labelpad=2)
    top.tick_params(labelsize=7.2, pad=1)
    fig.text(
        0.5,
        0.012,
        r"Mean ± sample SD ($n=3$). † $U_{target}=3$ m s$^{-1}$ is a rigid-lid high-forcing sensitivity, not a field critical velocity.",
        ha="center",
        fontsize=7.2,
    )
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.23, top=0.85, wspace=0.30)
    plotted = source_table("Fig10_regime_map_r3", pd.DataFrame(rows))
    save_figure(
        fig,
        "Fig10_regime_map_r3",
        [source, forcing_source, plotted],
        metrics={"means": means, "sample_sd": sample_sd, "frozen_noise_max_grains": frozen_noise_max, "sd_definition": "sample SD, ddof=1"},
        note="Counts are first observed crossings of the toe line, not a continuous flux integral. U_target is separated from clear-cell velocity; the U=3 branch is bounded as a rigid-lid stress test.",
    )


def merged_crossing_series():
    base_path = HPC / "v62_reduced_extract.json"
    refined_path = HPC / "v62_refined_rates.json"
    series = base.load_json(base_path)["crossing_series"]
    series.update(base.load_json(refined_path)["crossing_series"])
    return [base_path, refined_path], series


def plot_capacity_scenario():
    sources, series = merged_crossing_series()
    particle_volume = 4.0 / 3.0 * np.pi * 0.0125**3
    porosity = 0.542
    solid_fraction = 1.0 - porosity
    cases = [f"bankSlope_v6_Tt_U20_s{seed}" for seed in (1, 2, 3)]
    grain_rates = np.asarray([series[case]["interval_5_10_s"]["mean_rate_grains_s"] for case in cases], dtype=float)
    q_solid = grain_rates * particle_volume
    q_bulk = q_solid / solid_fraction
    q_mean = float(np.mean(q_solid))
    q_sd = float(np.std(q_solid, ddof=1))
    q_min, q_max = float(np.min(q_solid)), float(np.max(q_solid))
    t_critical = 4.302652729911275
    q_ci_low = max(1e-12, q_mean - t_critical * q_sd / math.sqrt(3))
    q_ci_high = q_mean + t_critical * q_sd / math.sqrt(3)
    heights = (4.7, 6.0)
    total_width = (2.54, 2.86)
    hypotheses = {
        "Equal bilateral share": (total_width[0] / 2, total_width[1] / 2),
        "Single-bank-dominant": total_width,
    }

    def duration_range(retreat_range, low_q, high_q):
        return (
            retreat_range[0] * heights[0] * solid_fraction / (high_q * 3600),
            retreat_range[1] * heights[1] * solid_fraction / (low_q * 3600),
        )

    seed_ranges = {name: duration_range(target, q_min, q_max) for name, target in hypotheses.items()}
    ci_ranges = {name: duration_range(target, q_ci_low, q_ci_high) for name, target in hypotheses.items()}
    hours = np.linspace(0, 3.0, 200)
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 70 * MM), gridspec_kw={"width_ratios": [1.18, 0.9]})
    ax = axes[0]
    lower = (q_min / solid_fraction) * hours * 3600 / heights[1]
    upper = (q_max / solid_fraction) * hours * 3600 / heights[0]
    ax.fill_between(hours, lower, upper, color=CB["blue"], alpha=0.16, label="Seed × bank-height envelope")
    for height, color, linestyle in ((4.7, CB["blue"], "-"), (6.0, "0.35", "--")):
        retreat = (q_mean / solid_fraction) * hours * 3600 / height
        ax.plot(hours, retreat, color=color, ls=linestyle, lw=1.35, label=f"Mean rate; H = {height:g} m")
    ax.set_xlim(0, 3.0)
    ax.set_ylim(0, max(6.2, float(np.max(upper)) * 1.02))
    ax.set_xlabel(r"Hypothetical erosion-active duration (h yr$^{-1}$)")
    ax.set_ylabel(r"Bulk-equivalent one-bank retreat (m yr$^{-1}$)")
    ax.set_title("Capacity conversion with porosity")
    panel_label(ax, "(a)")
    ax.grid(axis="both", color="0.90", lw=0.45)
    ax.legend(loc="upper left", frameon=False, fontsize=7.2)
    ax.text(0.98, 0.04, "solid fraction = 1 − 0.542 = 0.458", transform=ax.transAxes, ha="right", fontsize=7.2)

    ax = axes[1]
    y_positions = np.arange(len(hypotheses))[::-1]
    for y, (name, target) in zip(y_positions, hypotheses.items()):
        ci_low, ci_high = ci_ranges[name]
        seed_low, seed_high = seed_ranges[name]
        ax.hlines(y, ci_low, ci_high, color="0.65", lw=2.2, label="95% t-interval propagation (n=3)" if y == y_positions[0] else None)
        ax.hlines(y, seed_low, seed_high, color=CB["blue"], lw=7.0, alpha=0.68, label="Observed seed × height range" if y == y_positions[0] else None)
        ax.plot([seed_low, seed_high], [y, y], "|", color="black", ms=9)
        ax.text(seed_high + 0.05, y, f"{seed_low:.2f}–{seed_high:.2f} h", va="center", fontsize=7.2)
    ax.set_yticks(y_positions, list(hypotheses.keys()))
    ax.set_ylim(-0.5, 1.5)
    ax.set_xlim(0, max(value[1] for value in ci_ranges.values()) * 1.13)
    ax.set_xlabel(r"Required active duration (h yr$^{-1}$)")
    ax.set_title("Two bank-allocation hypotheses")
    panel_label(ax, "(b)")
    ax.grid(axis="x", color="0.90", lw=0.45)
    ax.text(0.03, 0.58, "Width target = 2.54–2.86 m\nEqual-share target = 1.27–1.43 m per bank", transform=ax.transAxes, fontsize=7.2, va="top")
    ax.text(0.03, 0.40, "Blue thick: seed × height\nGrey thin: 95% t-interval propagation (n = 3)", transform=ax.transAxes, fontsize=7.2, va="top")

    fig.text(
        0.5,
        0.012,
        "Scenario closure only: no event-duration observations, no annual forecast, and no field validation are supplied by this conversion.",
        ha="center",
        fontsize=7.2,
        fontstyle="italic",
    )
    fig.subplots_adjust(left=0.08, right=0.985, bottom=0.20, top=0.95, wspace=0.31)
    rows = []
    for seed, rate, solid, bulk in zip((1, 2, 3), grain_rates, q_solid, q_bulk):
        rows.append({"seed": seed, "grain_rate_5_10s_grains_s": rate, "solid_volume_rate_m3_s_per_m": solid, "bulk_equivalent_rate_m3_s_per_m": bulk, "porosity": porosity})
    for name, target in hypotheses.items():
        rows.append({"hypothesis": name, "target_retreat_low_m": target[0], "target_retreat_high_m": target[1], "seed_height_duration_low_h": seed_ranges[name][0], "seed_height_duration_high_h": seed_ranges[name][1], "t95_duration_low_h": ci_ranges[name][0], "t95_duration_high_h": ci_ranges[name][1], "porosity": porosity})
    plotted = source_table("Fig11_capacity_scenario_r3", pd.DataFrame(rows))
    save_figure(
        fig,
        "Fig11_capacity_scenario_r3",
        [*sources, plotted],
        metrics={
            "porosity": porosity,
            "solid_fraction": solid_fraction,
            "grain_rates_per_s": grain_rates,
            "solid_volume_rates_m3_s_per_m": q_solid,
            "seed_height_duration_ranges_h": seed_ranges,
            "t95_propagated_duration_ranges_h": ci_ranges,
        },
        note="Solid grain volume is converted to bulk bank volume using 1/(1−porosity). Bilateral equal-share and single-bank-dominant allocations are separated; neither is asserted as observed. This scenario is not an annual forecast or field validation.",
        scientific_status="SCENARIO_ONLY",
    )


def plot_transport_timeseries():
    sources, series = merged_crossing_series()
    velocity_cases = {
        "Target = 1.0 m/s": ("U10", CB["blue"]),
        "Target = 1.5 m/s": ("U15", CB["teal"]),
        "Target = 2.0 m/s": ("U20", CB["orange"]),
        "Target = 3.0 m/s†": ("U30L", CB["red"]),
    }
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 70 * MM))
    rows = []
    metrics = {}
    for label, (velocity, color) in velocity_cases.items():
        records = [series[f"bankSlope_v6_Tt_{velocity}_s{seed}"] for seed in (1, 2, 3)]
        time_arrays = [np.asarray(record["time_s"], dtype=float) for record in records]
        count_arrays = [np.asarray(record["cumulative_first_crossings"], dtype=float) for record in records]
        for seed, time, counts in zip((1, 2, 3), time_arrays, count_arrays):
            axes[0].plot(time, counts, color=color, lw=0.65, alpha=0.38)
            rows.extend(
                {"U_label": label, "seed": seed, "time_s": t, "cumulative_first_crossings": count}
                for t, count in zip(time, counts)
            )
        if all(np.array_equal(time_arrays[0], time) for time in time_arrays[1:]):
            mean_counts = np.mean(np.vstack(count_arrays), axis=0)
            axes[0].plot(time_arrays[0], mean_counts, color=color, lw=1.55, label=label)
        intervals = {
            "0–5": np.asarray([record["interval_0_5_s"]["mean_rate_grains_s"] for record in records], dtype=float),
            "5–10": np.asarray([record["interval_5_10_s"]["mean_rate_grains_s"] for record in records], dtype=float),
        }
        if "interval_10_20_s" in records[0]:
            intervals["10–20"] = np.asarray([record["interval_10_20_s"]["mean_rate_grains_s"] for record in records], dtype=float)
        metrics[label] = {key: value for key, value in intervals.items()}
    axes[0].axvline(10, color="0.45", ls="--", lw=0.7)
    axes[0].axvspan(10, 20, color="0.85", alpha=0.25)
    axes[0].set_yscale("symlog", linthresh=1, linscale=0.8)
    axes[0].set_xlim(0, 20)
    axes[0].set_xlabel("Elapsed simulation time (s)")
    axes[0].set_ylabel("Cumulative first observed toe crossings")
    axes[0].set_title("Raw seeds (thin) and arithmetic mean (bold)")
    panel_label(axes[0], "(a)")
    axes[0].grid(axis="both", color="0.90", lw=0.45)
    axes[0].legend(loc="upper left", fontsize=7.2, frameon=False)
    axes[0].set_ylim(bottom=0)
    axes[0].text(19.7, 1.5, "Only target = 3 m/s extended to 20 s", ha="right", fontsize=7.2)

    ax = axes[1]
    x_values = {"Target = 1.0 m/s": 1.0, "Target = 1.5 m/s": 1.5, "Target = 2.0 m/s": 2.0, "Target = 3.0 m/s†": 3.0}
    interval_specs = {"0–5": ("o", -0.055), "5–10": ("s", 0.0), "10–20": ("^", 0.055)}
    for label, (_, color) in velocity_cases.items():
        for interval, values in metrics[label].items():
            marker, offset = interval_specs[interval]
            centre = x_values[label] + offset
            ax.errorbar(
                centre,
                np.mean(values),
                yerr=np.std(values, ddof=1),
                fmt=marker,
                color=color,
                markeredgecolor="black",
                markeredgewidth=0.4,
                capsize=2.5,
                ms=4.8,
                zorder=3,
            )
            ax.scatter(centre + np.asarray([-0.018, 0, 0.018]), values, marker=marker, facecolor="white", edgecolor=color, linewidth=0.9, s=17, zorder=4)
            for seed, value in zip((1, 2, 3), values):
                rows.append({"U_label": label, "seed": seed, "interval_s": interval, "interval_mean_rate_grains_s": value})
    handles = [Line2D([], [], marker=marker, color="black", linestyle="none", markerfacecolor="white", label=f"{interval} s") for interval, (marker, _) in interval_specs.items()]
    ax.set_yscale("symlog", linthresh=1, linscale=0.8)
    ax.set_xticks([1, 1.5, 2, 3], ["1.0", "1.5", "2.0", "3.0†"])
    ax.set_xlim(0.78, 3.18)
    ax.set_xlabel(r"Forcing target, $U_{target}$ (m s$^{-1}$)")
    ax.set_ylabel(r"Interval-average delivery (grains s$^{-1}$)")
    ax.set_title("Window means ± sample SD (n = 3)")
    panel_label(ax, "(b)")
    ax.grid(axis="y", color="0.90", lw=0.45)
    ax.legend(handles=handles, loc="upper center", ncol=3, frameon=False, fontsize=7.2)
    fig.text(0.5, 0.012, "† Rigid-lid high-forcing sensitivity. The forcing target is not the local clear-water velocity.", ha="center", fontsize=7.2)
    fig.subplots_adjust(left=0.08, right=0.99, bottom=0.22, top=0.95, wspace=0.28)
    plotted = source_table("FigS03_transport_time_windows_r3", pd.DataFrame(rows))
    save_figure(
        fig,
        "FigS03_transport_time_windows_r3",
        [*sources, plotted],
        metrics=metrics,
        note="Panel (a) shows all raw seed curves and their arithmetic mean; it no longer averages log10(count+1). The U=3 cases alone have the 10–20 s extension.",
    )


def plot_seed_normalization():
    matrix_source, results = load_matrix()
    series_sources, series = merged_crossing_series()
    seeds = ("s1", "s2", "s3")
    seed_colors = [CB["blue"], CB["orange"], CB["teal"]]
    source_counts = np.asarray([series[f"bankSlope_v6_Tt_U20_{seed}"]["source_particles_initial"] for seed in seeds], dtype=float)
    cases = [
        ("Tm", "U30", "Nominal\nnear-thaw\nTarget = 3†"),
        ("Tt", "U15", "Thawed\nTarget = 1.5"),
        ("Tt", "U20", "Thawed\nTarget = 2"),
        ("Tt", "U30", "Thawed\nTarget = 3†"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 65 * MM), gridspec_kw={"width_ratios": [0.78, 1.4]})
    axes[0].bar(np.arange(3), source_counts, color=seed_colors, edgecolor="black", lw=0.45)
    axes[0].set_xticks(np.arange(3), ["Seed 1", "Seed 2", "Seed 3"])
    axes[0].set_ylabel("Initial source particles\n(x = 1–2 m; y > 0.65 m)")
    axes[0].set_title("Normalization denominator")
    panel_label(axes[0], "(a)")
    axes[0].grid(axis="y", color="0.90", lw=0.45)

    ax = axes[1]
    rows = []
    metrics = {"source_particles": dict(zip(seeds, source_counts.astype(int)))}
    for case_index, (state, velocity, label) in enumerate(cases):
        raw = np.asarray([results[(state, velocity, seed)]["cross"] for seed in seeds], dtype=float)
        normalized = raw / source_counts * 10000
        ax.scatter(case_index + np.asarray([-0.08, 0, 0.08]), normalized, color=seed_colors, edgecolor="black", lw=0.4, s=27)
        ax.plot([case_index - 0.18, case_index + 0.18], [np.mean(normalized)] * 2, color="black", lw=1.05)
        metrics[label] = {
            "raw_counts": raw,
            "normalized_per_10000": normalized,
            "raw_cv": float(np.std(raw, ddof=1) / np.mean(raw)),
            "normalized_cv": float(np.std(normalized, ddof=1) / np.mean(normalized)),
        }
        for seed, denominator, count, value in zip(seeds, source_counts, raw, normalized):
            rows.append({"case": label.replace("\n", ", "), "seed": seed, "source_particles": denominator, "raw_crossings": count, "crossings_per_10000_source_particles": value})
    ax.set_xticks(np.arange(len(cases)), [label for _, _, label in cases])
    ax.set_ylabel("First crossings per 10,000 source particles")
    # Every normalized value is strictly positive; no zero is passed to the log axis.
    ax.set_yscale("log")
    ax.set_title("Seed-resolved normalized response")
    panel_label(ax, "(b)")
    ax.grid(axis="y", which="both", color="0.90", lw=0.45)
    seed_handles = [Line2D([], [], marker="o", color=color, linestyle="none", markeredgecolor="black", label=f"Seed {index}") for index, color in enumerate(seed_colors, start=1)]
    ax.legend(handles=seed_handles, loc="upper center", bbox_to_anchor=(0.62, 1.02), ncol=3, frameon=False, fontsize=7.2)
    fig.text(0.5, 0.012, "Black horizontal segment = arithmetic mean; † rigid-lid high-forcing sensitivity.", ha="center", fontsize=7.2)
    fig.subplots_adjust(left=0.09, right=0.99, bottom=0.24, top=0.95, wspace=0.28)
    plotted = source_table("FigS04_seed_normalization_r3", pd.DataFrame(rows))
    save_figure(
        fig,
        "FigS04_seed_normalization_r3",
        [matrix_source, *series_sources, plotted],
        metrics=metrics,
        note="Each seed uses its own initial source-particle denominator; the same seed packing is reused across compared thermal/velocity cases.",
    )


def plot_dod():
    source, morphology = morphology_source()
    fig, axes = plt.subplots(2, 3, figsize=(DOUBLE, 103 * MM), sharex=True, sharey=True)
    axes = axes.ravel()
    mesh = None
    metrics = {}
    rows = []
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("0.82")
    norm = TwoSlopeNorm(vmin=-0.25, vcenter=0.0, vmax=0.25)
    for index, (case, label) in enumerate(MORPH_CASES):
        ax = axes[index]
        record = morphology[case]["dod"]
        x_edges = np.asarray(record["x_edges_m"], dtype=float)
        y_edges = np.asarray(record["y_edges_m"], dtype=float)
        change = base.array_with_nan(record["initial_minus_final_z_m"])
        mesh = ax.pcolormesh(x_edges, y_edges, np.ma.masked_invalid(change), cmap=cmap, norm=norm, shading="auto")
        ax.axhline(0.60, color="black", ls="--", lw=0.7)
        ax.axvline(1.0, color="0.35", ls=":", lw=0.6)
        ax.axvline(2.0, color="0.35", ls=":", lw=0.6)
        ax.set_title(label, fontsize=7.8)
        panel_label(ax, f"({chr(97 + index)})")
        x_mid = 0.5 * (x_edges[:-1] + x_edges[1:])
        y_mid = 0.5 * (y_edges[:-1] + y_edges[1:])
        xx, yy = np.meshgrid(x_mid, y_mid)
        analysis = (xx > 1.0) & (xx < 2.0) & (yy > 0.65) & np.isfinite(change)
        metrics[case] = {
            "min_delta_z_m": float(np.nanmin(change)),
            "max_delta_z_m": float(np.nanmax(change)),
            "mean_delta_z_analysis_window_m": float(np.nanmean(change[analysis])),
            "cells_clipped_by_colour_scale": int(np.sum((change < -0.25) | (change > 0.25))),
        }
        for row_index, y in enumerate(y_mid):
            for column_index, x in enumerate(x_mid):
                rows.append({"case": case, "x_m": x, "y_m": y, "initial_minus_final_z95_m": change[row_index, column_index]})
    axes[5].axis("off")
    axes[5].text(
        0.03,
        0.88,
        "Δz = initial z95 − final z95\nRed: surface lowering\nBlue: surface raising\nGrey: no valid surface\nseed 1; x = 1–2 m bounded by dotted lines\n\nFull observed range fits ±0.25 m.\n† " + r"$U_{target}=3$ m s$^{-1}$" + " stress test.",
        transform=axes[5].transAxes,
        va="top",
        fontsize=7.2,
    )
    for ax in axes[3:5]:
        ax.set_xlabel("Flow-direction x (m)")
    for ax in axes[[0, 3]]:
        ax.set_ylabel("Bank-normal y (m)")
    if mesh is not None:
        cax = axes[5].inset_axes([0.06, 0.12, 0.88, 0.10])
        colorbar = fig.colorbar(mesh, cax=cax, orientation="horizontal")
        colorbar.set_label("Surface elevation diagnostic, Δz (m)")
    fig.subplots_adjust(left=0.08, right=0.995, bottom=0.10, top=0.96, hspace=0.31, wspace=0.16)
    plotted = source_table("FigDoD_surface_change_r3", pd.DataFrame(rows))
    save_figure(
        fig,
        "FigDoD_surface_change_r3",
        [source, plotted],
        metrics=metrics,
        note="DoD is initial-minus-final z95 and is a seed-1 surface-overlap diagnostic, not an independent sediment mass balance. The ±0.25 m colour scale contains all values.",
        scientific_status="DIAGNOSTIC_SEED1",
    )


def write_package_status():
    rows = [
        {"item": entry["stem"], "status": entry["scientific_status"], "scope_note": entry["scope_note"]}
        for entry in MANIFEST["figures"]
    ]
    rows.extend(
        [
            {"item": "Fig01_site_monitoring_map", "status": "MISSING", "scope_note": "A submission-ready site and monitoring-layout map still has to be built from geospatial/site metadata."},
            {"item": "FigS05_bedshear_diagnostics", "status": "INTERNAL_ONLY", "scope_note": "Two configurations have different artefacts and do not provide a quantitative threshold calibration."},
            {"item": "FigS06_laboratory_evidence_audit", "status": "HOLD", "scope_note": "Resolve Table 9 n=25 versus 26 values and duplicated sample ID before submission."},
            {"item": "legacy_Fig09c_particle_displacement", "status": "RETIRED", "scope_note": "Raw dx is corrupted by periodic-x crossings; use the cross-sectional displacement figure instead."},
            {"item": "legacy_Fig12_projection", "status": "RETIRED", "scope_note": "One-year DSM difference and unobserved event duration do not support a future projection."},
        ]
    )
    pd.DataFrame(rows).to_csv(OUT / "submission_figure_status.csv", index=False, encoding="utf-8-sig")


def main():
    copy_corrected_fig05()
    plot_dsm_sections()
    plot_ground_temperature()
    plot_thaw_depth()
    plot_shear_calibration()
    plot_gamma_temperature()
    plot_morphology_profiles()
    plot_displacement_grids()
    plot_regime_map()
    plot_capacity_scenario()
    plot_transport_timeseries()
    plot_seed_normalization()
    plot_dod()
    manifest_path = OUT / "figure_build_manifest_r3.json"
    manifest_path.write_text(json.dumps(MANIFEST, ensure_ascii=False, indent=2), encoding="utf-8")
    write_package_status()
    print(f"saved {manifest_path}")
    print(f"saved {OUT / 'submission_figure_status.csv'}")


if __name__ == "__main__":
    main()
