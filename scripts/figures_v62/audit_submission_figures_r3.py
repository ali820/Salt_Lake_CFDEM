#!/usr/bin/env python3
"""Independent numerical and provenance audit for the r2 figure package."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
HPC = DATA / "hpc_reduced"
OUT = ROOT / "figures" / "v62_submission_r3_2026-11-21"
MANIFEST_PATH = OUT / "figure_build_manifest_r3.json"
REPORT_PATH = OUT / "scientific_qa_r3.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


checks: list[dict[str, object]] = []


def check(check_id: str, condition: bool, evidence):
    checks.append({"check_id": check_id, "pass": bool(condition), "evidence": evidence})


def close(actual, expected, rtol=1e-9, atol=1e-9):
    return bool(np.allclose(np.asarray(actual, dtype=float), np.asarray(expected, dtype=float), rtol=rtol, atol=atol))


manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
entries = {entry["stem"]: entry for entry in manifest["figures"]}
check("PACKAGE-FIGURE-COUNT", len(entries) == 15, {"count": len(entries), "expected": 15})

hash_mismatches = []
for entry in manifest["figures"]:
    for item in [*entry["files"].values(), *entry["sources"]]:
        path = Path(item["path"])
        if not path.exists() or sha256(path) != item["sha256"]:
            hash_mismatches.append(str(path))
check("PROVENANCE-HASHES", not hash_mismatches, {"mismatches": hash_mismatches})
check(
    "FOUR-FORMAT-EXPORTS",
    all(set(entry["files"]) == {"png", "pdf", "svg", "tiff"} for entry in manifest["figures"]),
    {"required": ["png", "pdf", "svg", "tiff"]},
)

dsm = json.loads((HPC / "uav_dsm_cross_sections_verified.json").read_text(encoding="utf-8"))
qsh3_changes = [
    float(record["top_width_change_m"])
    for record in dsm["sections"]["QSH-3"]["sections"]
    if record["top_width_change_m"] is not None
]
dsm_metrics = entries["Fig02_reference_elevation_width_QSH3_r3"]["metrics"]
check(
    "DSM-QSH3-WIDTH-RECALCULATION",
    close(dsm_metrics["valid_width_changes_m"], qsh3_changes)
    and close(dsm_metrics["mean_width_change_m"], np.mean(qsh3_changes))
    and close(dsm_metrics["sample_sd_width_change_m"], np.std(qsh3_changes, ddof=1)),
    {
        "changes_m": qsh3_changes,
        "mean_m": float(np.mean(qsh3_changes)),
        "sample_sd_m": float(np.std(qsh3_changes, ddof=1)),
        "definition": dsm_metrics["width_definition"],
    },
)
check(
    "DSM-SCOPE-BOUNDARY",
    "fixed elevation" in dsm_metrics["width_definition"].lower()
    and "horizontal coregistration" in entries["Fig02_reference_elevation_width_QSH3_r3"]["scope_note"],
    {"status": entries["Fig02_reference_elevation_width_QSH3_r3"]["scientific_status"]},
)

thermal_expected = {
    "Fig03_ground_temperature_QSH3_r3": {
        "Bank shoulder": ("2020-09-18", "2024-12-31"),
        "Bank toe": ("2020-09-18", "2024-12-31"),
        "Channel center": ("2021-04-28", "2024-10-01"),
    },
    "FigS02_ground_temperature_QSH4_r3": {
        "Bank shoulder": ("2020-09-18", "2024-12-30"),
        "Bank toe": ("2020-09-18", "2024-12-30"),
        "Channel center": ("2021-04-29", "2023-03-31"),
    },
}
thermal_actual = {}
thermal_ok = True
for stem, expected in thermal_expected.items():
    coverage = entries[stem]["metrics"]["coverage"]
    thermal_actual[stem] = {}
    for position, dates in expected.items():
        actual = (coverage[position]["valid_start"], coverage[position]["valid_end"])
        thermal_actual[stem][position] = actual
        thermal_ok &= actual == dates
check("THERMAL-NONNAN-COVERAGE", thermal_ok, thermal_actual)

thaw = pd.read_csv(OUT / "source_data" / "Fig04_thaw_depth_r3_source.csv")
thaw_ok = (
    thaw.year.max() == 2024
    and (thaw.loc[thaw.year == 2020, "record_status"] == "partial-year").all()
    and thaw.loc[(thaw.site == "QSH-3#") & (thaw.position == "Channel center") & (thaw.year == 2024), "record_status"].eq("partial-year").all()
)
check(
    "THAW-PARTIAL-YEAR-ENCODING",
    thaw_ok,
    {"rows": int(len(thaw)), "max_year": int(thaw.year.max()), "partial_rows": int((thaw.record_status == "partial-year").sum())},
)

laboratory = pd.read_csv(HPC / "laboratory_direct_shear_table9.csv")
shear_metrics = entries["Fig06_shear_calibration_r3"]["metrics"]["laboratory_table"]
duplicate_ids = laboratory.sample_id[laboratory.sample_id.duplicated(keep=False)].unique().tolist()
shear_ok = (
    len(laboratory) == 26
    and laboratory.sample_id.nunique() == 25
    and duplicate_ids == ["ZK5Y-2"]
    and close(shear_metrics["mean_kPa"], laboratory.shear_strength_kPa.mean())
    and close(shear_metrics["sample_sd_kPa"], laboratory.shear_strength_kPa.std(ddof=1))
)
check(
    "SHEAR-TABLE-AUDIT",
    shear_ok,
    {
        "numeric_entries": int(len(laboratory)),
        "unique_ids": int(laboratory.sample_id.nunique()),
        "duplicate_ids": duplicate_ids,
        "mean_kPa": float(laboratory.shear_strength_kPa.mean()),
        "sample_sd_kPa": float(laboratory.shear_strength_kPa.std(ddof=1)),
    },
)
check(
    "SHEAR-STATUS-BOUNDARY",
    entries["Fig06_shear_calibration_r3"]["scientific_status"] == "PROVISIONAL_SOURCE_RECONCILIATION_REQUIRED",
    {"status": entries["Fig06_shear_calibration_r3"]["scientific_status"]},
)

table_audit = json.loads((HPC / "test_report_table_audit.json").read_text(encoding="utf-8"))
gamma_metrics = entries["Fig07_gamma_temperature_r3"]["metrics"]
gamma_ok = (
    gamma_metrics["sample_count"] == 10
    and gamma_metrics["selected_sample_count"] == 4
    and close(gamma_metrics["gamma_minus_0p3_selected_mean_J_m3"], table_audit["unfrozen_water"]["gamma_minus_0p3_selected_mean_J_m3"], rtol=1e-6)
    and close(gamma_metrics["gamma_minus_0p3_all_mean_J_m3"], table_audit["unfrozen_water"]["gamma_minus_0p3_all_mean_J_m3"], rtol=1e-6)
)
check(
    "GAMMA-ALL-SAMPLE-AUDIT",
    gamma_ok,
    {
        "selected_mean_at_minus_0p3_J_m3": gamma_metrics["gamma_minus_0p3_selected_mean_J_m3"],
        "all_mean_at_minus_0p3_J_m3": gamma_metrics["gamma_minus_0p3_all_mean_J_m3"],
        "selected_count": gamma_metrics["selected_sample_count"],
        "all_count": gamma_metrics["sample_count"],
    },
)
matrix_builder = (ROOT / "hpc_snapshot_2026-08-24" / "scripts" / "make_bankSlope_v6_matrix.py").read_text(encoding="utf-8")
near_zero = pd.read_csv(DATA / "gamma_T_model.csv")
near_zero = near_zero.iloc[np.argsort(np.abs(near_zero.T_degC.to_numpy(dtype=float)))[:2]].sort_values("T_degC")
gamma_runtime_ok = (
    'GAMMA = {"Tf": "2.6e7", "Tm": "1.38e7", "Tt": None}' in matrix_builder
    and entries["Fig07_gamma_temperature_r3"]["scientific_status"] == "PROVISIONAL_PARAMETERIZATION"
    and gamma_metrics["max_abs_difference_rebuilt_vs_saved_selected_model_J_m3"] > 3e6
)
check(
    "GAMMA-DISCRETE-RUNTIME-BOUNDARY",
    gamma_runtime_ok,
    {
        "runtime_values": {"Tf": 2.6e7, "Tm": 1.38e7, "Tt": 0.0},
        "continuous_table_nearest_zero_rows": near_zero.to_dict(orient="records"),
        "near_zero_grid_gap_max_difference_J_m3": gamma_metrics["max_abs_difference_rebuilt_vs_saved_selected_model_J_m3"],
        "interpretation": "Existing simulations use hard-coded discrete states; the saved explanatory table should not be described as an online continuous lookup without adding an explicit T=0 row.",
    },
)

morphology = json.loads((HPC / "v62_reduced_extract.json").read_text(encoding="utf-8"))["morphology"]
displacement_metrics = entries["Fig09_displacement_grid_r3"]["metrics"]
dod_metrics = entries["FigDoD_surface_change_r3"]["metrics"]
displacement_ok = True
dod_ok = True
for case, record in morphology.items():
    p95 = np.asarray([[np.nan if value is None else value for value in row] for row in record["displacement_grid"]["p95_displacement_m"]], dtype=float)
    displacement_ok &= close(displacement_metrics[case]["max_binned_p95_cross_sectional_displacement_m"], np.nanmax(p95))
    dod = np.asarray([[np.nan if value is None else value for value in row] for row in record["dod"]["initial_minus_final_z_m"]], dtype=float)
    dod_ok &= np.nanmax(np.abs(dod)) <= 0.25 and dod_metrics[case]["cells_clipped_by_colour_scale"] == 0
check("DISPLACEMENT-YZ-DEFINITION-AND-RANGE", displacement_ok, {"definition": displacement_metrics[next(iter(displacement_metrics))]["definition"], "colour_vmax_m": 2.0})
check("DOD-NO-COLOUR-CLIPPING", dod_ok, {"colour_limits_m": [-0.25, 0.25]})

matrix = np.load(DATA / "v6_matrix.npy", allow_pickle=True).item()
states, velocities, seeds = ("Tf", "Tm", "Tt"), ("U10", "U20", "U30"), ("s1", "s2", "s3")
means = np.asarray([[
    np.mean([matrix[(state, velocity, seed)]["cross"] for seed in seeds]) for velocity in velocities
] for state in states])
sample_sd = np.asarray([[
    np.std([matrix[(state, velocity, seed)]["cross"] for seed in seeds], ddof=1) for velocity in velocities
] for state in states])
regime_metrics = entries["Fig10_regime_map_r3"]["metrics"]
frozen_max = max(matrix[("Tf", velocity, seed)]["cross"] for velocity in velocities for seed in seeds)
check(
    "REGIME-MATRIX-RECALCULATION",
    close(regime_metrics["means"], means) and close(regime_metrics["sample_sd"], sample_sd) and regime_metrics["frozen_noise_max_grains"] == frozen_max,
    {"means": means.tolist(), "sample_sd": sample_sd.tolist(), "frozen_max": frozen_max},
)

series = json.loads((HPC / "v62_reduced_extract.json").read_text(encoding="utf-8"))["crossing_series"]
series.update(json.loads((HPC / "v62_refined_rates.json").read_text(encoding="utf-8"))["crossing_series"])
grain_rates = np.asarray([series[f"bankSlope_v6_Tt_U20_s{seed}"]["interval_5_10_s"]["mean_rate_grains_s"] for seed in (1, 2, 3)], dtype=float)
particle_volume = 4 / 3 * np.pi * 0.0125**3
porosity = 0.542
solid_fraction = 1 - porosity
q_solid = grain_rates * particle_volume
q_min, q_max = np.min(q_solid), np.max(q_solid)
heights = (4.7, 6.0)
targets = {"Equal bilateral share": (2.54 / 2, 2.86 / 2), "Single-bank-dominant": (2.54, 2.86)}
seed_ranges = {
    name: [target[0] * heights[0] * solid_fraction / (q_max * 3600), target[1] * heights[1] * solid_fraction / (q_min * 3600)]
    for name, target in targets.items()
}
capacity_metrics = entries["Fig11_capacity_scenario_r3"]["metrics"]
capacity_ok = close(capacity_metrics["grain_rates_per_s"], grain_rates) and close(capacity_metrics["solid_volume_rates_m3_s_per_m"], q_solid)
for name, values in seed_ranges.items():
    capacity_ok &= close(capacity_metrics["seed_height_duration_ranges_h"][name], values)
check(
    "CAPACITY-POROSITY-AND-ALLOCATION-RECALCULATION",
    capacity_ok and close(capacity_metrics["solid_fraction"], solid_fraction),
    {"porosity": porosity, "solid_fraction": solid_fraction, "seed_height_duration_ranges_h": seed_ranges},
)
capacity_scope = entries["Fig11_capacity_scenario_r3"]["scope_note"].lower()
check(
    "CAPACITY-SCENARIO-BOUNDARY",
    entries["Fig11_capacity_scenario_r3"]["scientific_status"] == "SCENARIO_ONLY"
    and ("no annual forecast" in capacity_scope or "not an annual forecast" in capacity_scope)
    and ("field validation" in capacity_scope),
    {"status": entries["Fig11_capacity_scenario_r3"]["scientific_status"], "scope_note": capacity_scope},
)

status = pd.read_csv(OUT / "submission_figure_status.csv")
required_statuses = {
    "Fig01_site_monitoring_map": "MISSING",
    "FigS05_bedshear_diagnostics": "INTERNAL_ONLY",
    "FigS06_laboratory_evidence_audit": "HOLD",
    "legacy_Fig09c_particle_displacement": "RETIRED",
    "legacy_Fig12_projection": "RETIRED",
}
status_map = dict(zip(status.item, status.status))
check(
    "SUBMISSION-STATUS-GATES",
    all(status_map.get(item) == expected for item, expected in required_statuses.items()),
    {item: status_map.get(item) for item in required_statuses},
)

terminology_stems = [
    "Fig08_bank_profiles_r3", "Fig09_displacement_grid_r3", "Fig10_regime_map_r3",
    "FigS04_seed_normalization_r3", "FigDoD_surface_change_r3",
]
svg_texts = {stem: (OUT / f"{stem}.svg").read_text(encoding="utf-8") for stem in terminology_stems}
all_svg_text = "\n".join(path.read_text(encoding="utf-8") for path in OUT.glob("*.svg"))
critical_labels = [stem for stem, text in svg_texts.items() if "Critical" in text]
missing_nominal_labels = [stem for stem, text in svg_texts.items() if "Nominal" not in text or "near-thaw" not in text]
check(
    "NOMINAL-NEAR-THAW-TERMINOLOGY",
    not critical_labels and not missing_nominal_labels and "Critical" not in all_svg_text,
    {"critical_labels": critical_labels, "missing_nominal_labels": missing_nominal_labels},
)

failed = [item for item in checks if not item["pass"]]
report = {
    "schema": "cfdem-v62-scientific-figure-qa/3",
    "manifest": str(MANIFEST_PATH),
    "summary": {"pass": not failed, "checks": len(checks), "failed": len(failed)},
    "checks": checks,
    "important_boundary": "A passing audit verifies traced calculations and declared scope; it does not turn diagnostic or scenario figures into field validation.",
}
REPORT_PATH.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(report["summary"], ensure_ascii=False))
print(f"saved {REPORT_PATH}")
if failed:
    raise SystemExit(1)
