#!/usr/bin/env python3
"""Verify that R3 changes terminology/format metadata, not scientific values."""
import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
R2 = ROOT / "figures" / "v62_submission_r2_2026-08-24"
R3 = ROOT / "figures" / "v62_submission_r3_2026-11-21"
sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()


def canonical_text(path):
    text = path.read_text(encoding="utf-8-sig")
    text = text.replace("Critical", "Nominal near-thaw")
    text = text.replace("Nominal, near-thaw", "Nominal near-thaw")
    return re.sub(r"\s+", " ", text).strip()


def numbers(value):
    if isinstance(value, dict):
        return [item for child in value.values() for item in numbers(child)]
    if isinstance(value, list):
        return [item for child in value for item in numbers(child)]
    if isinstance(value, bool):
        return []
    if isinstance(value, (int, float)):
        return [float(value)]
    return []


m2 = json.loads((R2 / "figure_build_manifest_r2.json").read_text(encoding="utf-8"))
m3 = json.loads((R3 / "figure_build_manifest_r3.json").read_text(encoding="utf-8"))
fig2 = {item["stem"].replace("_r2", "_r3"): item for item in m2["figures"]}
fig3 = {item["stem"]: item for item in m3["figures"]}
assert set(fig2) == set(fig3) and len(fig3) == 15

manifest_entries = 0
for package, manifest in ((R2, m2), (R3, m3)):
    for figure in manifest["figures"]:
        for item in list(figure.get("files", {}).values()) + list(figure.get("sources", [])):
            path = Path(item["path"])
            assert path.is_file() and sha(path) == item["sha256"], path
            manifest_entries += 1

csv_results = []
r3_sources = sorted((R3 / "source_data").glob("*.csv"))
assert len(r3_sources) == 15
for path3 in r3_sources:
    path2 = R2 / "source_data" / path3.name.replace("_r3", "_r2")
    assert path2.is_file(), path2
    identical = sha(path2) == sha(path3)
    canonical_equal = canonical_text(path2) == canonical_text(path3)
    assert canonical_equal, path3.name
    csv_results.append({
        "r3_file": path3.name,
        "byte_identical": identical,
        "equal_after_terminology_and_whitespace_normalisation": canonical_equal,
    })

metric_results = []
for stem, entry3 in fig3.items():
    entry2 = fig2[stem]
    assert entry2["scientific_status"] == entry3["scientific_status"]
    assert entry2["scope_note"] == entry3["scope_note"]
    n2, n3 = numbers(entry2.get("metrics", {})), numbers(entry3.get("metrics", {}))
    assert len(n2) == len(n3) and np.allclose(n2, n3, rtol=1e-12, atol=1e-12), stem
    metric_results.append({"stem": stem, "numeric_metrics_equal": True, "numeric_value_count": len(n3)})

affected = [
    "Fig08_bank_profiles_r3", "Fig09_displacement_grid_r3", "Fig10_regime_map_r3",
    "FigS04_seed_normalization_r3", "FigDoD_surface_change_r3",
]
svg_texts = {stem: (R3 / f"{stem}.svg").read_text(encoding="utf-8") for stem in affected}
assert all("Nominal" in text and "near-thaw" in text for text in svg_texts.values())
assert all("Critical" not in path.read_text(encoding="utf-8") for path in R3.glob("*.svg"))

report = {
    "schema": "channel-water-r2-r3-figure-comparison/1",
    "pass": True,
    "figures_compared": len(fig3),
    "manifest_entries_verified_across_r2_and_r3": manifest_entries,
    "source_csv_files": csv_results,
    "numeric_metric_checks": metric_results,
    "terminology_only_change": True,
    "affected_terminology_figures": affected,
    "critical_labels_remaining_in_r3_svgs": 0,
    "interpretation": "Source numbers and numeric metrics are unchanged. Byte differences are limited to exports and terminology/whitespace where applicable.",
}
out = R3 / "r2_r3_comparison.json"
out.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(json.dumps({
    "pass": True, "figures": len(fig3), "manifest_entries": manifest_entries,
    "source_csv": len(csv_results),
    "byte_identical_csv": sum(item["byte_identical"] for item in csv_results),
    "terminology_only_csv": sum(not item["byte_identical"] for item in csv_results),
    "affected_figures": affected,
}))
