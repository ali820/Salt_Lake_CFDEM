#!/usr/bin/env python3
"""Read-only per-particle toe-crossing diagnostics for frozen/low-count cases."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

DT = 5.0e-6
DEFAULT_CASES = [f"bankSlope_v6_Tf_{u}_s{s}" for u in ("U10", "U20", "U30") for s in (1, 2, 3)]
DEFAULT_CASES += [f"bankSlope_v6_Tt_U10_s{s}" for s in (1, 2, 3)]


def dump_step(path):
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        if not handle.readline().startswith("ITEM: TIMESTEP"):
            raise ValueError(f"Unexpected dump header: {path}")
        return int(handle.readline().strip())


def dump_columns(path, wanted):
    header = None
    skiprows = None
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line_number, line in enumerate(handle):
            if line.startswith("ITEM: ATOMS"):
                header = line.split()[2:]
                skiprows = line_number + 1
                break
    if header is None:
        raise ValueError(f"No ATOMS header: {path}")
    missing = [name for name in wanted if name not in header]
    if missing:
        raise ValueError(f"Missing columns {missing} in {path}")
    indices = [header.index(name) for name in wanted]
    values = np.loadtxt(path, skiprows=skiprows, usecols=indices, ndmin=2)
    return {name: values[:, i] for i, name in enumerate(wanted)}


def ordered_dumps(case):
    post = case / "DEM" / "post"
    dumps = list(post.glob("dump*.liggghts_run"))
    return sorted(dumps, key=dump_step)


def selected_indices(count, stride):
    if stride < 1:
        raise ValueError("stride must be >= 1")
    return sorted(set(range(0, count, stride)) | {count - 1})


def diagnose_case(case, stride=8, domain_length=3.0, near_window_edge_m=0.100001):
    dumps = ordered_dumps(case)
    if len(dumps) < 2:
        raise FileNotFoundError(f"Need at least two dumps: {case}")
    first = dump_columns(dumps[0], ("id", "x", "y", "z"))
    source_mask = ((first["y"] > 0.65) & (first["x"] > 1.0)
                   & (first["x"] < domain_length - 1.0))
    source_ids = first["id"][source_mask].astype(np.int64)
    initial = {
        int(pid): (float(first["x"][i]), float(first["y"][i]), float(first["z"][i]))
        for i, pid in enumerate(first["id"].astype(np.int64)) if pid in set(source_ids)
    }
    step0 = dump_step(dumps[0])
    seen = set()
    events = []
    previous_time = 0.0
    total_last = 0
    for dump_index in selected_indices(len(dumps), stride):
        path = dumps[dump_index]
        data = dump_columns(path, ("id", "x", "y", "z"))
        ids = data["id"].astype(np.int64)
        time_s = (dump_step(path) - step0) * DT
        crossed_ids = ids[(data["y"] < 0.55) & np.isin(ids, source_ids)]
        new_ids = sorted(int(pid) for pid in crossed_ids if int(pid) not in seen)
        row_for_id = {int(pid): i for i, pid in enumerate(ids)}
        for pid in new_ids:
            i = row_for_id[pid]
            x0, y0, z0 = initial[pid]
            events.append({
                "case": case.name, "particle_id": pid,
                "first_detection_lower_s": previous_time,
                "first_detection_upper_s": time_s,
                "detection_dump_index": dump_index,
                "initial_x_m": x0, "initial_y_m": y0, "initial_z_m": z0,
                "initial_distance_to_domain_end_m": min(x0, domain_length - x0),
                "initial_distance_to_source_window_edge_m": min(x0 - 1.0, domain_length - 1.0 - x0),
                "initial_near_source_window_edge": min(x0 - 1.0, domain_length - 1.0 - x0) <= near_window_edge_m,
                "detected_x_m": float(data["x"][i]), "detected_y_m": float(data["y"][i]),
                "detected_z_m": float(data["z"][i]),
                "sample_stride_dumps": stride,
            })
        seen.update(new_ids)
        previous_time = time_s
        total_last = len(ids)
    summary = {
        "case": case.name, "dump_count": len(dumps), "sample_stride_dumps": stride,
        "source_particles_initial": len(source_ids), "total_particles_first": len(first["id"]),
        "total_particles_last": total_last, "first_crossing_count": len(events),
        "early_by_upper_bound_le_1s": sum(e["first_detection_upper_s"] <= 1.0 for e in events),
        "late_by_lower_bound_ge_5s": sum(e["first_detection_lower_s"] >= 5.0 for e in events),
        "initial_near_source_window_edge_count": sum(e["initial_near_source_window_edge"] for e in events),
        "initial_near_source_window_edge_fraction": (sum(e["initial_near_source_window_edge"] for e in events) / len(events)) if events else None,
        "time_sampling_note": "A first crossing lies between the previous and current sampled dumps; bounds are not exact crossing times.",
        "interpretation_limit": "Positions and timing diagnose candidates only; they do not by themselves prove numerical artefact or physical entrainment.",
    }
    return summary, events


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--case", action="append", dest="cases", help="Case name; repeat to override defaults")
    parser.add_argument("--stride", type=int, default=8)
    args = parser.parse_args()
    cases = args.cases or DEFAULT_CASES
    args.output.mkdir(parents=True, exist_ok=True)
    summaries = []
    events = []
    for name in cases:
        summary, case_events = diagnose_case(args.cases_root / name, stride=args.stride)
        summaries.append(summary)
        events.extend(case_events)
    for name, rows in (("crossing_diagnostics_summary.csv", summaries), ("crossing_diagnostics_events.csv", events)):
        if not rows:
            raise RuntimeError(f"No rows generated for {name}")
        with (args.output / name).open("w", encoding="utf-8-sig", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    manifest = {
        "schema": "channel-water-crossing-diagnostics/1",
        "cases_root": str(args.cases_root), "cases": cases, "stride": args.stride,
        "summary_rows": len(summaries), "event_rows": len(events),
        "source_projects_read_only": True,
        "interpretation_limit": "Candidate diagnostics, not an automatic numerical/physical classification.",
    }
    (args.output / "crossing_diagnostics_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest))


if __name__ == "__main__":
    main()
