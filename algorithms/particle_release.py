"""Bank-toe particle release and delivery metrics (manuscript Section 3.5, Eqs. 11–13).

Physical definitions
--------------------
* Source set ``S``: particles initially located in the streamwise central window
  ``1 < x_{i,0} < 2 m`` and landward of the source boundary ``y_{i,0} > 0.65 m``.
* Bank-toe crossing line: ``y = 0.55 m``. Together with ``y = 0.65 m`` this brackets a
  0.1 m buffer around the bank-toe break at ``y = 0.6 m`` (flat bed for ``y < 0.6 m``,
  1V:3H inclined bank face for ``y > 0.6 m``).
* Output sampling: LIGGGHTS dumps are saved every 25,000 DEM steps (0.125 s at
  ``dt_DEM = 5 us``). First-crossing counts are evaluated on sampled output times
  ``t_k`` (default stride 2 dumps -> 0.25 s interval) considering particles present in
  the domain at ``t_k``. A particle is counted once if observed below ``y = 0.55 m``
  at any sampled ``t_k <= t`` (Eq. 11). This is non-decreasing.
* Interval mean delivery rate (Eq. 12): ``R_{a,b} = (N(b) - N(a)) / (b - a)``.
* Three-seed summary (Eq. 13): arithmetic mean and sample standard deviation
  (``ddof = 1``) across ``n_s = 3`` packing seeds. These are descriptive statistics
  across three packing realisations, not hypothesis tests.

CLI usage (LIGGGHTS ``dump*.liggghts_run`` directory)
----------------------------------------------------
    python -m algorithms.particle_release \
        --case-post-dir /path/to/case/DEM/post \
        --stride 2 --dt 5e-6 \
        --output-json crossing_summary.json
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

DT_DEM_S = 5.0e-6
STEPS_PER_DUMP_DEFAULT = 25_000
SOURCE_X_MIN_M = 1.0
SOURCE_X_MAX_M = 2.0
SOURCE_Y_MIN_M = 0.65
TOE_CROSSING_Y_M = 0.55


def source_particle_ids(
    ids: np.ndarray,
    x0: np.ndarray,
    y0: np.ndarray,
    x_range: tuple[float, float] = (SOURCE_X_MIN_M, SOURCE_X_MAX_M),
    y_min: float = SOURCE_Y_MIN_M,
) -> np.ndarray:
    """Return unique integer IDs belonging to the initial source set ``S``.

    Parameters
    ----------
    ids, x0, y0 : array_like
        Particle identifiers, initial streamwise coordinate ``x_0`` (m) and initial
        bank-normal coordinate ``y_0`` (m) at the reference (t = 0) dump.
    x_range : (x_min, x_max)
        Strict streamwise interval ``x_min < x_0 < x_max`` (default ``1 < x_0 < 2 m``).
    y_min : float
        Strict lower bank-normal bound ``y_0 > y_min`` (default ``0.65 m``).
    """
    ids_a = np.asarray(ids, dtype=np.int64)
    x_a = np.asarray(x0, dtype=float)
    y_a = np.asarray(y0, dtype=float)
    mask = (x_a > x_range[0]) & (x_a < x_range[1]) & (y_a > y_min)
    return np.unique(ids_a[mask])


def track_first_crossings(
    times_s: Sequence[float],
    positions: Iterable[tuple[np.ndarray, np.ndarray]],
    source_ids: np.ndarray,
    threshold_y_m: float = TOE_CROSSING_Y_M,
) -> np.ndarray:
    """Compute cumulative first observed crossings ``N(t)`` on sampled output times (Eq. 11).

    Parameters
    ----------
    times_s : sequence of float
        Sampled simulation times ``t_0 < t_1 < ... < t_{m-1}`` in seconds.
    positions : iterable of (ids_k, y_k)
        Particle integer IDs and bank-normal coordinates (m) observed in the domain at
        each sampled time ``t_k`` (must align one-to-one with ``times_s``).
    source_ids : array_like
        Source particle IDs returned by :func:`source_particle_ids`.
    threshold_y_m : float
        Crossing threshold in metres (default 0.55 m).

    Returns
    -------
    np.ndarray (float64, shape ``(len(times_s),)``)
        Non-decreasing cumulative counts ``N(t_k)``. Only particles currently in
        ``ids_k`` can enter the cumulative set at ``t_k``; particles that crossed and
        returned above the threshold between two sampled outputs are not counted.
    """
    t = np.asarray(times_s, dtype=float)
    pos_list = list(positions)
    if len(pos_list) != len(t):
        raise ValueError("times_s and positions must have the same length")
    source_set = set(int(v) for v in np.asarray(source_ids, dtype=np.int64).tolist())
    seen: set[int] = set()
    counts = np.zeros(len(t), dtype=float)
    for k, (ids_k, y_k) in enumerate(pos_list):
        ids_arr = np.asarray(ids_k, dtype=np.int64)
        y_arr = np.asarray(y_k, dtype=float)
        crossed_mask = (y_arr < threshold_y_m)
        for pid in ids_arr[crossed_mask].tolist():
            if int(pid) in source_set:
                seen.add(int(pid))
        counts[k] = len(seen)
    if np.any(np.diff(counts) < 0):
        raise AssertionError("Cumulative first-crossing counts must be non-decreasing")
    return counts


def interval_mean_rate(
    times_s: Sequence[float],
    cumulative_counts: Sequence[float],
    a_s: float,
    b_s: float,
) -> float:
    """Mean crossing rate between times ``a_s`` and ``b_s`` (grains s^-1, Eq. 12).

    Uses the nearest sampled output times to ``a_s`` and ``b_s`` (matching the
    project's deterministic time-window convention: ``t_k`` at 0.25 s spacing makes
    integer-second window bounds exact):

        R_{a,b} = [N(t_{i1}) - N(t_{i0})] / (t_{i1} - t_{i0}),
        t_{i0} = argmin |t - a|,  t_{i1} = argmin |t - b|.

    Raises ``ValueError`` if ``b_s <= a_s`` or if the selected samples coincide.
    """
    if b_s <= a_s:
        raise ValueError("Window end b_s must be strictly greater than start a_s")
    t = np.asarray(times_s, dtype=float)
    n = np.asarray(cumulative_counts, dtype=float)
    if t.shape != n.shape or t.size < 2:
        raise ValueError("times_s and cumulative_counts must be 1-D arrays of equal length >= 2")
    i0 = int(np.argmin(np.abs(t - a_s)))
    i1 = int(np.argmin(np.abs(t - b_s)))
    dt = float(t[i1] - t[i0])
    if dt <= 0.0:
        raise ValueError("Selected sample times do not bracket a positive duration")
    return float((n[i1] - n[i0]) / dt)


def summarise_seed_counts(values: Sequence[float]) -> dict[str, float]:
    """Return arithmetic mean and sample standard deviation (``ddof=1``, Eq. 13)."""
    v = np.asarray(list(values), dtype=float)
    if v.ndim != 1 or v.size < 2:
        raise ValueError("Need at least two seed values for sample standard deviation")
    return {
        "n_seeds": int(v.size),
        "mean": float(np.mean(v)),
        "sample_sd": float(np.std(v, ddof=1)),
    }


def normalised_per_source(values: Sequence[float], source_initial: Sequence[float]) -> np.ndarray:
    """Per-seed first crossings normalised to 10,000 initial source particles."""
    v = np.asarray(values, dtype=float)
    s0 = np.asarray(source_initial, dtype=float)
    if v.shape != s0.shape or np.any(s0 <= 0):
        raise ValueError("values and positive source_initial must have identical shape")
    return v / s0 * 10_000.0


def read_liggghts_dump_columns(path: Path, columns: tuple[str, ...] = ("id", "x", "y")) -> dict[str, np.ndarray]:
    """Read selected named columns from a single LIGGGHTS text ``dump`` snapshot."""
    header: list[str] | None = None
    skiprows: int | None = None
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line_no, line in enumerate(fh):
            if line.startswith("ITEM: ATOMS"):
                header = line.split()[2:]
                skiprows = line_no + 1
                break
    if header is None or skiprows is None:
        raise ValueError(f"ATOMS header not found in {path}")
    idx = [header.index(c) for c in columns]
    arr = np.loadtxt(path, skiprows=skiprows, usecols=idx, ndmin=2)
    return {col: arr[:, j] for j, col in enumerate(columns)}


def _dump_step(path: Path) -> int:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        first = fh.readline()
        second = fh.readline()
    if not first.startswith("ITEM: TIMESTEP"):
        raise ValueError(f"Expected TIMESTEP header in {path}: {first!r}")
    return int(second.strip())


def analyse_dump_directory(
    case_post_dir: Path | str,
    stride: int = 2,
    dt_dem_s: float = DT_DEM_S,
    threshold_y_m: float = TOE_CROSSING_Y_M,
    max_time_s: float | None = None,
) -> dict:
    """Compute first-crossing series for one LIGGGHTS ``DEM/post`` directory.

    Parameters
    ----------
    case_post_dir : path
        Directory containing ``dump*.liggghts_run`` files (sorted numerically by step).
    stride : int
        Sub-sampling stride over sorted dumps (default ``2``: 0.125 s dump interval ->
        0.25 s evaluation interval).
    dt_dem_s : float
        DEM integration time step (default ``5e-6 s``).
    max_time_s : float, optional
        If given, truncate sampled series after the last sampled ``t_k <= max_time_s``.
    """
    if stride < 1:
        raise ValueError("stride must be >= 1")
    post = Path(case_post_dir)
    dumps = sorted(
        [p for p in post.glob("dump*.liggghts_run") if re.search(r"dump\.?(\d+)", p.name)],
        key=lambda p: int(re.search(r"dump\.?(\d+)", p.name).group(1)),
    )
    if len(dumps) < 2:
        raise FileNotFoundError(f"Need >= 2 dumps in {post}, found {len(dumps)}")
    first_ids, first_x, first_y = [], [], []
    # Read (id, x, y) in one pass
    arr = read_liggghts_dump_columns(dumps[0], ("id", "x", "y"))
    src_ids = source_particle_ids(arr["id"], arr["x"], arr["y"])
    step0 = _dump_step(dumps[0])

    idx = list(range(0, len(dumps), stride))
    if idx[-1] != len(dumps) - 1:
        idx.append(len(dumps) - 1)

    times: list[float] = []
    pos: list[tuple[np.ndarray, np.ndarray]] = []
    for k in idx:
        data = read_liggghts_dump_columns(dumps[k], ("id", "y"))
        t_k = (int(_dump_step(dumps[k])) - int(step0)) * dt_dem_s
        if max_time_s is not None and t_k > max_time_s + 1e-9:
            continue
        times.append(round(t_k, 9))
        pos.append((data["id"], data["y"]))

    n_t = track_first_crossings(times, pos, src_ids, threshold_y_m=threshold_y_m)
    result = {
        "n_dumps_total": len(dumps),
        "sample_stride_dumps": stride,
        "effective_interval_s": stride * 25_000 * dt_dem_s,
        "dt_dem_s": dt_dem_s,
        "source_particles_initial": int(len(src_ids)),
        "time_s": times,
        "cumulative_first_crossings": n_t.astype(int).tolist(),
    }
    if times[-1] >= 10.0 - 1e-6:
        result["mean_rate_0_5_s_grains_per_s"] = interval_mean_rate(times, n_t, 0.0, 5.0)
        result["mean_rate_5_10_s_grains_per_s"] = interval_mean_rate(times, n_t, 5.0, 10.0)
    if times[-1] >= 20.0 - 1e-6:
        result["mean_rate_10_20_s_grains_per_s"] = interval_mean_rate(times, n_t, 10.0, 20.0)
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Compute first observed bank-toe crossings from LIGGGHTS dumps.")
    parser.add_argument("--case-post-dir", type=Path, required=True, help="Path to a case's DEM/post directory")
    parser.add_argument("--stride", type=int, default=2, help="Dump stride (2 = 0.25 s sampling for 0.125 s dumps)")
    parser.add_argument("--dt", type=float, default=DT_DEM_S, help="DEM timestep in seconds (default 5e-6)")
    parser.add_argument("--output-json", type=Path, required=True, help="Output JSON path")
    args = parser.parse_args(argv)
    summary = analyse_dump_directory(args.case_post_dir, stride=args.stride, dt_dem_s=args.dt)
    args.output_json.parent.mkdir(parents=True, exist_ok=True)
    args.output_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote {args.output_json}: N(t_end={summary['time_s'][-1]:.2f} s) = {summary['cumulative_first_crossings'][-1]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
