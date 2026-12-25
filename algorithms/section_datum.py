"""Channel-normal cross-section width and vertical-datum sensitivity (Section 2.3, 4.1).

Definitions matching the companion manuscript
---------------------------------------------
* Reference elevation ``z_ref``: fixed per section for both survey years (retained from
  the original survey comparison: minimum elevation within +/-110 m of the original
  fixed-direction profile plus 3.0 m).
* Fixed-reference-elevation width ``W_ref``: difference between linearly interpolated
  crossings of the continuous below-reference segment nearest to ``origin_s``
  (default 0.0 m, i.e. the station-connected channel run). ``W_ref`` measures total
  channel width at one specified elevation, not natural bank-top width or the retreat
  of an individual bank.
* Near-bench vertical residual ``c_bench``: median of ``z_2023 - z_2022`` on near-bank
  bench points located 15–50 m outside both 2022 reference crossings (i.e.
  ``left22 - 50 <= s <= left22 - 15`` or ``right22 + 15 <= s <= right22 + 50``) with
  ``z_2022 > z_ref + 0.2 m`` and at least 50 valid points.
* Local near-bench alignment shifts the 2023 profile by ``-c_bench``. It quantifies how
  residual vertical-datum offsets propagate into ``W_ref`` and channel elevation
  differences ``Delta z = z_2023_aligned - z_2022``. Channel residuals are evaluated
  within ``left22 <= s <= right22``.
"""

from __future__ import annotations

from typing import Sequence

import numpy as np


def reference_crossing_width(
    distances_m: Sequence[float],
    elevations_m: Sequence[float],
    reference_m: float,
    preferred_distance_m: float = 0.0,
) -> dict | None:
    """Width of the continuous below-reference segment nearest ``preferred_distance_m``.

    Linear interpolation is used at the two boundary crossings. Returns ``None`` if
    there is no below-reference segment or either boundary crossing is out of range.
    """
    s = np.asarray(distances_m, dtype=float)
    z = np.asarray(elevations_m, dtype=float)
    valid = np.isfinite(z)
    indices = np.where(valid & (z < reference_m))[0]
    if indices.size == 0:
        return None
    groups = np.split(indices, np.where(np.diff(indices) != 1)[0] + 1)
    group = min(groups, key=lambda g: float(np.min(np.abs(s[g] - preferred_distance_m))))

    def crossing(index: int, step: int) -> float | None:
        j = index + step
        if j < 0 or j >= len(z) or not np.isfinite(z[j]):
            return None
        if (z[index] - reference_m) * (z[j] - reference_m) > 0:
            return None
        denom = z[j] - z[index]
        if denom == 0:
            return float(s[index])
        frac = (reference_m - z[index]) / denom
        return float(s[index] + frac * (s[j] - s[index]))

    left = crossing(int(group[0]), -1)
    right = crossing(int(group[-1]), 1)
    if left is None or right is None:
        return None
    return {
        "width_m": abs(right - left),
        "edge_left_m": left,
        "edge_right_m": right,
        "reference_elevation_m": float(reference_m),
    }


def near_bench_vertical_offset(
    distances_m: Sequence[float],
    z_2022_m: Sequence[float],
    z_2023_m: Sequence[float],
    left_edge_2022_m: float,
    right_edge_2022_m: float,
    reference_elevation_m: float,
    inner_offset_m: float = 15.0,
    outer_offset_m: float = 50.0,
    min_clearance_above_ref_m: float = 0.2,
    min_points: int = 50,
) -> dict:
    """Compute near-bench median vertical residual ``c_bench = median(z23 - z22)``.

    The 2023 profile is aligned locally by adding ``-c_bench`` (subtracting ``c_bench``).
    Raises ``ValueError`` if fewer than ``min_points`` valid bench points are available.
    """
    s = np.asarray(distances_m, dtype=float)
    z22 = np.asarray(z_2022_m, dtype=float)
    z23 = np.asarray(z_2023_m, dtype=float)
    dz = z23 - z22
    left_bench = (s >= left_edge_2022_m - outer_offset_m) & (s <= left_edge_2022_m - inner_offset_m)
    right_bench = (s >= right_edge_2022_m + inner_offset_m) & (s <= right_edge_2022_m + outer_offset_m)
    mask = (left_bench | right_bench) & (z22 > reference_elevation_m + min_clearance_above_ref_m) & np.isfinite(dz)
    n = int(np.count_nonzero(mask))
    if n < min_points:
        raise ValueError(f"Insufficient near-bench points ({n} < {min_points}); cannot compute robust c_bench")
    c_bench = float(np.median(dz[mask]))
    z23_aligned = z23 - c_bench
    return {
        "c_bench_m": c_bench,
        "vertical_shift_applied_m": -c_bench,
        "n_bench_points": n,
        "z_2023_aligned_m": z23_aligned.tolist(),
    }


def channel_morphology_residuals(
    distances_m: Sequence[float],
    z_2022_m: Sequence[float],
    z_2023_aligned_m: Sequence[float],
    left_edge_2022_m: float,
    right_edge_2022_m: float,
) -> dict[str, float]:
    """Median and RMSE of ``z_2023_aligned - z_2022`` inside the 2022 channel edges."""
    s = np.asarray(distances_m, dtype=float)
    z22 = np.asarray(z_2022_m, dtype=float)
    z23 = np.asarray(z_2023_aligned_m, dtype=float)
    mask = (s >= left_edge_2022_m) & (s <= right_edge_2022_m) & np.isfinite(z23 - z22)
    if np.count_nonzero(mask) == 0:
        raise ValueError("No valid channel-interior points between the supplied edges")
    res = z23[mask] - z22[mask]
    return {
        "median_delta_z_m": float(np.median(res)),
        "rmse_delta_z_m": float(np.sqrt(np.mean(res ** 2))),
        "n_channel_points": int(np.count_nonzero(mask)),
    }
