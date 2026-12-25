"""Seasonal maximum thaw depth from ground-temperature profiles (Section 2.2, 4.1).

Exact algorithm (matching ``scripts/analyze_thermal.py`` and ``max_thaw_depth_summary.csv``)
------------------------------------------------------------------------------------------
For each daily vertical temperature profile sorted by sensor depth:
1. Iterate over adjacent depth pairs ``(z_i, z_{i+1})``. Pairs containing a missing
   (NaN) reading are skipped and NOT bridged.
2. Whenever ``T_i > 0 °C`` and ``T_{i+1} <= 0 °C``, compute the linearly interpolated
   ``0 °C`` crossing depth ``d = z_i + T_i / (T_i - T_{i+1}) * (z_{i+1} - z_i)`` and update
   ``d_max = max(d_max, d)``. If ``T_i > 0 °C`` at the last pair (``i = n - 2``), extend
   ``d_max`` to ``max(d_max, z_{i+1})``.
3. Annual maximum thaw depth is the maximum of daily ``d_max`` within the year's valid
   records, reported to two decimal places (as in Figure 6 and Section 4.1).

Data-quality rules applied in the manuscript
--------------------------------------------
* Duplicate timestamps: keep first record (verified not to change annual maxima).
* QSH-3 channel-centre cable No. 5: workbook notes a cable malfunction starting
  October 2024 and anomalous 2025 readings; records after 1 October 2024 and in 2025
  are excluded (the 2024 maximum on 17 September precedes the fault).
* **Calendar-year completeness vs peak capture.** The 2020 records start on
  18 September 2020 (incomplete calendar year), although annual maxima at shoulder and
  toe occurred later (18–23 October 2020). Multi-year change comparisons in the
  abstract, results and conclusions use **complete calendar years 2021–2024**
  (QSH-3 bank toe 2.49 -> 5.21 m, QSH-4 bank toe 2.76 -> 2.91 m), and partial calendar
  years are flagged with open symbols in Figure 6.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Mapping, Sequence

import numpy as np


def active_layer_thaw_depth(depth_m: Sequence[float], temperature_c: Sequence[float]) -> float:
    """Return maximum thaw depth (m) from a single vertical temperature profile.

    Parameters
    ----------
    depth_m : sequence of float
        Sensor depths in metres below ground surface.
    temperature_c : sequence of float
        Ground temperatures in °C at corresponding depths (NaN allowed).

    Returns
    -------
    float
        Maximum linearly interpolated ``0 °C`` isotherm depth (unrounded float; round
        to 2 decimals for comparison with reported annual summary tables).
    """
    z = np.asarray(depth_m, dtype=float)
    t = np.asarray(temperature_c, dtype=float)
    if z.shape != t.shape:
        raise ValueError("depth_m and temperature_c must have identical shape")
    order = np.argsort(z, kind="stable")
    dep, val = z[order], t[order]
    dmax = 0.0
    for i in range(len(dep) - 1):
        if np.isnan(val[i]) or np.isnan(val[i + 1]) or np.isnan(dep[i]) or np.isnan(dep[i + 1]):
            continue
        if val[i] > 0.0 and val[i + 1] <= 0.0:
            f = val[i] / (val[i] - val[i + 1]) if val[i] != val[i + 1] else 0.0
            dmax = max(dmax, dep[i] + f * (dep[i + 1] - dep[i]))
        elif val[i] > 0.0 and i == len(dep) - 2:
            dmax = max(dmax, dep[i + 1])
    return float(dmax)


def daily_maximum_thaw_series(
    date_strings: Sequence[str],
    depth_m: Sequence[float],
    temperature_c: Sequence[float],
    min_valid_depths: int = 4,
    decimals: int = 2,
) -> list[dict]:
    """Aggregate sensor-level observations to daily maximum thaw depths (°C -> m).

    Parameters
    ----------
    date_strings : sequence of str
        ISO date strings ``YYYY-MM-DD`` (time part after first 10 characters is ignored).
    depth_m, temperature_c : sequences of float
        Corresponding sensor depths (m) and temperatures (°C).
    min_valid_depths : int
        Minimum non-NaN sensor readings on a day for a valid daily profile.
    decimals : int
        Rounding applied to daily thaw depths (default 2, matching summary CSVs).
    """
    buckets: dict[str, dict[float, float]] = defaultdict(dict)
    for d_str, z_val, t_val in zip(date_strings, depth_m, temperature_c):
        try:
            zf = float(z_val); tf = float(t_val)
        except (TypeError, ValueError):
            continue
        key = str(d_str)[:10]
        if np.isfinite(zf) and np.isfinite(tf):
            # First occurrence at a given depth on that date wins (duplicate-timestamp rule)
            if zf not in buckets[key]:
                buckets[key][zf] = tf
        else:
            buckets[key].setdefault(zf, float("nan"))
    out = []
    for day in sorted(buckets):
        dmap = buckets[day]
        n_valid = sum(1 for v in dmap.values() if np.isfinite(v))
        if n_valid < min_valid_depths:
            continue
        zs = sorted(dmap.keys())
        ts = [dmap[z] for z in zs]
        val = round(active_layer_thaw_depth(zs, ts), decimals)
        out.append({"date": day, "year": int(day[:4]), "max_thaw_depth_m": val})
    return out


def annual_maxima_from_daily(daily_series: Sequence[Mapping]) -> dict[int, dict]:
    """Return per-year maximum of daily thaw depths and the date on which it occurred."""
    best: dict[int, dict] = {}
    counts: dict[int, int] = defaultdict(int)
    for rec in daily_series:
        yr = int(rec["year"])
        counts[yr] += 1
        val = float(rec["max_thaw_depth_m"])
        if yr not in best or val > best[yr]["max_thaw_depth_m"]:
            best[yr] = {
                "year": yr,
                "max_thaw_depth_m": val,
                "peak_date": str(rec["date"]),
            }
    for yr, item in best.items():
        item["n_valid_days"] = counts[yr]
    return best
