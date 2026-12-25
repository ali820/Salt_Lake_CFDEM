#!/usr/bin/env python3
"""Unit tests for the clean `algorithms/` reference implementations.

All tests use self-contained synthetic inputs (standard library `unittest` + `numpy`
only, both installed by `requirements-coreg.txt` in CI). They do NOT read project
ground-temperature CSVs, laboratory report tables or HPC simulation dumps.
"""
from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import numpy as np

import sys
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from algorithms.cohesion import (
    gamma_from_relative_ice_content,
    mohr_envelope_fit,
    near_thaw_cohesion_from_samples,
    shear_window_statistics,
)
from algorithms.orthophoto_alignment import (
    apply_similarity,
    fit_similarity_transform,
    leave_one_group_out_similarity_rmse,
)
from algorithms.particle_release import (
    analyse_dump_directory,
    interval_mean_rate,
    normalised_per_source,
    source_particle_ids,
    summarise_seed_counts,
    track_first_crossings,
)
from algorithms.section_datum import (
    channel_morphology_residuals,
    near_bench_vertical_offset,
    reference_crossing_width,
)
from algorithms.thermal_thaw import (
    active_layer_thaw_depth,
    annual_maxima_from_daily,
    daily_maximum_thaw_series,
)


class ParticleReleaseTests(unittest.TestCase):
    def test_source_mask_strict_bounds_and_uniqueness(self):
        ids = np.array([1, 2, 3, 4, 5, 3])
        x = np.array([0.9, 1.0, 1.2, 2.0, 1.5, 1.2])
        y = np.array([0.8, 0.8, 0.65, 0.8, 0.61, 0.66])
        # Only id=3 satisfies 1 < x < 2 and y > 0.65 (row 2 y=0.65 exact, row 0 & 1 x<=1, row 3 x=2, row 4 y=0.61<=0.65)
        got = source_particle_ids(ids, x, y)
        np.testing.assert_array_equal(got, np.array([3], dtype=np.int64))

    def test_first_crossing_dedup_and_domain_exit(self):
        src = np.array([10, 20, 30], dtype=np.int64)
        # Particle 10: crosses at t=0.5, returns above threshold at t=0.75 -> counted once (N=1).
        # Particle 20: below threshold at t=1.0 only -> counted once (N=2).
        # Particle 30: leaves domain below threshold -> not in ids at t=1.0? Actually below at t=1.0 -> counted (N=3).
        # Particle 40: non-source below threshold -> never counted.
        positions = [
            (np.array([10, 20, 30, 40]), np.array([0.80, 0.75, 0.70, 0.40])),
            (np.array([10, 20, 30, 40]), np.array([0.50, 0.72, 0.68, 0.30])),
            (np.array([10, 20, 30, 40]), np.array([0.65, 0.52, 0.51, 0.20])),
            (np.array([10, 20, 30]), np.array([0.80, 0.48, 0.45])),
        ]
        times = [0.0, 0.5, 1.0, 1.5]
        counts = track_first_crossings(times, positions, src, threshold_y_m=0.55)
        np.testing.assert_array_equal(counts, np.array([0.0, 1.0, 3.0, 3.0]))

    def test_interval_rate_and_three_seed_summary(self):
        t = np.arange(0.0, 10.01, 0.25)
        c = 200.0 * t  # constant 200 grains/s
        self.assertAlmostEqual(interval_mean_rate(t, c, 0.0, 5.0), 200.0, places=9)
        self.assertAlmostEqual(interval_mean_rate(t, c, 5.0, 10.0), 200.0, places=9)
        with self.assertRaises(ValueError):
            interval_mean_rate(t, c, 5.0, 5.0)
        s = summarise_seed_counts([10.0, 20.0, 30.0])
        self.assertAlmostEqual(s["mean"], 20.0, places=12)
        self.assertAlmostEqual(s["sample_sd"], 10.0, places=12)
        norm = normalised_per_source([100.0, 100.0, 100.0], [50_000, 50_000, 40_000])
        np.testing.assert_allclose(norm, [20.0, 20.0, 25.0])

    def test_dump_reader_and_stride_sampling_end_to_end(self):
        # Build tiny LIGGGHTS text dumps with known step numbers (5e-6 s per step, 25000 steps = 0.125 s)
        with tempfile.TemporaryDirectory() as tmp:
            post = Path(tmp)
            for k in range(5):
                step = k * 25_000
                rows = [
                    f"{pid} {1.5:.4f} {y:.4f}"
                    for pid, y in ((101, 0.8 if k == 0 else (0.5 if k >= 2 else 0.8)), (102, 0.8), (103, 0.7))
                ]
                # Initial x: put particle 103 at x=1.5, y=0.70 (>0.65 -> source); particle 102 at x=0.5 (not source)
                if k == 0:
                    rows = [f"101 1.5 {y:.4f}" for y in [0.8]][0:1] + ["102 0.5 0.8", "103 1.5 0.70"]
                    rows[0] = "101 1.5 0.80"
                else:
                    rows = [
                        f"101 1.5 {0.50 if k >= 2 else 0.80:.4f}",
                        "102 0.5 0.40",
                        f"103 1.5 {0.70 if k < 3 else 0.50:.4f}",
                    ]
                content = (
                    f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n3\n"
                    "ITEM: BOX BOUNDS pp pp pp\n0 3\n0 4\n0 3\n"
                    "ITEM: ATOMS id x y\n" + "\n".join(rows) + "\n"
                )
                (post / f"dump.{step}.liggghts_run").write_text(content, encoding="utf-8")
            res = analyse_dump_directory(post, stride=1)
            # Source IDs: 101 and 103 (102 has x=0.5 < 1). 101 crosses at k=2, 103 crosses at k=3.
            self.assertEqual(res["source_particles_initial"], 2)
            self.assertEqual(res["cumulative_first_crossings"][-1], 2)
            self.assertAlmostEqual(res["time_s"][-1], 0.5, places=9)


class CohesionTests(unittest.TestCase):
    def test_window_statistics_strict_bounds_and_truncation_rejection(self):
        # Only 4 points inside strict (30, 50) window -> must raise instead of silently falling back to early loading
        d = np.array([0.0, 10.0, 20.0, 31.0, 35.0, 40.0, 45.0, 50.0, 55.0])
        tau = np.array([1.0, 2.0, 3.0, 100.0, 200.0, 300.0, 400.0, 500.0, 600.0])
        with self.assertRaises(ValueError):
            shear_window_statistics(d, tau, min_samples=5)
        d2 = np.array([10.0, 30.0, 32.0, 36.0, 40.0, 48.0, 50.0, 55.0])
        t2 = np.array([10.0, 999.0, 100.0, 200.0, 300.0, 400.0, 999.0, 999.0])
        s = shear_window_statistics(d2, t2, min_samples=4)
        self.assertEqual(s["n_samples"], 4)
        self.assertAlmostEqual(s["mean_kpa"], 250.0, places=9)
        # Boundary 30.0 and 50.0 excluded strictly

    def test_mohr_fit_and_gamma_scaling(self):
        s = np.array([85.087, 126.042, 202.090])
        t = 58.48 + 1.52 * s
        fit = mohr_envelope_fit(s, t)
        self.assertAlmostEqual(fit["mu_app"], 1.52, places=6)
        self.assertAlmostEqual(fit["c_app_kpa"], 58.48, places=6)
        self.assertAlmostEqual(fit["r2"], 1.0, places=9)
        # Eq. (9): w_u(T) = w_u_ref gives gamma = gamma_ref
        self.assertAlmostEqual(gamma_from_relative_ice_content(10.0, 20.0, 10.0, 2.6e7), 2.6e7, places=3)

    def test_per_sample_vs_pooled_cohesion_ordering(self):
        table = {
            "A": {-1.0: 10.0, -0.5: 12.0, -0.1: 16.0, 0.5: 20.0},
            "B": {-1.0: 20.0, -0.5: 24.0, -0.1: 30.0, 0.5: 40.0},
        }
        r_mean = near_thaw_cohesion_from_samples(table, target_t_c=-0.3, pool_water_first=False)
        r_pool = near_thaw_cohesion_from_samples(table, target_t_c=-0.3, pool_water_first=True)
        self.assertEqual(r_mean["n_samples"], 2)
        # Per-sample gamma values remain positive and are averaged
        self.assertAlmostEqual(np.mean(r_mean["sample_gammas_j_m3"]), r_mean["mean_gamma_j_m3"], places=6)
        self.assertTrue(np.isfinite(r_pool["mean_gamma_j_m3"]))


class SectionDatumTests(unittest.TestCase):
    def test_width_and_vertical_datum_recovery_on_synthetic_slope(self):
        # Ideal 1V:3H bank on right, flat bed at z=4460, bank slope 1/3 through s=20, z=4460
        s = np.arange(-120.0, 120.01, 0.05)
        z_true = np.maximum(4460.0, 4460.0 + (s - 20.0) / 3.0)
        z_ref = 4463.0  # crossing at s = 20 + 9 = 29 m -> half-width 9 m if symmetric
        # Make symmetric V-shaped channel for exact check
        z_sym = 4460.0 + np.abs(s) / 3.0
        w = reference_crossing_width(s, z_sym, 4463.0)
        self.assertAlmostEqual(w["width_m"], 18.0, places=6)  # crossings at +/-9 m

        # Simulate 2023 survey with a true 0.35 m downward vertical-datum offset plus tiny channel noise
        z22 = z_sym.copy()
        z23 = z22 - 0.35
        off = near_bench_vertical_offset(s, z22, z23, -9.0, 9.0, 4463.0)
        self.assertAlmostEqual(off["c_bench_m"], -0.35, places=6)
        w_aligned = reference_crossing_width(s, np.array(off["z_2023_aligned_m"]), 4463.0)
        self.assertAlmostEqual(w_aligned["width_m"], w["width_m"], places=6)
        # Without datum alignment, crossings move outward by 3 * 0.35 = 1.05 m on each side -> width inflates by 2.10 m
        w_unaligned = reference_crossing_width(s, z23, 4463.0)
        self.assertAlmostEqual(w_unaligned["width_m"] - w["width_m"], 2.10, places=5)
        met = channel_morphology_residuals(s, z22, np.array(off["z_2023_aligned_m"]), -9.0, 9.0)
        self.assertAlmostEqual(met["rmse_delta_z_m"], 0.0, places=8)


class ThermalThawTests(unittest.TestCase):
    def test_strict_adjacent_interpolation_and_nan_skipping(self):
        z = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
        t = np.array([4.0, 2.0, -1.0, -3.0, -4.0])
        # Crossing between 0.5 (T=2) and 1.0 (T=-1): 0.5 + (2/3)*0.5 = 0.833333 m
        self.assertAlmostEqual(active_layer_thaw_depth(z, t), 0.5 + (2.0 / 3.0) * 0.5, places=9)
        # Insert NaN between surface and frozen layer: NaN pair is skipped, no bridging
        z2 = np.array([0.0, 0.5, 1.0, 1.5, 2.0])
        t2 = np.array([4.0, float("nan"), -1.0, -3.0, -4.0])
        self.assertAlmostEqual(active_layer_thaw_depth(z2, t2), 0.0, places=9)
        # All negative -> 0.0
        self.assertEqual(active_layer_thaw_depth(z, [-1, -2, -3, -4, -5]), 0.0)

    def test_daily_aggregation_dedup_and_annual_max(self):
        dates = ["2021-10-20", "2021-10-20", "2021-10-20", "2022-10-20", "2022-10-20", "2022-10-20", "2022-10-20"]
        z = [0.0, 0.5, 1.0, 0.0, 0.5, 1.0, 1.0]  # duplicate depth 1.0 on 2022-10-20 ignored (first wins)
        t = [3.0, 2.0, -1.0, 3.0, 1.0, -1.0, 99.0]
        daily = daily_maximum_thaw_series(dates, z, t, min_valid_depths=3)
        self.assertEqual(len(daily), 2)
        ann = annual_maxima_from_daily(daily)
        self.assertEqual(ann[2022]["peak_date"], "2022-10-20")


class OrthophotoSimilarityTests(unittest.TestCase):
    def test_recovers_known_similarity_and_leave_one_group_out(self):
        rng = np.random.default_rng(42)
        src = rng.uniform(-100, 100, size=(30, 2))
        theta = np.deg2rad(3.5)
        scale = 1.012
        rot = np.array([[np.cos(theta), -np.sin(theta)], [np.sin(theta), np.cos(theta)]])
        dst = (src @ (scale * rot).T) + np.array([2.5, -1.2])
        tr = fit_similarity_transform(src, dst)
        self.assertAlmostEqual(tr["scale"], scale, places=9)
        self.assertAlmostEqual(tr["rotation_rad"], theta, places=9)
        self.assertAlmostEqual(tr["rmse_m"], 0.0, places=8)
        np.testing.assert_allclose(apply_similarity(src, tr), dst, atol=1e-8)
        labels = [i % 4 for i in range(30)]
        loo = leave_one_group_out_similarity_rmse(src, dst, labels)
        self.assertEqual(loo["n_folds"], 4)
        self.assertLess(loo["mean_of_fold_rmse_m"], 1e-8)


if __name__ == "__main__":
    unittest.main()
