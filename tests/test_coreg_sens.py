#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import unittest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import numpy as np
import rasterio
from scipy.ndimage import map_coordinates

from coreg_sens import OUTPUT_QA, OUTPUT_RESULTS, nuth_kaab


class NuthKaabTests(unittest.TestCase):
    def test_recovers_known_slope_displacement(self):
        n = 201
        coords = np.arange(n, dtype=float) * 0.12
        xx, yy = np.meshgrid(coords, coords)
        z22 = np.sin(0.25 * xx) + np.cos(0.20 * yy) + 0.05 * xx
        gy, gx = np.gradient(z22, 0.12)
        slope = np.hypot(gx, gy)
        aspect = np.arctan2(-gx, -gy)
        expected_a, expected_b, offset = 2.0, np.pi / 6, 0.25
        z23a = z22 + expected_a * np.cos(aspect - expected_b) * slope + offset
        transform = rasterio.Affine(0.12, 0, 0, 0, 0.12, 0)

        result = nuth_kaab(coords, coords, z22, coords, coords, z23a, transform)

        self.assertIsNotNone(result)
        self.assertAlmostEqual(result["shift_m"], expected_a, places=7)
        self.assertAlmostEqual(result["dir_from_north_rad"], expected_b, places=7)
        self.assertAlmostEqual(result["dx"], expected_a * np.sin(expected_b), places=7)
        self.assertAlmostEqual(result["dy"], expected_a * np.cos(expected_b), places=7)
        self.assertLess(result["rmse"], 1e-8)

    def test_recovers_actual_terrain_translation(self):
        n = 201
        coords = np.arange(n, dtype=float) * 0.12
        xx, yy = np.meshgrid(coords, coords)
        z22 = np.sin(0.25 * xx) + np.cos(0.20 * yy) + 0.05 * xx
        expected_dx, expected_dy = 0.6, -0.45
        rows, cols = np.mgrid[0:n, 0:n]
        z23a = map_coordinates(z22, [rows - expected_dy / 0.12, cols - expected_dx / 0.12],
                               order=1, mode="constant", cval=np.nan)
        transform = rasterio.Affine(0.12, 0, 0, 0, 0.12, 0)

        result = nuth_kaab(coords, coords, z22, coords, coords, z23a, transform)

        self.assertIsNotNone(result)
        self.assertAlmostEqual(result["dx"], expected_dx, delta=0.03)
        self.assertAlmostEqual(result["dy"], expected_dy, delta=0.03)
        self.assertAlmostEqual(result["shift_m"], np.hypot(expected_dx, expected_dy), delta=0.03)
        self.assertLess(result["rmse"], 0.02)

    def test_corrected_outputs_preserve_legacy_results(self):
        self.assertTrue(OUTPUT_RESULTS.name.endswith("_nkfix.json"))
        self.assertTrue(OUTPUT_QA.name.endswith("_nkfix.png"))


if __name__ == "__main__":
    unittest.main()
