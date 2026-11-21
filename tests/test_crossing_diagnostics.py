import csv
import json
import tempfile
import unittest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))

import numpy as np

from extract_crossing_diagnostics import diagnose_case


def write_dump(path, step, rows):
    with path.open("w", encoding="utf-8") as handle:
        handle.write("ITEM: TIMESTEP\n")
        handle.write(f"{step}\n")
        handle.write("ITEM: NUMBER OF ATOMS\n")
        handle.write(f"{len(rows)}\n")
        handle.write("ITEM: BOX BOUNDS\n0 3\n0 3\n0 2\n")
        handle.write("ITEM: ATOMS id x y z\n")
        for row in rows:
            handle.write(" ".join(str(value) for value in row) + "\n")


class CrossingDiagnosticTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.case = Path(self.temp.name) / "bankSlope_v6_Tf_U10_s1"
        post = self.case / "DEM" / "post"
        post.mkdir(parents=True)
        initial = [
            (1, 1.5, 0.8, 0.1),
            (2, 1.1, 0.7, 0.2),
            (3, 1.4, 0.8, 0.3),
            (4, 0.5, 0.8, 0.1),
            (5, 2.5, 0.8, 0.1),
        ]
        write_dump(post / "dump00000000.liggghts_run", 0, initial)
        write_dump(post / "dump01000000.liggghts_run", 1000000, [
            (1, 1.5, 0.5, 0.05), (2, 2.8, 0.5, 0.05),
            (3, 1.4, 0.6, 0.2), (4, 0.5, 0.4, 0.05), (5, 2.5, 0.8, 0.1),
        ])
        write_dump(post / "dump02000000.liggghts_run", 2000000, [
            (1, 1.5, 0.4, 0.02), (2, 2.8, 0.4, 0.02),
            (3, 1.4, 0.5, 0.05), (4, 0.5, 0.4, 0.02), (5, 2.5, 0.8, 0.1),
        ])

    def tearDown(self):
        self.temp.cleanup()

    def test_recovers_first_events_with_time_bounds_and_origins(self):
        summary, events = diagnose_case(self.case, stride=1)
        self.assertEqual(summary["source_particles_initial"], 3)
        self.assertEqual(summary["first_crossing_count"], 3)
        self.assertEqual(summary["early_by_upper_bound_le_1s"], 0)
        self.assertEqual(summary["late_by_lower_bound_ge_5s"], 1)
        self.assertEqual(summary["initial_near_source_window_edge_count"], 1)
        by_id = {event["particle_id"]: event for event in events}
        self.assertEqual(by_id[1]["first_detection_lower_s"], 0)
        self.assertEqual(by_id[1]["first_detection_upper_s"], 5)
        self.assertEqual(by_id[3]["first_detection_lower_s"], 5)
        self.assertEqual(by_id[3]["first_detection_upper_s"], 10)
        self.assertTrue(by_id[2]["initial_near_source_window_edge"])
        self.assertNotIn(4, by_id)
        self.assertNotIn(5, by_id)

    def test_stride_retains_final_dump_and_never_double_counts(self):
        summary, events = diagnose_case(self.case, stride=2)
        self.assertEqual(summary["dump_count"], 3)
        self.assertEqual(summary["first_crossing_count"], 3)
        self.assertEqual(len({event["particle_id"] for event in events}), 3)
        self.assertTrue(all(event["first_detection_lower_s"] == 0 for event in events))
        self.assertTrue(all(event["first_detection_upper_s"] == 10 for event in events))


class MinimalDemoTests(unittest.TestCase):
    def test_demo_is_synthetic_and_executes_extractor(self):
        root = Path(__file__).resolve().parents[1]
        text = (root / "examples" / "minimal_crossing_demo" / "run_demo.py").read_text(encoding="utf-8")
        self.assertIn("extract_crossing_diagnostics.py", text)
        self.assertIn("PASS_SYNTHETIC_ANALYSIS_ONLY", text)
        self.assertIn(".demo-output", text)
        self.assertIn("not a CFD–DEM simulation", text)


if __name__ == "__main__":
    unittest.main()
