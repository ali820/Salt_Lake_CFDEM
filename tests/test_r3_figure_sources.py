import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "scripts" / "figures_v62"


class R3FigureSourceTests(unittest.TestCase):
    def test_r3_output_and_schema_are_versioned(self):
        text = (FIGURES / "make_submission_figures_r3.py").read_text(encoding="utf-8")
        self.assertIn("v62_submission_r3_2026-11-21", text)
        self.assertIn("cfdem-v62-submission-figure-build/3", text)
        self.assertIn("figure_build_manifest_r3.json", text)

    def test_no_legacy_critical_state_label_remains(self):
        text = (FIGURES / "make_submission_figures_r3.py").read_text(encoding="utf-8")
        self.assertNotIn("Critical (−0.3 °C)", text)
        self.assertNotIn('"Critical\n−0.3 °C"', text)
        self.assertIn("Nominal near-thaw", text)

    def test_scientific_audit_requires_terminology_check(self):
        text = (FIGURES / "audit_submission_figures_r3.py").read_text(encoding="utf-8")
        self.assertIn("NOMINAL-NEAR-THAW-TERMINOLOGY", text)
        self.assertIn("cfdem-v62-scientific-figure-qa/3", text)

    def test_r2_r3_comparison_checks_numeric_equivalence(self):
        text = (ROOT / "scripts" / "compare_figure_packages_r2_r3.py").read_text(encoding="utf-8")
        self.assertIn("manifest_entries_verified_across_r2_and_r3", text)
        self.assertIn("np.allclose", text)
        self.assertIn("terminology_only_change", text)


if __name__ == "__main__":
    unittest.main()
