#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Lightweight, standard-library tests for the repository release gates."""

import ast
import re
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = REPO_ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))

from release_gates import (  # noqa: E402
    CORE_GROUPS,
    OPTIONAL_GROUPS,
    SEEDS,
    matrix_completeness_errors,
    validate_restart_hashes,
)


def source(name):
    return (SCRIPTS / name).read_text(encoding="utf-8")


def parsed(name):
    return ast.parse(source(name), filename=name)


def complete_core_results():
    return {
        (T, U, seed): {"cross": 1.0}
        for T, U in CORE_GROUPS
        for seed in SEEDS
    }


class FigureOutputGateTests(unittest.TestCase):
    def test_v5b_fig11_is_legacy_polluted_and_warns(self):
        tree = parsed("make_Fig211.py")
        save_names = [
            node.args[1].value
            for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "save"
            and len(node.args) >= 2
            and isinstance(node.args[1], ast.Constant)
        ]
        self.assertEqual(save_names.count("Fig2_DSM_sections"), 1)
        self.assertEqual(
            save_names.count("Fig11_validation_legacy_polluted_v5b"), 1
        )
        self.assertNotIn("Fig11_validation", save_names)

        warning_calls = [
            node for node in ast.walk(tree)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "warn"
        ]
        self.assertTrue(warning_calls)
        warning_text = " ".join(
            node.value
            for call in warning_calls
            for node in ast.walk(call)
            if isinstance(node, ast.Constant) and isinstance(node.value, str)
        )
        self.assertIn("polluted v5b", warning_text)
        self.assertIn("legacy", warning_text)

    def test_scale_drag_diagnostic_is_explicitly_multi_force(self):
        text = source("make_bankSlope_v6_matrix.py")
        self.assertIn('for fm in ("DiFeliceDrag", "gradPForce", "viscForce"):', text)
        self.assertIn("not a drag-only perturbation", text)


class SubmissionGateTests(unittest.TestCase):
    def test_sbatch_failure_is_visible_and_stops_chain(self):
        text = source("chain_v62.sh")
        self.assertNotRegex(text, r"sbatch[^\n]*>\s*/dev/null")
        self.assertNotRegex(text, r"sbatch[^\n]*\|\|\s*(true|:)")
        match = re.search(
            r'if ! sbatch --export=CASE="\$name"[^\n]*; then(.*?)\n\s*fi',
            text,
            re.S,
        )
        self.assertIsNotNone(match, "sbatch must be guarded by an explicit branch")
        failure_branch = match.group(1)
        self.assertIn(">&2", failure_branch)
        self.assertIn("exit 1", failure_branch)

    def test_watchdog_does_not_report_failed_analysis_as_complete(self):
        text = source("watch_v6_final.sh")
        match = re.search(
            r"if ! python3 scripts/analyze_v6_matrix\.py[^\n]*; then(.*?)\n\s*fi",
            text,
            re.S,
        )
        self.assertIsNotNone(match, "analysis must be guarded by an explicit branch")
        failure_branch = match.group(1)
        self.assertIn("分析失败", failure_branch)
        self.assertIn("exit 1", failure_branch)


class RestartGateTests(unittest.TestCase):
    def test_three_consistent_distinct_seeds_pass(self):
        failures = validate_restart_hashes(
            {"s1": {"hash-a"}, "s2": {"hash-b"}, "s3": {"hash-c"}}
        )
        self.assertEqual(failures, [])

    def test_same_seed_still_requires_one_consistent_hash(self):
        failures = validate_restart_hashes(
            {"s1": {"hash-a", "hash-a2"}, "s2": {"hash-b"}, "s3": {"hash-c"}}
        )
        self.assertIn("seed s1", {name for name, _ in failures})

    def test_different_seeds_cannot_share_restart_hash(self):
        failures = validate_restart_hashes(
            {"s1": {"shared"}, "s2": {"shared"}, "s3": {"hash-c"}}
        )
        by_name = dict(failures)
        self.assertIn("restart shared", by_name)
        self.assertIn("不同种子", by_name["restart shared"][0])

    def test_production_seed_count_is_a_failure(self):
        for rst_hash in (
            {"s1": {"hash-a"}, "s2": {"hash-b"}},
            {"s1": {"a"}, "s2": {"b"}, "s3": {"c"}, "s4": {"d"}},
        ):
            with self.subTest(seed_count=len(rst_hash)):
                failures = validate_restart_hashes(rst_hash)
                by_name = dict(failures)
                self.assertIn("seed count", by_name)
                self.assertIn("生产审计", by_name["seed count"][0])

    def test_preflight_uses_failures_and_nonzero_exit(self):
        text = source("preflight_audit_v6.py")
        self.assertIn("fails.extend(validate_restart_hashes(rst_hash))", text)
        self.assertIn("sys.exit(1 if fails else 0)", text)
        self.assertNotIn('warns.append(f"种子数', text)


class RegistrationLogTests(unittest.TestCase):
    def test_logged_search_matches_actual_radius_and_step(self):
        text = source("analyze_twobank.py")
        tree = ast.parse(text)
        constants = {}
        for node in tree.body:
            if isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant):
                for target in node.targets:
                    if isinstance(target, ast.Name):
                        constants[target.id] = node.value.value
        self.assertEqual(constants["SEARCH_RADIUS_M"], 5.0)
        self.assertEqual(constants["SEARCH_STEP_M"], 0.5)
        self.assertEqual(
            text.count("np.arange(-SEARCH_RADIUS_M, SEARCH_RADIUS_M + 0.01, SEARCH_STEP_M)"),
            2,
        )
        self.assertIn("搜索±{SEARCH_RADIUS_M:g}m, 步长{SEARCH_STEP_M:g}m", text)
        self.assertNotIn("搜索±2m, 步长0.2m", text)


class MatrixGateTests(unittest.TestCase):
    def test_expected_core_and_optional_groups_match_generators(self):
        self.assertEqual(len(CORE_GROUPS), 9)
        self.assertEqual(
            set(CORE_GROUPS),
            {
                (T, U)
                for T in ("Tf", "Tm", "Tt")
                for U in ("U10", "U20", "U30")
            },
        )
        self.assertEqual(OPTIONAL_GROUPS, (("Tt", "U15"), ("Tt", "U30L")))

    def test_complete_core_allows_wholly_absent_optional_groups(self):
        self.assertEqual(matrix_completeness_errors(complete_core_results()), [])

    def test_missing_or_incomplete_core_group_fails(self):
        for missing in (("s1",), ("s2", "s3")):
            results = complete_core_results()
            for seed in missing:
                del results[("Tf", "U10", seed)]
            with self.subTest(missing=missing):
                errors = matrix_completeness_errors(results)
                self.assertEqual(len(errors), 1)
                self.assertIn("核心工况 Tf/U10", errors[0])

    def test_complete_optional_groups_are_valid_but_partial_groups_fail(self):
        results = complete_core_results()
        for T, U in OPTIONAL_GROUPS:
            for seed in SEEDS:
                results[(T, U, seed)] = {"cross": 1.0}
        self.assertEqual(matrix_completeness_errors(results), [])

        del results[("Tt", "U15", "s3")]
        errors = matrix_completeness_errors(results)
        self.assertEqual(len(errors), 1)
        self.assertIn("可选工况 Tt/U15", errors[0])
        self.assertIn("s3", errors[0])

    def test_single_seed_sd10_is_independent_not_a_seed_substitute(self):
        results = complete_core_results()
        results[("Tt", "U20", "sd10")] = {"cross": 1.0}
        results[("Tf", "U20", "sd10")] = {"cross": 1.0}
        self.assertEqual(matrix_completeness_errors(results), [])

        del results[("Tt", "U20", "s2")]
        errors = matrix_completeness_errors(results)
        self.assertEqual(len(errors), 1)
        self.assertIn("核心工况 Tt/U20", errors[0])

    def test_analyzer_checks_gate_before_saving_or_summarizing(self):
        tree = parsed("analyze_v6_matrix.py")
        main = next(
            node for node in tree.body
            if isinstance(node, ast.FunctionDef) and node.name == "main"
        )
        gate_line = next(
            node.lineno for node in ast.walk(main)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Name)
            and node.func.id == "matrix_completeness_errors"
        )
        save_line = next(
            node.lineno for node in ast.walk(main)
            if isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "save"
        )
        self.assertLess(gate_line, save_line)
        self.assertIn("return 1", source("analyze_v6_matrix.py"))


if __name__ == "__main__":
    unittest.main()
