#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Standard-library validation policies shared by the v6 release gates."""

SEEDS = ("s1", "s2", "s3")
THERMAL_STATES = ("Tf", "Tm", "Tt")
CORE_GROUPS = tuple(
    (T, U) for T in THERMAL_STATES for U in ("U10", "U20", "U30")
)
# chain_v62.sh adds these complete three-seed sensitivity groups for Tt only.
# They may be absent as a whole, but a partially available group is not a
# valid three-seed summary.
OPTIONAL_GROUPS = (("Tt", "U15"), ("Tt", "U30L"))


def validate_restart_hashes(rst_hash, required_seed_count=3):
    """Return preflight failures for seed consistency and seed separation.

    rst_hash maps a seed label to all restart hashes observed for that seed.
    The same seed must have exactly one hash, distinct seeds must not share a
    hash, and a production audit must contain exactly three seeds.
    """
    failures = []
    hash_seeds = {}
    for seed, hashes in sorted(rst_hash.items()):
        if len(hashes) != 1:
            failures.append((
                f"seed {seed}",
                [f"restart 不一致: {sorted(hashes)}"],
            ))
        for restart_hash in hashes:
            hash_seeds.setdefault(restart_hash, set()).add(seed)

    for restart_hash, seeds in sorted(hash_seeds.items()):
        if len(seeds) > 1:
            failures.append((
                f"restart {restart_hash}",
                ["不同种子共用 restart: " + ", ".join(sorted(seeds))],
            ))

    if len(rst_hash) != required_seed_count:
        failures.append((
            "seed count",
            [f"生产审计种子数≠{required_seed_count}: {sorted(rst_hash)}"],
        ))
    return failures


def matrix_completeness_errors(results):
    """Return errors for incomplete core or partially present optional groups.

    results only needs to support membership tests with (T, U, seed) keys.
    Single-seed scaleDrag entries (for example seed key sd10) are independent
    sensitivity results and never substitute for a missing seed.
    """
    errors = []
    for T, U in CORE_GROUPS:
        missing = [seed for seed in SEEDS if (T, U, seed) not in results]
        if missing:
            errors.append(
                f"核心工况 {T}/{U} 缺失或无效种子: {', '.join(missing)}"
            )

    for T, U in OPTIONAL_GROUPS:
        present = [seed for seed in SEEDS if (T, U, seed) in results]
        if present and len(present) != len(SEEDS):
            missing = [seed for seed in SEEDS if (T, U, seed) not in results]
            errors.append(
                f"可选工况 {T}/{U} 仅部分存在，缺失或无效种子: "
                f"{', '.join(missing)}"
            )
    return errors
