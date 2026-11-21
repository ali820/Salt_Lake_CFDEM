#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成 bankSlope_v6 全矩阵: 3 热态 × 3 流速 × 3 种子 + 2 个 scaleDrag 敏感性
用法: python3 make_bankSlope_v6_matrix.py  (init restart 就绪后执行)
"""
import re, shutil, subprocess
from pathlib import Path

ROOT = Path("/path/to/cfdem/cases")
TPL = ROOT / "bankSlope_v6_template"
GAMMA = {"Tf": "2.6e7", "Tm": "1.38e7", "Tt": None}  # Tt=无黏聚
UBAR = {"U10": 1.0, "U20": 2.0, "U30": 3.0}
SEEDS = ["s1", "s2", "s3"]

def build(case, T, U, seed, scaleDrag=None):
    c = ROOT / case
    if c.exists():
        shutil.rmtree(c)
    (c / "CFD").mkdir(parents=True)
    (c / "DEM" / "post" / "restart").mkdir(parents=True)
    for d in ("0", "constant", "system"):
        shutil.copytree(TPL / "CFD" / d, c / "CFD" / d)
    shutil.rmtree(c / "CFD" / "constant" / "polyMesh", ignore_errors=True)
    shutil.copy(TPL / "DEM" / "in.liggghts_run", c / "DEM/")
    shutil.copy(TPL / "Allrun.sh", c)
    rst = ROOT / f"bankSlope_v6_init_{seed}" / "DEM" / "post" / "restart" / "liggghts.restart"
    assert rst.exists(), f"缺 restart: {rst}"
    shutil.copy(rst, c / "DEM" / "post" / "restart" / "liggghts.restart")
    # Ubar + 初始 U
    p = c / "CFD" / "constant" / "fvOptions"
    s = p.read_text()
    p.write_text(re.sub(r"Ubar\s+\([0-9.]+ 0 0\)", f"Ubar            ({UBAR[U]} 0 0)", s))
    p = c / "CFD" / "0" / "U"
    s = p.read_text()
    p.write_text(re.sub(r"internalField   uniform \([0-9.]+ 0 0\)",
                        f"internalField   uniform ({UBAR[U]} 0 0)", s))
    # 黏聚
    p = c / "DEM" / "in.liggghts_run"
    s = p.read_text()
    if GAMMA[T]:
        s = s.replace("fix             m7 all property/global coefficientRollingFriction peratomtypepair 1 0.07",
                      f"fix             m7 all property/global coefficientRollingFriction peratomtypepair 1 0.07\n"
                      f"fix             m6 all property/global cohesionEnergyDensity peratomtypepair 1 {GAMMA[T]}")
        s = s.replace("pair_style      gran model hertz tangential history rolling_friction epsd2",
                      "pair_style      gran model hertz tangential history cohesion sjkr rolling_friction epsd2")
    p.write_text(s)
    # Multi-force sensitivity: scaleDrag is inserted into DiFeliceDrag,
    # gradPForce and viscForce together; this is not a drag-only perturbation.
    if scaleDrag:
        p = c / "CFD" / "constant" / "couplingProperties"
        s = p.read_text()
        for fm in ("DiFeliceDrag", "gradPForce", "viscForce"):
            s = re.sub(rf"({fm}Props\s*\{{\s*interpolation true;)\s*\}}",
                       rf"\1\n    scaleDrag {scaleDrag};\n}}", s)
        p.write_text(s)
    return c

cases = []
for T in ("Tf", "Tm", "Tt"):
    for U in ("U10", "U20", "U30"):
        for sd in SEEDS:
            case = f"bankSlope_v6_{T}_{U}_{sd}"
            build(case, T, U, sd)
            cases.append(case)
# scaleDrag=10 combined-force sensitivity: Tt/Tf @ U20, single seed s1
for T in ("Tt", "Tf"):
    case = f"bankSlope_v6_{T}_U20_s1_sd10"
    build(case, T, "U20", "s1", scaleDrag=10)
    cases.append(case)

print(f"已生成 {len(cases)} 个算例")
sub = input("提交全部? [y/N] ")
if sub.strip().lower() == "y":
    for case in cases:
        r = subprocess.run(["sbatch", f"--export=CASE={case}",
                            "/path/to/cfdem/scripts/run_bankSlope_v6.slurm"],
                           capture_output=True, text=True)
        print(case, r.stdout.strip())
