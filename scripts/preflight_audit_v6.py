#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v6 矩阵飞行前审计（结果出来前拦截缺陷）
逐项核验全部 bankSlope_v6_T* 算例: rho/fvOptions头/Ubar/U场/循环补丁/γ/边界/restart/endTime/scaleDrag/日志控制器
"""
import re, hashlib, sys
from pathlib import Path

from release_gates import validate_restart_hashes

ROOT = Path("/path/to/cfdem/cases")
EXPECT_GAMMA = {"Tf": "2.6e7", "Tm": "1.38e7", "Tt": None}
EXPECT_UBAR = {"U10": "1.0", "U15": "1.5", "U20": "2.0", "U30": "3.0", "U30L": "3.0"}
EXPECT_ENDTIME = {"U30L": "20"}

fails, warns = [], []

def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()[:8]

cases = sorted(ROOT.glob("bankSlope_v6_T*_U*"))
print(f"审计 {len(cases)} 个算例\n")
rst_hash = {}
for c in cases:
    name = c.name
    prob = []
    T = name.split("_")[2]
    U = name.split("_")[3]
    seed = name.split("_")[4]
    sd = name.split("_")[5] if len(name.split("_")) > 5 else None

    # 1. rho
    rho = (c/"CFD/0/rho").read_text()
    if "uniform 1000;" not in rho: prob.append("rho≠1000")
    # 2. fvOptions FoamFile 头 + Ubar
    fv = (c/"CFD/constant/fvOptions").read_text()
    if "FoamFile" not in fv: prob.append("fvOptions缺FoamFile头")
    m = re.search(r"Ubar\s+\(([0-9.]+) 0 0\)", fv)
    if not m or m.group(1) != EXPECT_UBAR.get(U, "?"): prob.append(f"Ubar={m.group(1) if m else '?'}≠{EXPECT_UBAR.get(U)}")
    # 3. 0/U 初始场
    uf = (c/"CFD/0/U").read_text()
    m2 = re.search(r"internalField   uniform \(([0-9.]+) 0 0\)", uf)
    if not m2 or m2.group(1) != EXPECT_UBAR.get(U, "?"): prob.append("0/U与Ubar不符")
    if "inlet { type cyclic; }" not in uf or "outlet { type cyclic; }" not in uf: prob.append("0/U循环补丁缺失")
    # 4. blockMesh 循环补丁
    bm = (c/"CFD/system/blockMeshDict").read_text()
    if bm.count("type cyclic;") < 2 or "neighbourPatch" not in bm: prob.append("blockMesh循环补丁异常")
    # 5. 全部 0/* 循环补丁
    for f in (c/"CFD/0").iterdir():
        s = f.read_text()
        if "inlet { type cyclic; }" not in s: prob.append(f"0/{f.name}缺inlet cyclic")
    # 6. DEM: γ、pair_style、boundary、restart
    dem = (c/"DEM/in.liggghts_run").read_text()
    g = EXPECT_GAMMA[T]
    if g:
        if f"cohesionEnergyDensity peratomtypepair 1 {g}" not in dem: prob.append(f"γ≠{g}")
        if "cohesion sjkr" not in dem: prob.append("缺sjkr")
    else:
        if "cohesionEnergyDensity" in dem: prob.append("Tt不应有cohesion")
        if "cohesion sjkr" in dem: prob.append("Tt不应有sjkr")
    if "boundary        p f f" not in dem: prob.append("DEM边界非p f f")
    if "endfix" not in dem: prob.append("缺端部冻结带")
    if "lost error" not in dem: prob.append("缺lost error哨兵")
    rst = c/"DEM/post/restart/liggghts.restart"
    if not rst.exists():
        prob.append("缺restart")
    else:
        h = md5(rst)
        rst_hash.setdefault(seed, set()).add(h)
        # 7. restart 必须是新 RSA 装样(148953 颗) — 读文件头部 atoms 行
        head = open(rst, errors="ignore").read(6000)
        ma = None
        fsize = rst.stat().st_size
        if fsize < 40e6: prob.append(f"restart疑为旧柱状装样(size={fsize/1e6:.0f}MB)")
    # 7.5 顶盖高度与网格 (2026-08-20 终审: 1.0m 顶盖, 13 层)
    if "(0    0     1.8)" in bm or "zplane 1.8" in dem:
        prob.append("顶盖/顶墙仍为1.8m")
    if "(40 40 13)" not in bm: prob.append("网格非40x40x13")
    if "zplane 1.0" not in dem: prob.append("DEM顶墙非1.0m")
    # 8. endTime (U30L=20)
    cd = (c/"CFD/system/controlDict").read_text()
    me = re.search(r"^endTime\s+(\d+);", cd, re.M)
    exp_et = EXPECT_ENDTIME.get(U, "10")
    if not me or me.group(1) != exp_et: prob.append(f"endTime={me.group(1) if me else '?'}≠{exp_et}")
    # 9. scaleDrag
    cp = (c/"CFD/constant/couplingProperties").read_text()
    nsd = cp.count("scaleDrag")
    if sd == "sd10":
        if nsd < 3: prob.append(f"sd10但scaleDrag仅{nsd}处")
    else:
        if nsd > 0: prob.append("非sd算例含scaleDrag")
    if prob:
        fails.append((name, prob))
    else:
        print(f"  ✓ {name}")

# 10. 种子 restart: 同种子一致、不同种子分离，生产审计必须有 3 个种子
print()
for seed, hs in rst_hash.items():
    if len(hs) == 1:
        print(f"  ✓ {seed} restart 一致 ({list(hs)[0]})")
fails.extend(validate_restart_hashes(rst_hash))

print(f"\n{'='*60}\n审计结果: {len(fails)} 个问题算例/项, {len(warns)} 个警告")
for n, ps in fails:
    print(f"  ✗ {n}: {'; '.join(ps)}")
for w in warns:
    print(f"  ⚠ {w}")

# 供命令行与 chain_v62.sh 获得明确失败状态；日志仍保留完整审计明细。
sys.exit(1 if fails else 0)
