#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""bedShearP_v6 (rho=1000) Shields 标定分析
1. u* 从 CFD 末态 U(z) 对数律拟合 → τ_b = ρu*² → θ
2. 起动颗粒数 N_e: 末态 vs 初态位移 > 1d 的颗粒数
3. N_e-θ 关系 → θ_c 估计
输出: data/analysis_output/bedShearP_v6_shields.csv + 终端报告
"""
import numpy as np, re
from pathlib import Path

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")
RHO, DRHO, G, D = 1000.0, 1500.0, 9.81, 0.02
DT = 5e-6
NZ, NY, NX = 18, 4, 46
CASES = {1.0: "bedShearP_v6_U10", 1.5: "bedShearP_v6_U15", 2.0: "bedShearP_v6_U20",
         2.5: "bedShearP_v6_U25", 3.0: "bedShearP_v6_U30"}

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    blk = txt[1]
    step = int(blk.strip().split("\n")[0])
    header = [l for l in blk.split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = blk.split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def ustar(casedir):
    """从 reconstructPar 后的末态 U 场拟合; 需要先 reconstructPar (集群env)"""
    cfd = ROOT / casedir / "CFD"
    ts = sorted([d for d in cfd.iterdir() if d.name[0].isdigit() and (d/"U").exists()],
                key=lambda p: float(p.name))
    if not ts:
        return None
    txt = open(ts[-1]/"U").read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s+\d+\s*\((.*?)\)\s*;", txt, re.S)
    vals = re.findall(r"\(([^)]+)\)", m.group(1))
    U = np.array([v.split() for v in vals], dtype=float)
    Um = U.reshape(NZ, NY, NX, 3)[:, :, :, 0].mean(axis=(1, 2))
    z = (np.arange(NZ) + 0.5) * 1.2 / NZ
    # 对数律段 z∈[0.2,0.7]: U = (u*/κ)ln z + b
    m2 = (z > 0.2) & (z < 0.7)
    if m2.sum() < 3:
        return None
    a, b = np.polyfit(np.log(z[m2]), Um[m2], 1)
    us = 0.41 * a
    return us, Um

print(f"{'Ubar':>5} {'u*(m/s)':>8} {'τ_b(Pa)':>8} {'θ':>7} {'N_e(>1d)':>9} {'末态时速率/10⁵步':>14}")
rows = []
for U, case in CASES.items():
    post = ROOT / case / "DEM" / "post"
    ds = sorted(post.glob("dump*.liggghts_run"),
                key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    s0, d0 = rd(ds[0]); s1, d1 = rd(ds[-1])
    i0 = {int(i): k for k, i in enumerate(d0["id"])}
    disp = []
    for k, pid in enumerate(d1["id"]):
        if int(pid) in i0:
            j = i0[int(pid)]
            disp.append(np.linalg.norm([d1["x"][k]-d0["x"][j], d1["y"][k]-d0["y"][j], d1["z"][k]-d0["z"][j]]))
    disp = np.array(disp)
    Ne = (disp > D).sum()
    # 末段速率: 最后两帧间位移>1d 增量近似
    r = ustar(case)
    if r:
        us, Um = r
        tau = RHO * us**2
        th = tau / (DRHO * G * D)
        print(f"{U:>5} {us:>8.4f} {tau:>8.2f} {th:>7.3f} {Ne:>9d}")
        rows.append((U, us, tau, th, Ne))
    else:
        print(f"{U:>5}   [无reconstruct数据] N_e={Ne}")
        rows.append((U, np.nan, np.nan, np.nan, Ne))

arr = np.array(rows)
OUT.mkdir(exist_ok=True)
np.savetxt(OUT/"bedShearP_v6_shields.csv", arr, delimiter=",",
           header="Ubar,ustar,tau_b,theta,N_entrained", comments="")
print(f"\n已存 {OUT/'bedShearP_v6_shields.csv'}")
