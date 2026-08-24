#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""bedShearP_v6 输运率法 θ_c 标定 (低流速细扫)
metric: q_s = 末段(后半程)颗粒平均 x 向位移速率 → 单位宽体积输运率
        q_s [m²/s] = (<Δx>/Δt) × 床层固相体积 / (Lx·Ly)  [全部颗粒参与近似]
θ_c: q_s-θ 拟合 q_s ∝ (θ-θ_c)^1.5 (MPM 型), 外推 q_s→0
依赖: 各算例已 reconstructPar (-noLagrangian)
"""
import numpy as np, re
from pathlib import Path

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")
RHO, DRHO, G, D = 1000.0, 1500.0, 9.81, 0.02
DT = 5e-6
NZ, NY, NX = 18, 4, 46
LX, LY = 3.0, 0.26
CASES = {0.3: "bedShearP_v6_U03", 0.5: "bedShearP_v6_U05", 0.7: "bedShearP_v6_U07",
         0.9: "bedShearP_v6_U09", 1.0: "bedShearP_v6_U10", 1.2: "bedShearP_v6_U12",
         1.5: "bedShearP_v6_U15", 2.0: "bedShearP_v6_U20", 2.5: "bedShearP_v6_U25",
         3.0: "bedShearP_v6_U30"}
VP = 4/3*np.pi*0.01**3

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    blk = txt[1]
    step = int(blk.strip().split("\n")[0])
    header = [l for l in blk.split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = blk.split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def ustar(cfd):
    ts = sorted([d for d in cfd.iterdir() if d.name[0].isdigit() and (d/"U").exists()],
                key=lambda p: float(p.name))
    txt = open(ts[-1]/"U").read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s+\d+\s*\((.*?)\)\s*;", txt, re.S)
    vals = re.findall(r"\(([^)]+)\)", m.group(1))
    U = np.array([v.split() for v in vals], dtype=float)
    Um = U.reshape(NZ, NY, NX, 3)[:, :, :, 0].mean(axis=(1, 2))
    z = (np.arange(NZ) + 0.5) * 1.2 / NZ
    m2 = (z > 0.2) & (z < 0.7)
    a, b = np.polyfit(np.log(z[m2]), Um[m2], 1)
    return 0.41 * a

print(f"{'Ubar':>5} {'u*':>7} {'θ':>7} {'q_s(m²/s)':>11} {'<vx>_bed(m/s)':>13}")
rows = []
for U, case in sorted(CASES.items()):
    post = ROOT/case/"DEM"/"post"
    ds = sorted(post.glob("dump*.liggghts_run"),
                key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    if len(ds) < 4:
        print(f"{U:>5}  [dump 不足]"); continue
    # 后半程平均 x 位移速率 (周期域: x 不回卷, 直接差分)
    sA, dA = rd(ds[len(ds)//2]); sB, dB = rd(ds[-1])
    iA = {int(i): k for k, i in enumerate(dA["id"])}
    dxs, vs = [], []
    for k, pid in enumerate(dB["id"]):
        j = iA.get(int(pid))
        if j is not None:
            dxs.append(dB["x"][k] - dA["x"][j]); vs.append(VP)
    dt = (sB - sA) * DT
    vbar = np.mean(dxs) / dt
    qs = vbar * np.sum(vs) / (LX * LY)
    us = ustar(ROOT/case/"CFD")
    th = RHO*us**2 / (DRHO*G*D)
    print(f"{U:>5} {us:>7.4f} {th:>7.3f} {qs:>11.3e} {vbar:>13.4f}")
    rows.append((U, us, th, qs))

arr = np.array(rows)
np.savetxt(OUT/"bedShearP_v6_transport.csv", arr, delimiter=",",
           header="Ubar,ustar,theta,qs_m2_per_s", comments="")
# MPM 型拟合 θ_c: qs^(2/3) 对 θ 线性, 截距即 θ_c
ok = arr[:, 3] > 0
x, y = arr[ok, 2], arr[ok, 3]**(2/3)
a, b = np.polyfit(x, y, 1)
th_c = -b/a
print(f"\nMPM 型外推: θ_c ≈ {th_c:.4f}  (qs ∝ (θ-θ_c)^1.5, R² 见下)")
pred = a*x + b
r2 = 1 - ((y-pred)**2).sum()/((y-y.mean())**2).sum()
print(f"R²={r2:.3f}; 文献粗颗粒 θ_c≈0.03~0.05")
print(f"已存 {OUT/'bedShearP_v6_transport.csv'}")
