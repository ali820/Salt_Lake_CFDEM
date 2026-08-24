#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""平床起动标定分析（严谨版）
逻辑:
1. τ_b(t) = Σ f_drag_x / A_bed   —— 直接从耦合解提取床面切应力（自洽）
2. θ(t) = τ_b / ((ρp-ρw) g d)
3. 起动颗粒数 N_e(t): 相对 t=0.25s 参考帧位移>1d 的累计颗粒数
4. 准稳段(t∈[1.5,2.75]s)平均 θ 与起动速率 dN_e/dt
5. 输运率-θ 外推到 0 → θ_c，与公认 0.03~0.05 对比
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import re

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")
RHO_P, RHO_W, G, D = 2500.0, 1000.0, 9.81, 0.02
A_BED = 2.4 * 0.26          # 床面积 m²
DT_DEM = 5e-6
CASES = {"0.3": "bedShear_U03", "0.5": "bedShear_U05", "0.7": "bedShear_U07",
         "1.0": "bedShear", "1.5": "bedShear_U15"}

def read_dump(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].split("\n")[1])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def read_forces(post):
    """coupling_forces.txt: t Fx Fy Fz (流体→颗粒总力) → t, τ_b=Fx/A_bed"""
    f = post / "coupling_forces.txt"
    d = np.loadtxt(f, comments="#")
    return d[:, 0], d[:, 1] / A_BED

results = []
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))

for U, case in CASES.items():
    post = ROOT / case / "DEM" / "post"
    dumps = sorted(post.glob("dump*.liggghts_run"),
                   key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    if len(dumps) < 3:
        print(f"U={U}: 数据不足"); continue
    s_ref, d_ref = read_dump(dumps[0])       # 参考帧 t=0.25s（流场刚启动，记为潜在小偏差，文档化）
    pos0 = {int(i): (d_ref["x"][k], d_ref["z"][k]) for k, i in enumerate(d_ref["id"])}
    tf, taub = read_forces(post)
    ts, nes = [], []
    for f in dumps[1:]:
        s, d = read_dump(f)
        t = s * DT_DEM
        ne = 0
        for k, pid in enumerate(d["id"]):
            p0 = pos0.get(int(pid))
            if p0 is None:
                ne += 1; continue
            if np.hypot(d["x"][k] - p0[0], d["z"][k] - p0[1]) > D:
                ne += 1
        ts.append(t); nes.append(ne)
    ts, nes = np.array(ts), np.array(nes)
    # 准稳段床面切应力(总耦合力路径)
    mf = (tf >= 2.0) & (tf <= 3.0)
    tau_qs = taub[mf].mean()
    th_qs = tau_qs / ((RHO_P - RHO_W) * G * D)
    m = (ts >= 1.5) & (ts <= 2.75)
    rate = np.polyfit(ts[m], nes[m], 1)[0]   # 个/s
    results.append((float(U), th_qs, rate))
    ax1.plot(ts, nes, label=f"U={U} m/s (θ≈{th_qs:.3f})")
    print(f"U={U}: τ_b={tau_qs:.2f} Pa, θ_qs={th_qs:.4f}, 起动速率={rate:.1f} 个/s")

ax1.set_xlabel("t (s)"); ax1.set_ylabel("entrained particles N_e (>1d)")
ax1.legend(fontsize=7); ax1.grid(alpha=0.3)

rs = np.array(results)
ax2.plot(rs[:, 1], rs[:, 2], "o-")
# 外推 θ_c（用低输运段线性拟合）
if len(rs) >= 3:
    z = np.polyfit(rs[:, 1], rs[:, 2], 1)
    th_c = -z[1] / z[0]
    th_line = np.linspace(max(0, th_c), rs[:, 1].max(), 10)
    ax2.plot(th_line, z[0] * th_line + z[1], "k--", lw=0.8)
    ax2.axvspan(0.03, 0.05, color="g", alpha=0.15, label="literature θ_c=0.03~0.05")
    ax2.plot([th_c], [0], "r*", ms=14)
    ax2.annotate(f"θ_c(DEM)={th_c:.3f}", (th_c, 0), textcoords="offset points",
                 xytext=(8, 8), color="r")
    print(f"\n>>> DEM 床面临界 Shields 数 θ_c = {th_c:.4f}（线性外推）")
ax2.set_xlabel("Shields θ"); ax2.set_ylabel("entrainment rate (particles/s)")
ax2.legend(fontsize=8); ax2.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "bedshear_shields.png", dpi=140)
print("已保存:", OUT / "bedshear_shields.png")
