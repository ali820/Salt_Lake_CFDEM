#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v3 工况矩阵分析: 9 算例侵蚀统计 + 机理相图(Fig.10) + 三温度对比(Fig.8)"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import re

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")
D = 0.02
VEL = {"10": 1.0, "20": 2.0, "30": 3.0}
GAM = {"f": 5.0e7, "m": 2.65e7, "t": 0.0}
TLBL = {"f": "-1°C frozen", "m": "-0.3°C critical", "t": "thawed"}

def stats(case):
    post = ROOT / case / "DEM" / "post"
    dumps = sorted(post.glob("dump*.liggghts_run"),
                   key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    if not dumps:
        return None
    def rd(f):
        txt = open(f).read().split("ITEM: TIMESTEP")
        header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
        rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
        data = np.array([r.split() for r in rows if r.strip()], dtype=float)
        return {n: data[:, i] for i, n in enumerate(header)}
    d0, d1 = rd(dumps[0]), rd(dumps[-1])
    pos0 = {int(i): (d0["x"][k], d0["z"][k]) for k, i in enumerate(d0["id"])}
    # 后 2/3 时段的起动（排除初期调整）: 用中间帧作参考
    dmid = rd(dumps[len(dumps) // 3])
    posm = {int(i): (dmid["x"][k], dmid["z"][k]) for k, i in enumerate(dmid["id"])}
    ne_late = sum(1 for k, pid in enumerate(d1["id"]) if int(pid) in posm and
                  np.hypot(d1["x"][k] - posm[int(pid)][0], d1["z"][k] - posm[int(pid)][1]) > D)
    lost = len(d0["id"]) - len(d1["id"])
    return dict(lost=lost, ne_late=ne_late, n0=len(d0["id"]), n1=len(d1["id"]))

# ---- 矩阵统计 ----
M = {}
print(f"{'工况':<16} {'冲出':>6} {'后期起动':>8}")
for T in ["f", "m", "t"]:
    for U in ["10", "20", "30"]:
        case = f"bankSlope_v3_T{T}_U{U}"
        s = stats(case)
        M[(T, U)] = s
        print(f"{case:<16} {s['lost']:>6} {s['ne_late']:>8}")

# ---- Fig.10 机理相图 ----
fig, ax = plt.subplots(figsize=(6.5, 5))
us = [1.0, 2.0, 3.0]
gs = [0.0, 2.65e7, 5.0e7]
glbl = ["0\n(thawed)", "2.65e7\n(-0.3°C)", "5e7\n(-1°C)"]
Z = np.zeros((3, 3))
for i, T in enumerate(["t", "m", "f"]):
    for j, U in enumerate(["10", "20", "30"]):
        Z[i, j] = M[(T, U)]["lost"]
# 对数色标
from matplotlib.colors import LogNorm
im = ax.pcolormesh(range(4), range(4), np.ma.masked_invalid(Z), cmap="RdYlGn_r",
                   norm=LogNorm(vmin=1, vmax=Z.max()))
for i in range(3):
    for j in range(3):
        ax.text(j + 0.5, i + 0.5, f"{Z[i,j]:.0f}", ha="center", va="center",
                fontsize=11, fontweight="bold")
ax.set_xticks(np.arange(3) + 0.5, [f"{u} m/s" for u in us])
ax.set_yticks(np.arange(3) + 0.5, glbl)
ax.set_xlabel("flow velocity U"); ax.set_ylabel("γ (J/m³)")
ax.set_title("Erosion regime map: washed-out particles in 3 s")
fig.colorbar(im, ax=ax, label="N (log scale)")
fig.tight_layout()
fig.savefig(OUT / "fig10_regime_map.png", dpi=150)
print("已保存:", OUT / "fig10_regime_map.png")
