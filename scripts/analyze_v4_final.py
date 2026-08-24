#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v4 最终分析: 坡脚线后退 + 流失时程 + 相图 + 验证
坡脚位置定义: 从河槽侧(y=0)起, 表面高度首次超过 0.05m 的 y 位置(各x切片中位数)
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from pathlib import Path
import re

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")
D = 0.025
VEL = {"10": 1.0, "20": 2.0, "30": 3.0}
GLBL = {"f": "-1°C (γ=5e7)", "m": "-0.3°C (γ=2.65e7)", "t": "thawed (γ=0)"}

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].split("\n")[1])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def toe_position(d, ybins=np.arange(0.3, 3.05, 0.05)):
    """坡脚: 表面剖面 z95(y) 从河槽侧首次 >0.05m 的 y"""
    zs = np.full(len(ybins) - 1, np.nan)
    for i in range(len(ybins) - 1):
        m = (d["y"] >= ybins[i]) & (d["y"] < ybins[i + 1])
        if m.sum() > 20:
            zs[i] = np.percentile(d["z"][m], 95)
    yc = 0.5 * (ybins[:-1] + ybins[1:])
    ok = ~np.isnan(zs)
    yc, zs = yc[ok], zs[ok]
    idx = np.where(zs > 0.05)[0]
    return yc[idx[0]] if len(idx) else np.nan

results = {}
fig1, ax = plt.subplots(figsize=(7.5, 4.5))
fig2, ax2 = plt.subplots(figsize=(7.5, 4.5))
colors = {"10": "tab:blue", "20": "tab:orange", "30": "tab:red"}
marks = {"f": ":", "m": "--", "t": "-"}

for T in ["f", "m", "t"]:
    for U in ["10", "20", "30"]:
        case = f"bankSlope_v4_T{T}_U{U}"
        post = ROOT / case / "DEM" / "post"
        dumps = sorted(post.glob("dump*.liggghts_run"),
                       key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
        ts, lost, toes = [], [], []
        n0 = None
        for f in dumps:
            s, d = rd(f)
            t = s * 5e-6
            if n0 is None:
                n0 = len(d["id"])
            ts.append(t)
            lost.append(n0 - len(d["id"]))
            toes.append(toe_position(d))
        ts, lost, toes = np.array(ts), np.array(lost), np.array(toes)
        # 末段速率
        m = ts > 0.6 * ts[-1]
        rate = np.polyfit(ts[m], lost[m], 1)[0]
        toe_retreat = toes[-1] - toes[2] if len(toes) > 3 else np.nan
        results[(T, U)] = dict(rate=rate, lost=lost[-1], toe0=toes[2], toe1=toes[-1],
                               retreat=toe_retreat, duration=ts[-1] - ts[2])
        ax.plot(ts, lost, marks[T], color=colors[U], lw=1.4)
        ax2.plot(ts, toes, marks[T], color=colors[U], lw=1.4)
        print(f"{case}: 流失={lost[-1]}, 末段速率={rate:.0f}/s, 坡脚 {toes[2]:.3f}→{toes[-1]:.3f} m")

# 图例
from matplotlib.lines import Line2D
handles = [Line2D([0], [0], color=c, lw=1.5, label=f"U={VEL[u]} m/s") for u, c in colors.items()]
handles += [Line2D([0], [0], color="gray", ls=marks[t], lw=1.5, label=v) for t, v in GLBL.items()]
ax.legend(handles=handles, fontsize=7, ncol=2)
ax.set_xlabel("t (s)"); ax.set_ylabel("cumulative lost particles")
ax.grid(alpha=0.3); ax.set_title("v4 bank erosion: particle loss")
fig1.tight_layout(); fig1.savefig(OUT / "v4_final_loss.png", dpi=150)

ax2.axhline(0.6, color="b", ls="--", lw=0.8, label="design toe y=0.6")
ax2.set_xlabel("t (s)"); ax2.set_ylabel("bank toe position y (m)")
ax2.grid(alpha=0.3); ax2.set_title("v4 bank toe retreat")
fig2.tight_layout(); fig2.savefig(OUT / "v4_final_toe.png", dpi=150)

# 相图
Z = np.full((3, 3), np.nan)
for i, T in enumerate(["t", "m", "f"]):
    for j, U in enumerate(["10", "20", "30"]):
        Z[i, j] = results[(T, U)]["lost"] + 0.5
fig3, ax3 = plt.subplots(figsize=(6.5, 5))
im = ax3.pcolormesh(range(4), range(4), Z, cmap="RdYlGn_r",
                    norm=LogNorm(vmin=1, vmax=np.nanmax(Z)))
for i in range(3):
    for j in range(3):
        ax3.text(j + 0.5, i + 0.5, f"{Z[i,j]-0.5:.0f}", ha="center", va="center",
                 fontsize=12, fontweight="bold")
ax3.set_xticks(np.arange(3) + 0.5, ["1 m/s", "2 m/s", "3 m/s"])
ax3.set_yticks(np.arange(3) + 0.5, [GLBL["t"], GLBL["m"], GLBL["f"]])
ax3.set_xlabel("flow velocity U"); ax3.set_ylabel("thermal state")
ax3.set_title("v4 regime map: washed-out particles")
fig3.colorbar(im, ax=ax3, label="N (log)")
fig3.tight_layout(); fig3.savefig(OUT / "fig10_regime_map_v4final.png", dpi=150)
print("图件: v4_final_loss.png / v4_final_toe.png / fig10_regime_map_v4final.png")
