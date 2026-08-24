#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v1 对比后处理: v1a(融化态,无黏聚) vs v1b(冻结态,SJKR黏聚) 岸坡侵蚀对比"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import re

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")
CASES = {"v1a (thawed, no cohesion)": "bankSlope_v1a",
         "v1b (frozen, SJKR γ=3e5 J/m²)": "bankSlope_v1b"}
YC = 0.13          # 切片中心
D_P = 0.02         # 粒径
DT = 1e-4          # DEM 步长

def read_dump(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].split("\n")[1])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def profile(d, xbins):
    zb = np.full(len(xbins) - 1, np.nan)
    for i in range(len(xbins) - 1):
        m = (d["x"] >= xbins[i]) & (d["x"] < xbins[i + 1])
        if m.sum() > 0:
            zb[i] = np.percentile(d["z"][m], 95)
    return zb

results = {}
fig1, axes1 = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
fig2, ax2 = plt.subplots(figsize=(9, 3.6))
xb = np.arange(1.6, 7.6, 0.05)
xc = 0.5 * (xb[:-1] + xb[1:])
ax2.plot([2.0, 6.5], [0, 1.5], "k--", lw=0.8, label="design slope 1:3")

for ax, (label, case), color in zip(axes1, CASES.items(), ["tab:red", "tab:blue"]):
    post = ROOT / case / "DEM" / "post"
    dumps = sorted(post.glob("dump*.liggghts_run"),
                   key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    s0, d0 = read_dump(dumps[0])
    s1, d1 = read_dump(dumps[-1])
    # 位移统计
    idx0 = {int(i): k for k, i in enumerate(d0["id"])}
    disps, dxs = [], []
    for k, pid in enumerate(d1["id"]):
        j = idx0.get(int(pid))
        if j is not None:
            dx = d1["x"][k] - d0["x"][j]
            dz = d1["z"][k] - d0["z"][j]
            disps.append(np.hypot(dx, dz)); dxs.append(dx)
    disps = np.array(disps); dxs = np.array(dxs)
    n_lost = len(d0["id"]) - len(d1["id"])
    n_moved = np.sum(disps > D_P)
    results[label] = dict(n0=len(d0["id"]), n1=len(d1["id"]), lost=n_lost,
                          moved=n_moved, maxdisp=disps.max(), mean_dx=dxs.mean())
    print(f"{label}: 初始{len(d0['id'])} → 末态{len(d1['id'])}, 冲出{n_lost}, "
          f"移动>1d: {n_moved} ({100*n_moved/len(disps):.1f}%), 最大位移{disps.max():.2f}m")
    # 图1: 末态分布+曳力
    m = np.abs(d1["y"] - YC) < 0.05
    drag = np.hypot(d1["f_dragforce[1]"], d1["f_dragforce[3]"])
    sc = ax.scatter(d1["x"][m], d1["z"][m], s=2, c=drag[m], cmap="viridis")
    ax.plot([2.0, 6.5], [0, 1.5], "r--", lw=0.8)
    ax.set_xlim(1.5, 7.5); ax.set_ylim(0, 1.8)
    ax.set_ylabel("z (m)"); ax.set_title(f"{label}  t={s1*DT:.1f}s", fontsize=9)
    # 图2: 剖面
    ax2.plot(xc, profile(d1, xb), color=color, label=label)

fig1.colorbar(sc, ax=axes1, label="|drag| (N", shrink=0.7)
axes1[1].set_xlabel("x (m)")
fig1.tight_layout(); fig1.savefig(OUT / "v1_frozen_vs_thawed.png")
ax2.set_xlabel("x (m)"); ax2.set_ylabel("surface z (m)")
ax2.legend(fontsize=8); ax2.grid(alpha=0.3)
fig2.tight_layout(); fig2.savefig(OUT / "v1_profiles.png")
print("图件已保存:", OUT / "v1_frozen_vs_thawed.png", OUT / "v1_profiles.png")
