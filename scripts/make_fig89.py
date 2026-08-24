#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.8 三温度档横断面侵蚀对比 + Fig.9 坡面位移场（顶视）"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import re

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return {n: data[:, i] for i, n in enumerate(header)}

def dumps_of(case):
    post = ROOT / case / "DEM" / "post"
    return sorted(post.glob("dump*.liggghts_run"),
                  key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))

CASES = [("bankSlope_v4_Tf_U20", "(a) frozen, γ=5e7"),
         ("bankSlope_v4_Tm_U20", "(b) critical -0.3°C, γ=2.65e7"),
         ("bankSlope_v4_Tt_U20", "(c) thawed, γ=0")]

# ---------- Fig.8: y-z 横断面对比（中段 x∈[1.2,1.8] 切片）----------
fig, axes = plt.subplots(3, 1, figsize=(7.5, 8), sharex=True)
for ax, (case, ttl) in zip(axes, CASES):
    ds = dumps_of(case)
    d0, d1 = rd(ds[len(ds)//3]), rd(ds[-1])
    pos0 = {int(i): (d0["y"][k], d0["z"][k]) for k, i in enumerate(d0["id"])}
    m = (d1["x"] > 1.2) & (d1["x"] < 1.8)
    # 位移作颜色
    disp = np.zeros(len(d1["id"]))
    for k, pid in enumerate(d1["id"]):
        p = pos0.get(int(pid))
        if p:
            disp[k] = np.hypot(d1["y"][k] - p[0], d1["z"][k] - p[1])
    sc = ax.scatter(d1["y"][m], d1["z"][m], s=2, c=disp[m], cmap="hot_r", vmin=0, vmax=0.25)
    # 设计坡面线
    ax.plot([0.6, 3.0], [0, 0.8], "b--", lw=1)
    ax.set_ylabel("z (m)"); ax.set_title(ttl, fontsize=9)
    ax.set_xlim(0, 3.1); ax.set_ylim(0, 1.1)
fig.colorbar(sc, ax=axes, label="displacement (m)", shrink=0.8)
axes[-1].set_xlabel("y (m, channel → bank)")
fig.suptitle("Cross-sections at t=3.5 s, U=2 m/s")
fig.tight_layout()
fig.savefig(OUT / "fig8_cross_sections.png", dpi=150)
print("Fig.8 已保存")

# ---------- Fig.9: 坡面位移矢量场（顶视, 融化态）----------
case = "bankSlope_v4_Tt_U20"
ds = dumps_of(case)
d0, d1 = rd(ds[len(ds)//3]), rd(ds[-1])
pos0 = {int(i): (d0["x"][k], d0["y"][k], d0["z"][k]) for k, i in enumerate(d0["id"])}
xs, ys, dxs, dys = [], [], [], []
for k, pid in enumerate(d1["id"]):
    p = pos0.get(int(pid))
    if p and d1["y"][k] > 0.65 and d1["z"][k] > 0.1:
        dx, dy = d1["x"][k] - p[0], d1["y"][k] - p[1]
        if abs(dx) + abs(dy) > 0.005:
            xs.append(d1["x"][k]); ys.append(d1["y"][k]); dxs.append(dx); dys.append(dy)
xs, ys, dxs, dys = map(np.array, (xs, ys, dxs, dys))
fig, ax = plt.subplots(figsize=(9, 4.5))
mag = np.hypot(dxs, dys)
q = ax.quiver(xs[::3], ys[::3], dxs[::3], dys[::3], mag[::3], cmap="hot_r",
              scale=4, width=0.002)
ax.axhline(0.6, color="b", ls="--", lw=1, label="bank toe (design)")
ax.set_xlabel("x (m, flow direction)"); ax.set_ylabel("y (m)")
ax.set_title(f"Fig.9  Surface displacement field, thawed U=2 m/s (t=3.5s), n={len(xs)}")
fig.colorbar(q, ax=ax, label="|disp| (m)")
ax.legend()
fig.tight_layout()
fig.savefig(OUT / "fig9_displacement_field.png", dpi=150)
print("Fig.9 已保存")
