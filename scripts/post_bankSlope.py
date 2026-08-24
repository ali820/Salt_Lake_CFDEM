#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""岸坡侵蚀算例后处理: 初始 vs 最终颗粒分布、侵蚀量统计、剖面演化图"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import re

POST = Path("/path/to/cfdem/cases/bankSlope_v0/DEM/post")
OUT = Path("/path/to/cfdem/data/analysis_output")

def read_dump(f):
    """读取 liggghts custom dump, 返回 DataFrame 风格的 dict"""
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].split("\n")[1])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    d = {name: data[:, i] for i, name in enumerate(header)}
    return step, d

dumps = sorted(POST.glob("dump*.liggghts_run"),
               key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
print(f"共 {len(dumps)} 个 dump 文件, 首={dumps[0].name}, 末={dumps[-1].name}")

step0, d0 = read_dump(dumps[0])
step1, d1 = read_dump(dumps[-1])
dt_dem = 2e-5
print(f"t0={step0*dt_dem:.3f}s 颗粒数={len(d0['id'])}, t1={step1*dt_dem:.3f}s 颗粒数={len(d1['id'])}")

# 用 id 对齐，算位移
idx0 = {int(i): k for k, i in enumerate(d0["id"])}
disp = []
for k, pid in enumerate(d1["id"]):
    pid = int(pid)
    if pid in idx0:
        j = idx0[pid]
        dx = d1["x"][k] - d0["x"][j]
        dz = d1["z"][k] - d0["z"][j]
        disp.append((pid, dx, dz, np.hypot(dx, dz)))
disp = np.array([r[3] for r in disp])
print(f"位移统计(m): mean={disp.mean():.4f}, max={disp.max():.4f}, "
      f"移动>1粒径(6mm)的颗粒数={np.sum(disp>0.006)} ({100*np.sum(disp>0.006)/len(disp):.1f}%)")

# 图1: 初始 vs 最终 x-z 分布(纵向中切片 |y-0.06|<0.02)
fig, axes = plt.subplots(2, 1, figsize=(9, 5.5), sharex=True)
for ax, (step, d), ttl in zip(axes, [(step0, d0), (step1, d1)],
                              [f"initial (t={step0*dt_dem:.2f}s)",
                               f"final (t={step1*dt_dem:.2f}s)"]):
    m = np.abs(d["y"] - 0.06) < 0.025
    drag = np.hypot(d["f_dragforce[1]"], d["f_dragforce[3]"])
    sc = ax.scatter(d["x"][m], d["z"][m], s=3, c=drag[m], cmap="viridis")
    ax.set_ylabel("z (m)")
    ax.set_title(ttl, fontsize=9)
    ax.set_xlim(0.3, 1.2); ax.set_ylim(0, 0.22)
    ax.plot([0.5, 1.1], [0, 0.18], "r--", lw=0.8, label="initial slope surface")
    ax.legend(loc="upper right", fontsize=7)
fig.colorbar(sc, ax=axes, label="|drag force| (N)", shrink=0.8)
axes[1].set_xlabel("x (m)")
fig.tight_layout()
fig.savefig(OUT / "bankSlope_v0_init_vs_final.png")
print("已保存:", OUT / "bankSlope_v0_init_vs_final.png")

# 图2: 岸坡表面剖面演化(每x柱内颗粒最高z)
def profile(d, xbins):
    zb = np.full(len(xbins) - 1, np.nan)
    for i in range(len(xbins) - 1):
        m = (d["x"] >= xbins[i]) & (d["x"] < xbins[i + 1])
        if m.sum() > 0:
            zb[i] = np.percentile(d["z"][m], 95)
    return zb

xb = np.arange(0.4, 1.25, 0.02)
xc = 0.5 * (xb[:-1] + xb[1:])
fig, ax = plt.subplots(figsize=(8, 3.2))
ax.plot(xc, profile(d0, xb), "b-", label=f"t={step0*dt_dem:.2f}s")
ax.plot(xc, profile(d1, xb), "r-", label=f"t={step1*dt_dem:.2f}s")
ax.plot([0.5, 1.1], [0, 0.18], "k--", lw=0.8, label="design slope")
ax.set_xlabel("x (m)"); ax.set_ylabel("surface z (m)")
ax.legend(); ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "bankSlope_v0_profile.png")
print("已保存:", OUT / "bankSlope_v0_profile.png")
