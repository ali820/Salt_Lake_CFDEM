#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v4 工况矩阵分析（正确侧向岸坡几何）
指标（全部聚焦坡面, 排除初始调整与出流伪影）:
- N_slope_moved: 初始位于坡面(y0>0.65)且后期(参考中间帧后)位移>1d 的颗粒数
- N_slope_lost: 坡面起源且流出计算域的颗粒数
- 坡面法向平均位移(向河槽方向, -y)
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
GVAL = {"f": "5e7", "m": "2.65e7", "t": "0"}
TLBL = {"t": "thawed (γ=0)", "m": "-0.3°C", "f": "-1°C frozen"}

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return {n: data[:, i] for i, n in enumerate(header)}

def stats(case):
    post = ROOT / case / "DEM" / "post"
    dumps = sorted(post.glob("dump*.liggghts_run"),
                   key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    if not dumps:
        return None
    d0 = rd(dumps[0])
    dmid = rd(dumps[len(dumps) // 3])   # 参考帧推迟, 排除初期调整
    d1 = rd(dumps[-1])
    slope0 = {int(i): k for k, i in enumerate(d0["id"]) if d0["y"][k] > 0.65}
    posm = {int(i): (dmid["x"][k], dmid["y"][k], dmid["z"][k])
            for k, i in enumerate(dmid["id"])}
    n_moved, n_lost, dy_list = 0, 0, []
    id1 = set(d1["id"].astype(int))
    for pid in slope0:
        if pid not in id1:
            n_lost += 1
    for k, pid in enumerate(d1["id"]):
        pid = int(pid)
        if pid in slope0 and pid in posm:
            pm = posm[pid]
            dd = np.sqrt((d1["x"][k]-pm[0])**2 + (d1["y"][k]-pm[1])**2 + (d1["z"][k]-pm[2])**2)
            if dd > D:
                n_moved += 1
            dy_list.append(d1["y"][k] - dmid["y"][idx_of(dmid, pid)])
    return dict(moved=n_moved, lost=n_lost,
                dy_mean=np.mean(dy_list) if dy_list else np.nan)

def idx_of(d, pid):
    return int(np.where(d["id"] == pid)[0][0])

M = {}
print(f"{'工况':<16} {'坡面起动':>8} {'坡面流失':>8}")
for T in ["f", "m", "t"]:
    for U in ["10", "20", "30"]:
        s = stats(f"bankSlope_v4_T{T}_U{U}")
        if s:
            M[(T, U)] = s
            print(f"v4_T{T}_U{U:<10} {s['moved']:>8} {s['lost']:>8}")

# ---- Fig.10 机理相图 ----
Z = np.full((3, 3), np.nan)
for i, T in enumerate(["t", "m", "f"]):
    for j, U in enumerate(["10", "20", "30"]):
        if (T, U) in M:
            Z[i, j] = M[(T, U)]["lost"] + 0.5
fig, ax = plt.subplots(figsize=(6.5, 5))
im = ax.pcolormesh(range(4), range(4), Z, cmap="RdYlGn_r",
                   norm=LogNorm(vmin=1, vmax=np.nanmax(Z)))
for i in range(3):
    for j in range(3):
        if not np.isnan(Z[i, j]):
            ax.text(j + 0.5, i + 0.5, f"{Z[i,j]-0.5:.0f}", ha="center", va="center",
                    fontsize=12, fontweight="bold")
ax.set_xticks(np.arange(3) + 0.5, ["1 m/s", "2 m/s", "3 m/s"])
ax.set_yticks(np.arange(3) + 0.5, [TLBL["t"], TLBL["m"], TLBL["f"]])
ax.set_xlabel("flow velocity U"); ax.set_ylabel("thermal state / γ")
ax.set_title("v4 regime map: slope-sourced particles washed out (3 s)")
fig.colorbar(im, ax=ax, label="N (log)")
fig.tight_layout()
fig.savefig(OUT / "fig10_regime_map_v4.png", dpi=150)
print("已保存:", OUT / "fig10_regime_map_v4.png")
