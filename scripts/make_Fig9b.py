#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""3D 岸坡渲染（matplotlib 备用版）: 融化态 初态 vs 末态 双视角"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
from pathlib import Path
import re

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return {n: data[:, i] for i, n in enumerate(header)}

post = Path("/path/to/cfdem/cases/bankSlope_v4_Tt_U20/DEM/post")
ds = sorted(post.glob("dump*.liggghts_run"), key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
d0, d1 = rd(ds[0]), rd(ds[-1])

set_pub_style()
fig = plt.figure(figsize=(DOUBLE, 85 * MM))
for i, (d, ttl) in enumerate([(d0, "(a) initial bank (t=0)"),
                              (d1, "(b) thawed, t=10 s (U=2 m/s)")]):
    ax = fig.add_subplot(1, 2, i + 1, projection="3d")
    sub = np.random.RandomState(42).choice(len(d["id"]), 22000, replace=False)
    x, y, z = d["x"][sub], d["y"][sub], d["z"][sub]
    vx = np.abs(d["vx"][sub])
    ax.scatter(x, y, z, s=0.4, c=z, cmap="terrain", vmin=0, vmax=0.8,
               linewidths=0, rasterized=True)
    ax.view_init(elev=22, azim=-125)
    ax.set_xlim(0, 3); ax.set_ylim(0, 3.05); ax.set_zlim(0, 1.0)
    ax.set_xlabel("x (m)", labelpad=1); ax.set_ylabel("y (m)", labelpad=1)
    ax.set_zlabel("z (m)", labelpad=1)
    ax.set_title(ttl, fontsize=8.5)
    ax.tick_params(labelsize=6, pad=0)
fig.tight_layout()
save(fig, "Fig9b_3d_bank")
