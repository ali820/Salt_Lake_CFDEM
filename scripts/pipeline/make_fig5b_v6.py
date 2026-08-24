#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.5b/补充: 横断面流速场 (OpenFOAM 侧成果展示)"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
import re
from pathlib import Path

def rv(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    vals = re.findall(r"\(([^)]+)\)", m.group(2))
    return np.array([v.split() for v in vals], dtype=float)

def rs(path):
    txt = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<\w+>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    return np.fromstring(m.group(2), sep=" ")

CFD = Path("/path/to/cfdem/cases/bankSlope_v6_Tt_U20_s1/CFD")
t = "10"
U = rv(CFD / t / "U")
vf = rs(CFD / t / "voidfraction")
nx, ny, nz = 40, 40, 13
# x 最快: reshape (nz, ny, nx); 沿流向 x 取平均 → y-z 断面
Ux = U.reshape(nz, ny, nx, 3)[:, :, :, 0].mean(axis=2)   # [z][y]
Vm = vf.reshape(nz, ny, nx).mean(axis=2)
ys = (np.arange(ny) + 0.5) * 3.0 / ny
zs = (np.arange(nz) + 0.5) * 1.0 / nz

set_pub_style()
fig, ax = plt.subplots(figsize=(SINGLE * 1.5, SINGLE * 1.05))
pc = ax.pcolormesh(ys, zs, Ux, cmap="jet", vmin=0, vmax=2.6, shading="auto")
# 岸坡区域(孔隙率<0.9)轮廓
ax.contour(ys, zs, Vm, levels=[0.9], colors="k", linewidths=1.0)
ax.contourf(ys, zs, Vm, levels=[0, 0.9], colors=["lightgray"], alpha=0.55)
# 等速线
cs = ax.contour(ys, zs, Ux, levels=[0.5, 1.0, 1.5, 2.0], colors="white", linewidths=0.5)
ax.clabel(cs, fmt="%.1f", fontsize=6)
ax.set_xlabel("y (m)  (channel → bank)")
ax.set_ylabel("z (m)")
ax.set_title("Streamwise velocity U$_x$ over the bank, U=2 m/s, t=10 s\n(black line: bank surface, grey: particle bed)",
             fontsize=8, loc="left")
fig.colorbar(pc, ax=ax, label="U$_x$ (m/s)", pad=0.02)
fig.tight_layout()
save(fig, "Fig5b_flowfield")
print("U_x 剖面: max=%.2f, 床顶以上(z=0.8m) mean=%.2f m/s" % (Ux.max(), Ux[zs > 0.8].mean()))
