#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""为 v5b 渲染生成带位移场的单帧 VTK（首帧 vs 末帧, disp 单位=粒径 d）
输出: cases/<case>/DEM/post/vtk_disp/disp_<step>.vtk
"""
import numpy as np, re, sys
from pathlib import Path

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].strip().split("\n")[0])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

D = 0.025
for case in ["bankSlope_v5b_Tf_U20", "bankSlope_v5b_Tt_U20"]:
    post = Path(f"/path/to/cfdem/cases/{case}/DEM/post")
    ds = sorted(post.glob("dump*.liggghts_run"),
                key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    s0, d0 = rd(ds[0])
    s1, d1 = rd(ds[-1])
    p0 = {int(p): (d0["x"][k], d0["y"][k], d0["z"][k]) for k, p in enumerate(d0["id"])}
    out = post / "vtk_disp"
    out.mkdir(exist_ok=True)
    n = len(d1["id"])
    with open(out / f"disp_{s1:08d}.vtk", "w") as f:
        f.write("# vtk DataFile Version 3.0\nLIGGGHTS disp\nASCII\nDATASET POLYDATA\n")
        f.write(f"POINTS {n} float\n")
        for i in range(n):
            f.write(f"{d1['x'][i]:.5f} {d1['y'][i]:.5f} {d1['z'][i]:.5f}\n")
        f.write(f"VERTICES {n} {2*n}\n")
        for i in range(n):
            f.write(f"1 {i}\n")
        f.write(f"POINT_DATA {n}\n")
        f.write("SCALARS radius float 1\nLOOKUP_TABLE default\n")
        for i in range(n):
            f.write(f"{d1['radius'][i]:.6f}\n")
        f.write("SCALARS disp float 1\nLOOKUP_TABLE default\n")
        for i in range(n):
            p = p0.get(int(d1["id"][i]))
            if p:
                dd = np.sqrt((d1["x"][i]-p[0])**2 + (d1["y"][i]-p[1])**2 + (d1["z"][i]-p[2])**2) / D
            else:
                dd = 0.0
            f.write(f"{dd:.4f}\n")
    print(f"{case}: disp VTK 已写 ({n} 颗粒, step {s1})")
