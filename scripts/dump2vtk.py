#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""LIGGGHTS custom dump → VTK legacy polydata (供 ParaView/pvbatch 渲染)
用法: python3 dump2vtk.py <case名> [帧间隔]
"""
import sys
import numpy as np
from pathlib import Path
import re

def read_dump(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].split("\n")[1])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def write_vtk(step, d, out):
    n = len(d["id"])
    with open(out, "w") as f:
        f.write("# vtk DataFile Version 3.0\n")
        f.write(f"LIGGGHTS step {step}\n")
        f.write("ASCII\nDATASET POLYDATA\n")
        f.write(f"POINTS {n} float\n")
        for i in range(n):
            f.write(f"{d['x'][i]:.5f} {d['y'][i]:.5f} {d['z'][i]:.5f}\n")
        f.write(f"VERTICES {n} {2*n}\n")
        for i in range(n):
            f.write(f"1 {i}\n")
        f.write(f"POINT_DATA {n}\n")
        f.write("SCALARS radius float 1\nLOOKUP_TABLE default\n")
        for i in range(n):
            f.write(f"{d['radius'][i]:.6f}\n")
        f.write("SCALARS z float 1\nLOOKUP_TABLE default\n")
        for i in range(n):
            f.write(f"{d['z'][i]:.5f}\n")
        vmag = np.sqrt(d["vx"]**2 + d["vy"]**2 + d["vz"]**2)
        f.write("SCALARS vmag float 1\nLOOKUP_TABLE default\n")
        for i in range(n):
            f.write(f"{vmag[i]:.5e}\n")
        # 速度与拖曳力
        for name, cols in [("velocity", ["vx", "vy", "vz"]),
                            ("dragforce", ["f_dragforce[1]", "f_dragforce[2]", "f_dragforce[3]"])]:
            if all(c in d for c in cols):
                f.write(f"VECTORS {name} float\n")
                for i in range(n):
                    f.write(f"{d[cols[0]][i]:.5e} {d[cols[1]][i]:.5e} {d[cols[2]][i]:.5e}\n")

if __name__ == "__main__":
    case = sys.argv[1]
    stride = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    post = Path(f"/path/to/cfdem/cases/{case}/DEM/post")
    outdir = post / "vtk"
    outdir.mkdir(exist_ok=True)
    dumps = sorted(post.glob("dump*.liggghts_run"),
                   key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    for f in dumps[::stride]:
        step, d = read_dump(f)
        write_vtk(step, d, outdir / f"particles_{step:08d}.vtk")
    print(f"{case}: {len(dumps[::stride])} 帧 → {outdir}")
