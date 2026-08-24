#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""生成直剪盒 STL: 下盒(固定)、上盒(移动剪切)、顶板(伺服加压)
直剪盒: x(剪切向) 0~0.4, y 0~0.26, z 0~0.4; 分盒面 z=0.2
"""
import numpy as np
from pathlib import Path

OUT = Path("/path/to/cfdem/cases/shearbox/STL")
OUT.mkdir(parents=True, exist_ok=True)

LX, LY, ZMID, ZTOP = 0.4, 0.26, 0.2, 0.4

def quad(p1, p2, p3, p4):
    """一个四边形 → 两个三角形 (p1p2p3, p1p3p4)"""
    return [(p1, p2, p3), (p1, p3, p4)]

def write_stl(name, tris):
    def normal(t):
        a = np.subtract(t[1], t[0]); b = np.subtract(t[2], t[0])
        n = np.cross(a, b); n /= (np.linalg.norm(n) + 1e-30)
        return n
    with open(OUT / name, "w") as f:
        f.write(f"solid {name}\n")
        for t in tris:
            n = normal(t)
            f.write(f"  facet normal {n[0]:e} {n[1]:e} {n[2]:e}\n    outer loop\n")
            for p in t:
                f.write(f"      vertex {p[0]:e} {p[1]:e} {p[2]:e}\n")
            f.write("    endloop\n  endfacet\n")
        f.write("endsolid\n")
    print(f"{name}: {len(tris)} triangles")

# ---- 下盒: 底板 + 四面侧壁(0~ZMID) ----
lower = []
lower += quad((0,0,0),(LX,0,0),(LX,LY,0),(0,LY,0))                       # 底
lower += quad((0,0,0),(0,0,ZMID),(LX,0,ZMID),(LX,0,0))                   # y=0 面
lower += quad((0,LY,0),(LX,LY,0),(LX,LY,ZMID),(0,LY,ZMID))               # y=LY 面
lower += quad((0,0,0),(0,LY,0),(0,LY,ZMID),(0,0,ZMID))                   # x=0 面
lower += quad((LX,0,0),(LX,0,ZMID),(LX,LY,ZMID),(LX,LY,0))               # x=LX 面
write_stl("lower_box.stl", lower)

# ---- 上盒: 四面侧壁(ZMID~ZTOP), 无底无顶 ----
upper = []
upper += quad((0,0,ZMID),(LX,0,ZMID),(LX,0,ZTOP),(0,0,ZTOP))
upper += quad((0,LY,ZMID),(0,LY,ZTOP),(LX,LY,ZTOP),(LX,LY,ZMID))
upper += quad((0,0,ZMID),(0,0,ZTOP),(0,LY,ZTOP),(0,LY,ZMID))
upper += quad((LX,0,ZMID),(LX,LY,ZMID),(LX,LY,ZTOP),(LX,0,ZTOP))
write_stl("upper_box.stl", upper)

# ---- 顶板: z=ZTOP-0.001 的盖板(稍小, 避免与上盒壁接触) ----
eps = 0.002
top = quad((eps,eps,0.49),(LX-eps,eps,0.49),(LX-eps,LY-eps,0.49),(eps,LY-eps,0.49))
write_stl("top_plate.stl", top)
