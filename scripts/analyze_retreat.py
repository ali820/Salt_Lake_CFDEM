#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DSM 改进分析: 多点配准 + 渠槽上口宽变化定量（2022→2023 岸坡后退）"""
import rasterio
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

UAV = Path("/path/to/cfdem/data/无人机")
OUT = Path("/path/to/cfdem/data/analysis_output")

def load_dsm(f, decim=4):
    ds = rasterio.open(f)
    a = ds.read(1, masked=True)[::decim, ::decim].astype(float)
    b = ds.bounds
    ny, nx = a.shape
    return (np.linspace(b.left, b.right, nx),
            np.linspace(b.top, b.bottom, ny),
            np.ma.filled(a, np.nan))

def patch_med(x, y, z, x0, x1, y0, y1):
    m = (x >= x0) & (x <= x1); n = (y >= y0) & (y <= y1)
    return np.nanmedian(z[np.ix_(n, m)])

def section(x, y, z, xe):
    j = np.argmin(np.abs(x - xe))
    return y, z[:, j]

def top_width(y, z, zref):
    """渠槽上口宽: 高程低于 zref 的连续主槽段的宽度"""
    below = z < zref
    # 找最长连续段
    idx = np.where(below)[0]
    if len(idx) == 0:
        return np.nan, None, None
    groups = np.split(idx, np.where(np.diff(idx) > 3)[0] + 1)
    main = max(groups, key=len)
    return abs(y[main[-1]] - y[main[0]]), y[main[0]], y[main[-1]]

for sec, f22, f23 in [("3", "22/3剖面/3剖面_dsm.tif", "23年/3剖面/3剖面_dsm.tif"),
                      ("4", "22/4剖面/疏导槽4剖面_dsm.tif", "23年/4剖面/4剖面_dsm.tif")]:
    x22, y22, z22 = load_dsm(UAV / f22)
    x23, y23, z23 = load_dsm(UAV / f23)
    # 倾斜面配准: off = a + b*x + c*y (四点最小二乘)
    corners = [(x22.min()+20, x22.min()+100, y22.max()-120, y22.max()-40),
               (x22.min()+20, x22.min()+100, y22.min()+40, y22.min()+120),
               (x22.max()-100, x22.max()-20, y22.max()-120, y22.max()-40),
               (x22.max()-100, x22.max()-20, y22.min()+40, y22.min()+120)]
    cx = [(c[0]+c[1])/2 for c in corners]; cy = [(c[2]+c[3])/2 for c in corners]
    offs = [patch_med(x23, y23, z23, *c) - patch_med(x22, y22, z22, *c) for c in corners]
    A = np.column_stack([np.ones(4), np.array(cx), np.array(cy)])
    coef, *_ = np.linalg.lstsq(A, np.array(offs), rcond=None)
    print(f"\n剖面{sec}: 四角偏移 = {[f'{o:+.2f}' for o in offs]}")
    print(f"  倾斜面: a={coef[0]:+.2f} b={coef[1]*1e3:+.2f}‰ c={coef[2]*1e3:+.2f}‰")
    X23, Y23 = np.meshgrid(x23, y23)
    z23a = z23 - (coef[0] + coef[1]*X23 + coef[2]*Y23)

    # 参照高程: 22年断面渠槽的中位深度附近取上口沿（用渠肩高程-2m）
    eastings = np.linspace(x22.min() + 200, x22.max() - 80, 5)
    print(f"{'里程E':>9} {'宽22(m)':>8} {'宽23(m)':>8} {'后退量(m)':>9}")
    # 自动定位渠道: 中间里程断面的最低高程位置 ±110 m
    yy0, s0 = section(x22, y22, z22, eastings[len(eastings)//2])
    yc = yy0[np.nanargmin(s0)]
    ywin = (yc - 110, yc + 110)
    for xe in eastings:
        yy, s22 = section(x22, y22, z22, xe)
        yy3, s23 = section(x23, y23, z23a, xe)
        m = (yy >= ywin[0]) & (yy <= ywin[1]); m3 = (yy3 >= ywin[0]) & (yy3 <= ywin[1])
        yy, s22, yy3, s23 = yy[m], s22[m], yy3[m3], s23[m3]
        # 参照高程: 渠槽中心深泓 + 3.0 m（近上口沿）
        zref = np.nanmin(s22) + 3.0
        w22, _, _ = top_width(yy, s22, zref)
        w23, _, _ = top_width(yy3, s23, zref)
        print(f"{xe:>9.0f} {w22:>8.1f} {w23:>8.1f} {w23-w22:>+9.1f}")
