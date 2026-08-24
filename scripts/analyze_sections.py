#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DSM 断面分析: 2022 vs 2023 渠道横断面对比（岸坡后退量验证）
两步: 1) 用远端天然地面做两年高程基准配准 2) 多个固定里程切断面叠加对比
"""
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
    x = np.linspace(b.left, b.right, nx)
    y = np.linspace(b.top, b.bottom, ny)
    return x, y, np.ma.filled(a, np.nan)

def extract_section(x, y, z, xe, halfwidth=60):
    """在 easting=xe 处沿 northing 切断面"""
    j = np.argmin(np.abs(x - xe))
    m = (y >= min(y)) & (y <= max(y))
    return y[m], z[m, j]

# ---------- 3剖面: 22 vs 23年 ----------
x22, y22, z22 = load_dsm(UAV / "22/3剖面/3剖面_dsm.tif")
x23, y23, z23 = load_dsm(UAV / "23年/3剖面/3剖面_dsm.tif")

# 基准配准: 西北角天然地面 (远离渠道/弃土堆)
def patch_med(x, y, z, x0, x1, y0, y1):
    m = (x >= x0) & (x <= x1)
    n = (y >= y0) & (y <= y1)
    sub = z[np.ix_(n, m)]
    return np.nanmedian(sub)

# 试探多个候选稳定区
for (x0, x1, y0, y1, tag) in [(549100, 549180, 3923300, 3923380, "西北角"),
                               (549100, 549180, 3922900, 3923000, "西南角")]:
    m22 = patch_med(x22, y22, z22, x0, x1, y0, y1)
    m23 = patch_med(x23, y23, z23, x0, x1, y0, y1)
    print(f"稳定区[{tag}]: 22年={m22:.2f}  23年={m23:.2f}  差={m23-m22:+.2f} m")

# 用西北角配准
off = patch_med(x23, y23, z23, 549100, 549180, 3923300, 3923380) - \
      patch_med(x22, y22, z22, 549100, 549180, 3923300, 3923380)
print(f"采用垂向偏移修正: {off:+.2f} m")
z23a = z23 - off

# ---------- 断面提取与对比 ----------
eastings = [549300, 549400, 549500, 549600]
fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharey=True)
for ax, xe in zip(axes.flat, eastings):
    yy, zz22 = extract_section(x22, y22, z22, xe)
    yy3, zz23 = extract_section(x23, y23, z23a, xe)
    ax.plot(yy, zz22, "b-", lw=1.2, label="2022")
    ax.plot(yy3, zz23, "r-", lw=1.2, label="2023 (aligned)")
    ax.set_title(f"E = {xe} m", fontsize=9)
    ax.grid(alpha=0.3); ax.legend(fontsize=8)
    ax.set_xlabel("Northing (m)")
axes[0, 0].set_ylabel("Elevation (m)")
axes[1, 0].set_ylabel("Elevation (m)")
fig.suptitle("Section 3: channel cross-sections 2022 vs 2023")
fig.tight_layout()
fig.savefig(OUT / "dsm_sections_3_22vs23.png", dpi=140)
print("已保存:", OUT / "dsm_sections_3_22vs23.png")
