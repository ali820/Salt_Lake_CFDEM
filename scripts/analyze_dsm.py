#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""无人机 DSM 分析: 总览图 + 渠道横断面提取 + 2022/2023 对比(岸坡后退验证)"""
import rasterio
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

UAV = Path("/path/to/cfdem/data/无人机")
OUT = Path("/path/to/cfdem/data/analysis_output")

def load_dsm(f, decim=8):
    ds = rasterio.open(f)
    a = ds.read(1, masked=True)[::decim, ::decim]
    # 降采样后的坐标
    b = ds.bounds
    ny, nx = a.shape
    x = np.linspace(b.left, b.right, nx)
    y = np.linspace(b.top, b.bottom, ny)
    return x, y, a

# ---------- 总览图 ----------
for yr, sec, fname in [("22", "3剖面", "3剖面_dsm.tif"),
                        ("22", "4剖面", "疏导槽4剖面_dsm.tif"),
                        ("23年", "3剖面", "3剖面_dsm.tif"),
                        ("23年", "4剖面", "4剖面_dsm.tif")]:
    f = UAV / yr / sec / fname
    if not f.exists():
        continue
    x, y, a = load_dsm(f)
    fig, ax = plt.subplots(figsize=(8, 7))
    im = ax.pcolormesh(x, y, a, cmap="terrain", shading="auto")
    fig.colorbar(im, ax=ax, label="Elevation (m)", shrink=0.8)
    ax.set_title(f"DSM {yr} {sec}")
    ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(OUT / f"dsm_overview_{yr}_{sec}.png", dpi=130)
    plt.close(fig)
    print(f"已保存 dsm_overview_{yr}_{sec}.png  elev∈[{np.nanmin(a):.1f},{np.nanmax(a):.1f}]")
