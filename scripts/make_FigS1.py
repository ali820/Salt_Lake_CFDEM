#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.S1 QSH-4# 地温时深图（岸肩/坡脚/槽中心 三联）— 补充材料
与 Fig.3 (QSH-3#) 对应, 证明主图断面的代表性(4# 断面热融较弱但趋势一致).
"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
import pandas as pd
from pathlib import Path

DATA = Path("/path/to/cfdem/data/地温湿度")

def load_cable(xlsx, sheet, cable_kw):
    hdr = pd.read_excel(xlsx, sheet_name=sheet, header=None, nrows=4)
    df = pd.read_excel(xlsx, sheet_name=sheet, header=None, skiprows=3)
    dates = pd.to_datetime(df[0], errors="coerce")
    groups = hdr.iloc[0].ffill()
    depths = hdr.iloc[2]
    for c in range(1, hdr.shape[1]):
        if cable_kw in str(groups[c]):
            cols = [cc for cc in range(1, hdr.shape[1])
                    if str(groups[cc]) == str(groups[c])]
            dep = []
            for cc in cols:
                try:
                    d = float(depths[cc])
                    if np.isfinite(d):
                        dep.append((cc, d))
                except (TypeError, ValueError):
                    pass
            idx = [c0 for c0, _ in dep]
            depv = np.array([d for _, d in dep])
            mat = df[idx].apply(pd.to_numeric, errors="coerce")
            mat.index = dates
            mat = mat[mat.index.notna()].sort_index()
            order = np.argsort(depv)
            return depv[order], mat.iloc[:, order]
    return None, None

set_pub_style()
panels = [("三号电缆", "Bank shoulder"), ("四号电缆", "Bank toe"),
          ("五号电缆", "Channel center")]
fig, axes = plt.subplots(3, 1, figsize=(DOUBLE, 1.55 * 3), sharex=True)
for ax, (kw, en), tag in zip(axes, panels, "abc"):
    dep, mat = load_cable(DATA / "QSH-4#日均地温.xlsx", "日平均值", kw)
    if dep is None:
        ax.text(0.5, 0.5, f"{en}: no data", transform=ax.transAxes, ha="center")
        continue
    T = mat.T.values.astype(float)
    pc = ax.pcolormesh(mat.index, dep, T, cmap="RdBu_r", vmin=-8, vmax=12, shading="auto")
    ax.contour(mat.index, dep, T, levels=[0], colors="k", linewidths=0.7)
    ax.set_ylim(0, 8); ax.invert_yaxis()
    ax.set_ylabel("Depth (m)")
    ax.set_title(f"({tag}) {en} — Section QSH-4#", fontsize=8.5, loc="left")
axes[-1].set_xlabel("Date")
fig.colorbar(pc, ax=axes, label="Ground temperature (°C)", shrink=0.85, pad=0.02)
save(fig, "FigS1_groundT_QSH4")
print("saved FigS1_groundT_QSH4")
