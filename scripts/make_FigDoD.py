#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""DoD (DEM of Difference) 侵蚀深度图 — v5b 冻结 vs 融化
Δz(x,y) = z_initial - z_final (>0 侵蚀, <0 淤积), 坡面网格 z95
并输出净侵蚀体积供与输运计数交叉验证
"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
import re
from pathlib import Path
def uniform_filter(a, size=3):  # 无 scipy 环境下的盒式平滑
    k = np.ones((size, size)) / size**2
    from numpy.lib.stride_tricks import sliding_window_view
    w = sliding_window_view(np.pad(a, size//2, mode="edge"), (size, size))
    return (w * k).sum(axis=(-1, -2))

ROOT = Path("/path/to/cfdem/cases")
D = 0.025

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return {n: data[:, i] for i, n in enumerate(header)}

def surface_grid(case, dx=0.03):
    post = ROOT / case / "DEM" / "post"
    ds = sorted(post.glob("dump*.liggghts_run"),
                key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    d0, d1 = rd(ds[0]), rd(ds[-1])
    xs = np.arange(0.3, 2.7, dx)
    ys = np.arange(0.0, 3.0, dx)
    def grid(d):
        Z = np.full((len(ys), len(xs)), np.nan)
        for i in range(len(xs)):
            for j in range(len(ys)):
                m = (np.abs(d["x"] - xs[i]) < dx/2) & (np.abs(d["y"] - ys[j]) < dx/2)
                if m.sum() >= 3:
                    Z[j, i] = np.percentile(d["z"][m], 95)
        return Z
    return xs, ys, grid(d0), grid(d1)

set_pub_style()
fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 62 * MM), sharey=True)
results = {}
for ax, case, ttl in [(axes[0], "bankSlope_v5b_Tf_U20", "(a) frozen"),
                      (axes[1], "bankSlope_v5b_Tt_U20", "(b) thawed")]:
    xs, ys, Z0, Z1 = surface_grid(case)
    DZ = uniform_filter(Z0 - Z1, size=3)   # 轻度平滑去格网噪声
    X, Y = np.meshgrid(xs, ys)
    pc = ax.pcolormesh(X, Y, DZ, cmap="RdBu_r", vmin=-0.15, vmax=0.15)
    ax.contour(X, Y, DZ, levels=[0], colors="k", linewidths=0.7)
    # 坡脚线/分析区
    ax.axhline(0.6, color="k", ls="--", lw=0.8)
    ax.text(0.35, 0.63, "bank toe", fontsize=6)
    for xv in [1.0, 2.0]:
        ax.axvline(xv, color="0.4", ls=":", lw=0.6)
    ax.set_xlabel("x (m, flow direction)")
    ax.set_title(ttl, loc="left", fontsize=8.5)
    ax.set_aspect("equal")
    # 净侵蚀体积(分析区, y>0.65)
    m = (X > 1.0) & (X < 2.0) & (Y > 0.65)
    netV = np.nansum(DZ[m]) * 0.03 * 0.03
    eroV = np.nansum(DZ[m][DZ[m] > 0]) * 0.03 * 0.03
    depV = np.nansum(DZ[m][DZ[m] < 0]) * 0.03 * 0.03
    results[case] = (eroV, depV, netV)
axes[0].set_ylabel("y (m)  (channel → bank)")
fig.subplots_adjust(bottom=0.22)
cb = fig.colorbar(pc, ax=axes, orientation="horizontal",
                  label="Δz = z$_{initial}$ − z$_{final}$ (m)  (red: erosion, blue: deposition)",
                  shrink=0.7, pad=0.14)
fig.tight_layout()
save(fig, "FigDoD_erosion_map")

print("\n=== DoD 体积核算 (分析区 x∈[1,2], y>0.65, 每米渠长) ===")
for case, (eroV, depV, netV) in results.items():
    print(f"{case}: 侵蚀 {eroV*1e3:.1f} + 淤积 {depV*1e3:.1f} = 净 {netV*1e3:.1f} ×10⁻³ m³/m")
# 交叉验证: 融化态输运计数 98 颗 × 8.18e-6 m³ = 8.0e-4 m³/m
print(f"对照: 输运计数 98 颗 × 8.18e-6 m³ = {98*8.18e-6*1e3:.2f}×10⁻³ m³/m")
