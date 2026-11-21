#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.2 DSM 断面对比 + legacy/polluted v5b Fig.11 流程检查。"""
import sys
import warnings
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
import rasterio
from pathlib import Path

UAV = Path("/path/to/cfdem/data/无人机")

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

set_pub_style()
x22, y22, z22 = load_dsm(UAV / "22/3剖面/3剖面_dsm.tif")
x23, y23, z23 = load_dsm(UAV / "23年/3剖面/3剖面_dsm.tif")
corners = [(x22.min()+20, x22.min()+100, y22.max()-120, y22.max()-40),
           (x22.min()+20, x22.min()+100, y22.min()+40, y22.min()+120),
           (x22.max()-100, x22.max()-20, y22.max()-120, y22.max()-40),
           (x22.max()-100, x22.max()-20, y22.min()+40, y22.min()+120)]
cx = [(c[0]+c[1])/2 for c in corners]; cy = [(c[2]+c[3])/2 for c in corners]
offs = [patch_med(x23, y23, z23, *c) - patch_med(x22, y22, z22, *c) for c in corners]
A = np.column_stack([np.ones(4), np.array(cx), np.array(cy)])
coef, *_ = np.linalg.lstsq(A, np.array(offs), rcond=None)
X23, Y23 = np.meshgrid(x23, y23)
z23a = z23 - (coef[0] + coef[1] * X23 + coef[2] * Y23)

fig, axes = plt.subplots(2, 2, figsize=(DOUBLE, 90 * MM), sharey=True)
eastings = [549300, 549400, 549500, 549600]
for ax, xe, tag, i in zip(axes.flat, eastings, "abcd", range(4)):
    j22 = np.argmin(np.abs(x22 - xe)); j23 = np.argmin(np.abs(x23 - xe))
    # 对齐到断面内渠槽中心, 用相对距离(m)
    yc22 = y22[np.argmin(z22[:, j22])]
    d22 = y22 - yc22
    d23 = y23 - yc22
    ax.plot(d22, z22[:, j22], color="tab:blue", lw=1.0)
    ax.plot(d23, z23a[:, j23], color="tab:red", lw=1.0)
    ax.axvline(0, color="gray", ls=":", lw=0.5)
    ax.set_title(f"({tag}) chainage K0+{xe-eastings[0]:03d}", fontsize=8, loc="left")
    ax.grid(alpha=0.25, lw=0.4)
    ax.set_ylim(4464, 4479)
    ax.set_xlabel("Distance from channel center (m)")
axes[0, 0].set_ylabel("Elevation (m)")
axes[1, 0].set_ylabel("Elevation (m)")
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([0],[0],color="tab:blue",lw=1.2,label="2022"),
                    Line2D([0],[0],color="tab:red",lw=1.2,label="2023")],
           loc="upper right", bbox_to_anchor=(0.98, 0.985), ncol=2, fontsize=7.5)
fig.suptitle("Channel cross-sections at Section 3 (co-registered)", fontsize=9, x=0.05, ha="left")
fig.tight_layout(rect=[0, 0, 1, 0.97])
save(fig, "Fig2_DSM_sections")

# ---------- Legacy Fig.11 流程验证: 污染 v5b 数据，不得作为正式验证图 ----------
warnings.warn(
    "This Fig.11 uses polluted v5b archive data and is for legacy workflow "
    "checks only; the output is named Fig11_validation_legacy_polluted_v5b "
    "to distinguish it from the formal Fig11_validation product.",
    RuntimeWarning,
)
# 2026-08-19 修复: 原版本 f_thaw 双重计数 (曲线乘了 f_thaw 而闭合窗口反演未除),
# 导致曲线与闭合窗口不相交。统一语义: x 轴 = 融化季内侵蚀活跃小时数 t_active (= f_thaw×f_flow×8760),
# 年后退 R = rate × t_active × 3600 / H, 不再乘 f_thaw。
# 注意: rate 当前取自归档 v5b 数据 (rho=10 污染代), 仅供流程验证; v6 数据落地后须替换。
fig, ax = plt.subplots(figsize=(SINGLE * 1.15, SINGLE * 0.95))
# 链: R = rate × t_active[h] × 3600 / H; rate=3.95e-5 m³/(s·m) (v5b, U=2m/s, 归档数据)
rate, f_thaw, YR = 3.95e-5, 0.51, 3.15e7
hrs = np.linspace(0, 200, 100)
for H, c in [(4.7, "tab:blue"), (6.0, "tab:gray")]:
    Rsim = rate * (hrs / 8760) * YR / H
    ax.plot(hrs, Rsim, color=c, lw=1.4,
            label=f"CFD-DEM, H={H} m")
ax.axhspan(2.5, 2.9, color="tab:red", alpha=0.12)
ax.axhline(2.5, color="tab:red", lw=0.8, ls="--"); ax.axhline(2.9, color="tab:red", lw=0.8, ls="--")
ax.text(103, 2.35, "DSM top-width widening\n2.5–2.9 m/a", fontsize=6.5, color="tab:red")
ax.axvspan(83, 123, color="k", alpha=0.08)
ax.text(38, 3.6, "closure window\n83–123 h/a\n(=1.9–2.7% of thaw season)", fontsize=6.5)
ax.set_xlabel("Erosion-active flow duration within thaw season (h/a)")
ax.set_ylabel("Annual retreat (m/a)")
ax.legend(fontsize=6.5, loc="upper left")
ax.set_xlim(0, 200); ax.set_ylim(0, 5)
fig.tight_layout()
save(fig, "Fig11_validation_legacy_polluted_v5b")
print("Fig.2 / legacy polluted Fig.11 done")
