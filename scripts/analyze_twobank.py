#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""P1-3a: 两岸分离的后退量测 (3#剖面 2022→2023)
步骤:
1. 竖直: 4 角稳定区平面倾斜校正 (同 make_Fig211)
2. 水平: 网格搜索 dx,dy 使 4 角稳定区高程差 MAD 最小 → 量化水平配准残差
3. 每个里程断面: zref = min(2022断面槽区)+3.0 m, 分别找左/右岸 zref 交点位置
   → 单岸后退量 (消除"上口展宽=单岸后退×2?"的因子2歧义)
"""
import rasterio
import numpy as np
from pathlib import Path

UAV = Path("/path/to/cfdem/data/无人机")
SEARCH_RADIUS_M = 5.0
SEARCH_STEP_M = 0.5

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

x22, y22, z22 = load_dsm(UAV / "22/3剖面/3剖面_dsm.tif")
x23, y23, z23 = load_dsm(UAV / "23年/3剖面/3剖面_dsm.tif")

# ---- 1. 竖直平面校正 (同 Fig.2 流程) ----
corners = [(x22.min()+20, x22.min()+100, y22.max()-120, y22.max()-40),
           (x22.min()+20, x22.min()+100, y22.min()+40, y22.min()+120),
           (x22.max()-100, x22.max()-20, y22.max()-120, y22.max()-40),
           (x22.max()-100, x22.max()-20, y22.min()+40, y22.min()+120)]
cx = np.array([(c[0]+c[1])/2 for c in corners]); cy = np.array([(c[2]+c[3])/2 for c in corners])
offs = np.array([patch_med(x23, y23, z23, *c) - patch_med(x22, y22, z22, *c) for c in corners])

# ---- 2. 水平配准: 网格搜索 ----
def shift_cost(dx, dy):
    """四角稳定区在 (dx,dy) 平移后的高程差 MAD (相对竖直校正的修正量)"""
    res = []
    for c in corners:
        m22 = patch_med(x22, y22, z22, *c)
        m23 = patch_med(x23 + dx, y23 + dy, z23, *c)
        res.append(m23 - m22)
    res = np.array(res)
    return np.median(np.abs(res - np.median(res)))  # 平面分量之外的残差

best = (0, 0, 1e9)
for dx in np.arange(-SEARCH_RADIUS_M, SEARCH_RADIUS_M + 0.01, SEARCH_STEP_M):
    for dy in np.arange(-SEARCH_RADIUS_M, SEARCH_RADIUS_M + 0.01, SEARCH_STEP_M):
        cost = shift_cost(dx, dy)
        if cost < best[2]:
            best = (dx, dy, cost)
dx0, dy0, cost0 = best
if abs(dx0) >= 4.9 or abs(dy0) >= 4.9 or cost0 > 0.5:
    print(f"[水平配准] 度量不可用(最优在边界或残差过大 dx={dx0},dy={dy0},MAD={cost0:.2f}) → 不做水平校正, 记为不确定度来源")
    dx0 = dy0 = 0.0
print(f"[水平配准] 最优平移 dx={dx0:+.2f} m, dy={dy0:+.2f} m, 稳定区残差 MAD={cost0:.3f} m")
print(f"          (搜索±{SEARCH_RADIUS_M:g}m, 步长{SEARCH_STEP_M:g}m; 残差即水平错位引起的高程不一致量级)")

# 应用: x23/y23 坐标系平移 + 竖直平面校正(含平移修正)
offs = np.array([patch_med(x23 + dx0, y23 + dy0, z23, *c) - patch_med(x22, y22, z22, *c) for c in corners])
A = np.column_stack([np.ones(4), cx, cy])
coef, *_ = np.linalg.lstsq(A, offs, rcond=None)
X23, Y23 = np.meshgrid(x23 + dx0, y23 + dy0)
z23a = z23 - (coef[0] + coef[1]*X23 + coef[2]*Y23)
resid = offs - (coef[0] + coef[1]*cx + coef[2]*cy)
print(f"[竖直校正] 平面残差: {np.round(resid,3)} m (max |{np.abs(resid).max():.2f}|)")

# ---- 3. 两岸分离量测 ----
eastings = [549300, 549400, 549500, 549600]
print(f"\n{'里程':>10} {'岸别':>4} {'2022位置':>9} {'2023位置':>9} {'后退(m)':>8}")
allr = {"left": [], "right": []}
for xe in eastings:
    j22 = np.argmin(np.abs(x22 - xe)); j23 = np.argmin(np.abs(x23 + dx0 - xe))
    p22 = z22[:, j22]; p23 = z23a[:, j23]
    # 槽中心 (2022 断面槽区最低点)
    # 槽中心: 全断面最低点 (槽底为栅格内最低地物)
    fin = np.isfinite(p22)
    if fin.sum() < 10:
        print(f"K0+{xe-eastings[0]:03d}   [断面有效点不足, 跳过]"); continue
    yc = y22[fin][np.argmin(p22[fin])]
    zref = np.nanmin(p22) + 3.0
    for side, sel in [("左", y22 < yc), ("右", y22 > yc)]:
        idx = np.where(sel)[0]
        def cross(p, yv):
            ii = idx[np.isfinite(p[idx])]
            # 从槽中心向外找第一个 z>zref 的点, 线性插值
            order = np.argsort(np.abs(yv[ii]-yc))
            ii = ii[order]
            for k in range(len(ii)-1):
                a, b = ii[k], ii[k+1]
                if (p[a]-zref)*(p[b]-zref) <= 0 and abs(yv[a]-yv[b])>1e-6:
                    return yv[a] + (zref-p[a])*(yv[b]-yv[a])/(p[b]-p[a])
            return np.nan
        p22c = cross(p22, y22); p23c = cross(p23, y23 + dy0)
        r = abs(p23c - p22c)
        # 方向判定: 左岸 y 减小为后退, 右岸 y 增大为后退
        sign = -1 if side == "左" else 1
        r_signed = sign*(p23c - p22c)
        allr["left" if side == "左" else "right"].append(r_signed)
        print(f"K0+{xe-eastings[0]:03d}   {side}   {p22c:9.1f} {p23c:9.1f} {r_signed:>8.2f}")

L, R = np.array(allr["left"]), np.array(allr["right"])
print(f"\n左岸后退: {np.nanmean(L):.2f}±{np.nanstd(L):.2f} m/a (n={(~np.isnan(L)).sum()})")
print(f"右岸后退: {np.nanmean(R):.2f}±{np.nanstd(R):.2f} m/a (n={(~np.isnan(R)).sum()})")
print(f"上口展宽(两岸合计): {np.nanmean(L)+np.nanmean(R):.2f} m/a")
print(f"单岸代表值(若两岸均后退, 模型对比目标): {(np.nanmean(L)+np.nanmean(R))/2:.2f} m/a; "
      f"若侵蚀集中于单岸: {max(np.nanmean(L),np.nanmean(R)):.2f} m/a")
