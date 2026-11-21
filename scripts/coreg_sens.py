#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""水平配准敏感性与 Nuth-Kääb 估计
分三步：
A) 逐字复刻 hpc_extract_dsm.py 的权威管线，验证能在原始 DSM 上复现 R2 的 ΔWref；
B) Nuth–Kääb 估计：垂向平面改正后，在稳态且坡度足够的像元上拟合
   dz = a*cos(asp-b)*tan(slope) + c，a 为水平位移幅值、b 为方向；
   实现中 np.gradient 给出的梯度幅值已经是 tan(slope)，不得再次取正切。
C) 敏感性：对 2023 断面采样施加 dx,dy ∈ {-3..3} m 的合成位移，重算 ΔWref。
输出 coreg_sens_results_nkfix.json 与 coreg_sens_qa_nkfix.png；旧结果保留用于审计
"""
import json
import os
import numpy as np
import rasterio
from scipy.ndimage import map_coordinates
from pathlib import Path

BASE = Path(os.environ.get("CHANNEL_WATER_COREG_DIR", Path(__file__).resolve().parent))
OUTPUT_RESULTS = BASE / "coreg_sens_results_nkfix.json"
OUTPUT_QA = BASE / "coreg_sens_qa_nkfix.png"
NK_MODEL = "downslope_aspect_gradient_magnitude_no_second_tan_nonnegative_amplitude"
DSM = BASE / "dsm"
FILES = {
    "s3": ("s3_2022_dsm.tif", "s3_2023_dsm.tif"),
    "s4": ("s4_2022_dsm.tif", "s4_2023_dsm.tif"),
}
# 权威 JSON 中的实际断面与走廊中心
REF = {
    "s3": dict(eastings=[549290.4493857685, 549465.0, 549552.0, 549639.0],
               corridor=3923175.9002386956,
               r2=[2.542, 2.858, 2.776, 2.546]),
    "s4": dict(eastings=[550238.0, 550332.0, 550427.0, 550521.0, 550615.0],
               corridor=None,  # 从 JSON 读
               r2=None),
}
_REF_LOADED = False


def load_reference():
    """Load project-specific sections only for a full run, not for unit tests."""
    global _REF_LOADED
    if _REF_LOADED:
        return
    source = BASE.parent / "data" / "hpc_reduced" / "uav_dsm_cross_sections_verified.json"
    payload = json.loads(source.read_text(encoding="utf-8"))
    for tag, key in (("s3", "QSH-3"), ("s4", "QSH-4")):
        site = payload["sections"][key]
        REF[tag]["eastings"] = [s["easting_m"] for s in site["sections"]]
        REF[tag]["corridor"] = site["corridor_center_northing_m"]
    _REF_LOADED = True


def load_dsm(path, decimation=4):
    with rasterio.open(path) as dataset:
        array = dataset.read(1, masked=True)[::decimation, ::decimation].astype(float)
        bounds = dataset.bounds
        transform = dataset.transform
    ny, nx = array.shape
    x = np.linspace(bounds.left, bounds.right, nx)
    y = np.linspace(bounds.top, bounds.bottom, ny)
    # 降采样网格的仿射：像元尺寸放大 decimation 倍
    transform_d = transform * rasterio.Affine(decimation, 0, 0, 0, decimation, 0)
    return x, y, np.ma.filled(array, np.nan), transform_d


def patch_median(x, y, z, bounds):
    x0, x1, y0, y1 = bounds
    xm = (x >= x0) & (x <= x1)
    ym = (y >= y0) & (y <= y1)
    return float(np.nanmedian(z[np.ix_(ym, xm)]))


def align_plane(x22, y22, z22, x23, y23, z23):
    corners = [
        (x22.min() + 20, x22.min() + 100, y22.max() - 120, y22.max() - 40),
        (x22.min() + 20, x22.min() + 100, y22.min() + 40, y22.min() + 120),
        (x22.max() - 100, x22.max() - 20, y22.max() - 120, y22.max() - 40),
        (x22.max() - 100, x22.max() - 20, y22.min() + 40, y22.min() + 120),
    ]
    cx = np.array([(i[0] + i[1]) / 2 for i in corners])
    cy = np.array([(i[2] + i[3]) / 2 for i in corners])
    offsets = np.array([patch_median(x23, y23, z23, i) - patch_median(x22, y22, z22, i) for i in corners])
    design = np.column_stack([np.ones(4), cx, cy])
    coefficients, *_ = np.linalg.lstsq(design, offsets, rcond=None)
    xx, yy = np.meshgrid(x23, y23)
    aligned = z23 - (coefficients[0] + coefficients[1] * xx + coefficients[2] * yy)
    return aligned, coefficients


def top_width(y, z, reference_elevation):
    below = np.isfinite(z) & (z < reference_elevation)
    indices = np.where(below)[0]
    if len(indices) == 0:
        return None
    groups = np.split(indices, np.where(np.diff(indices) > 3)[0] + 1)
    main = max(groups, key=len)
    return float(abs(y[main[-1]] - y[main[0]]))


def dwref_one_section(x22, y22, prof22, x23, y23, z23, transform23, easting, corridor,
                      dx=0.0, dy=0.0, zref_offset=3.0):
    """权威宽度口径；2023 剖面按 (dx,dy) 平移采样（transform23 为降采样网格的仿射）"""
    j22 = int(np.argmin(np.abs(x22 - easting)))
    p22 = prof22[:, j22]
    win = np.isfinite(p22) & (np.abs(y22 - corridor) <= 110.0)
    if win.sum() < 20:
        return None
    reference = float(np.nanmin(p22[win]) + zref_offset)
    w22 = top_width(y22[win], p22[win], reference)
    # 2023: 平移采样（map_coordinates 像素坐标）
    inv = ~transform23
    cols, rows = inv * (x22[j22] + dx, y22 + dy)
    p23 = map_coordinates(z23, [rows, cols], order=1, mode="constant", cval=np.nan)
    win23 = np.isfinite(p23) & (np.abs(y22 - corridor) <= 110.0)
    if win23.sum() < 20:
        return None
    w23 = top_width(y22[win23], p23[win23], reference)
    if w22 is None or w23 is None:
        return None
    return dict(reference=reference, w22=w22, w23=w23, dw=w23 - w22)


def nuth_kaab(x22, y22, z22, x23, y23, z23a, tr23):
    """在垂向平面改正后的 DoD 上做 NK 估计；只用坡度>1.5° 且两期皆有效的像元。
    2023 先按 2022 网格采样再求 DoD（两期网格形状不同）。"""
    xx22, yy22 = np.meshgrid(x22, y22)
    inv23 = ~tr23
    cols, rows = inv23 * (xx22.ravel(), yy22.ravel())
    z23_on22 = map_coordinates(z23a, [rows.reshape(z22.shape), cols.reshape(z22.shape)],
                               order=1, mode="constant", cval=np.nan)
    gy, gx = np.gradient(z22, 0.12)  # decim=4 → 0.12 m
    slope = np.hypot(gx, gy)
    # 下坡方向，自北顺时针；与 dz=-dx*gx-dy*gy 及输出 dx,dy 约定一致。
    aspect = np.arctan2(-gx, -gy)
    # 排除渠道 corridor：用 relief
    from scipy.ndimage import gaussian_filter
    zbig = gaussian_filter(np.nan_to_num(z22, nan=np.nanmedian(z22)), 30.0 / 0.12)
    relief = z22 - zbig
    dz = z23_on22 - z22
    m = (slope > np.tan(np.radians(1.5))) & np.isfinite(dz) & (np.abs(relief) < 1.0)
    if m.sum() < 5000:
        return None
    s, asp, d = slope[m], aspect[m], dz[m]
    # slope 已是 tan(坡角)，设计矩阵直接使用 s，避免重复取正切。
    # dz = a*cos(asp-b)*tan(slope) + c；网格搜索 b，线性解 a,c
    best = None
    for b in np.linspace(0, 2 * np.pi, 361):
        X = np.column_stack([np.cos(asp - b) * s, np.ones_like(d)])
        coef, *_ = np.linalg.lstsq(X, d, rcond=None)
        r = d - X @ coef
        rmse = np.sqrt(np.mean(r ** 2))
        if best is None or rmse < best[0]:
            best = (rmse, coef[0], b, coef[1])
    rmse, a, b, c = best
    # a*cos(asp-b) 中负幅值与反向 b 等价；统一为非负幅值，消除输出歧义。
    if a < 0:
        a = -a
        b = (b + np.pi) % (2 * np.pi)
    return dict(shift_m=float(a), dir_from_north_rad=float(b),
                dx=float(a * np.sin(b)), dy=float(a * np.cos(b)),
                rmse=float(rmse), n=int(m.sum()))


def run_tile(tag):
    load_reference()
    print(f"\n===== {tag} =====")
    f22, f23 = FILES[tag]
    x22, y22, z22, tr22 = load_dsm(DSM / f22)
    x23, y23, z23, tr23 = load_dsm(DSM / f23)
    z23a, coef = align_plane(x22, y22, z22, x23, y23, z23)
    eastings, corridor = REF[tag]["eastings"], REF[tag]["corridor"]

    # A) 复刻验证（dx=dy=0）
    base = [dwref_one_section(x22, y22, z22, x23, y23, z23a, tr23, e, corridor)
            for e in eastings]
    dw0 = [b["dw"] for b in base if b]
    print(f"A 复刻 ΔWref: {[round(v,3) for v in dw0]}")
    if REF[tag]["r2"]:
        print(f"  R2 审计值: {REF[tag]['r2']}")
    # 只用基准态下有效的断面（排除道路/构筑物所在不可用断面）
    valid_eastings = [e for e, b in zip(eastings, base) if b is not None]

    # B) Nuth–Kääb 水平位移估计
    nk = nuth_kaab(x22, y22, z22, x23, y23, z23a, tr23)
    if nk:
        print(f"B NK 估计: 幅值 {nk['shift_m']:.3f} m, dx={nk['dx']:+.3f}, dy={nk['dy']:+.3f}, "
              f"rmse={nk['rmse']:.3f} m (n={nk['n']})")
    else:
        print("B NK 估计：可用像元不足")

    # C) 合成位移敏感性
    shifts = sorted(set([0.0, -1, 1, -2, 2, -3, 3] +
                        ([round(nk["dx"], 1), round(nk["dy"], 1)] if nk else [0.0])))
    sens = {}
    for dx in shifts:
        for dy in shifts:
            rows = [dwref_one_section(x22, y22, z22, x23, y23, z23a, tr23, e, corridor,
                                      dx=dx, dy=dy) for e in valid_eastings]
            dws = [r["dw"] for r in rows if r]
            if dws:
                sens[f"{dx:+.1f},{dy:+.1f}"] = dict(values=[round(v, 3) for v in dws],
                                                    mean=float(np.mean(dws)))
    means = np.array([v["mean"] for v in sens.values()])
    print(f"C 敏感性: ΔWref 均值范围 [{means.min():.3f}, {means.max():.3f}] m，"
          f"相对零位移均值 {sens['+0.0,+0.0']['mean']:.3f} m")

    return dict(base_dw=dw0, nk=nk, sensitivity=sens, plane=coef.tolist(), nk_model=NK_MODEL)


def qa_figure(allout):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, (tag, out) in zip(axes, allout.items()):
        sens = out["sensitivity"]
        grid = sorted(sens.keys())
        dxs = sorted({float(k.split(",")[0]) for k in grid})
        # 沿 dy=0 与 dx=0 两条线 + 全场散点
        xs, ys_, ms = [], [], []
        for k, v in sens.items():
            dx, dy = map(float, k.split(","))
            xs.append(dx); ys_.append(dy); ms.append(v["mean"])
        sc = ax.scatter(xs, ys_, c=ms, cmap="viridis", s=60)
        ax.axhline(0, color="0.5", lw=0.6); ax.axvline(0, color="0.5", lw=0.6)
        base = sens["+0.0,+0.0"]["mean"]
        ax.set_title(f"{tag}: mean ΔWref under shift (base {base:.2f} m)", fontsize=9)
        ax.set_xlabel("dx (m)"); ax.set_ylabel("dy (m)")
        fig.colorbar(sc, ax=ax, label="mean ΔWref (m)")
    fig.tight_layout()
    fig.savefig(OUTPUT_QA, dpi=140)
    print(f"QA 图已保存 {OUTPUT_QA.name}")


def main():
    out = {tag: run_tile(tag) for tag in ("s3", "s4")}
    with open(OUTPUT_RESULTS, "w", encoding="utf-8") as fp:
        json.dump(out, fp, ensure_ascii=False, indent=1)
    qa_figure(out)
    print(f"\n已写出 {OUTPUT_RESULTS.name}")


if __name__ == "__main__":
    main()
