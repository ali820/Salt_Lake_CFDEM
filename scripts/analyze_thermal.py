#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
冻土温湿度监测数据分析 —— QSH-3# / QSH-4# 疏导槽岸坡
产出: 时深等值线图、冻融深度时程、水温时程、含水率剖面、统计表
"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

DATA = Path("/path/to/cfdem/data/地温湿度")
OUT = Path("/path/to/cfdem/data/analysis_output")
OUT.mkdir(exist_ok=True)

plt.rcParams.update({"figure.dpi": 150, "font.size": 9})


def load_ground_temp(xlsx, sheet):
    """返回 {电缆名: (depths np.array, DataFrame[date x depth])}"""
    hdr = pd.read_excel(xlsx, sheet_name=sheet, header=None, nrows=4)
    df = pd.read_excel(xlsx, sheet_name=sheet, header=None, skiprows=3)
    dates = pd.to_datetime(df[0], errors="coerce")
    groups = hdr.iloc[0].ffill()
    depths = hdr.iloc[2]
    out = {}
    cols = {}
    for c in range(1, hdr.shape[1]):
        gname = str(groups[c]).split("（")[0].split("(")[0].strip()
        try:
            d = float(depths[c])
        except (TypeError, ValueError):
            continue
        if not np.isfinite(d):
            continue
        cols.setdefault(gname, []).append((c, d))
    for gname, lst in cols.items():
        idx = [c for c, _ in lst]
        dep = np.array([d for _, d in lst])
        mat = df[idx].apply(pd.to_numeric, errors="coerce")
        mat.index = dates
        mat = mat[mat.index.notna()].sort_index()
        # 按深度排序
        order = np.argsort(dep)
        out[gname] = (dep[order], mat.iloc[:, order])
    return out


def thaw_depth(dates, dep, mat):
    """每年融化深度 = 0℃ 等温面最大深度(线性插值); 冻结期近地表为负温"""
    rec = []
    for t, row in mat.iterrows():
        v = row.values.astype(float)
        if np.all(np.isnan(v)):
            continue
        # 从上往下找 T>0 的最大连续深度
        dmax = 0.0
        for i in range(len(dep) - 1):
            if np.isnan(v[i]) or np.isnan(v[i + 1]):
                continue
            if v[i] > 0 and v[i + 1] <= 0:
                f = v[i] / (v[i] - v[i + 1])
                dmax = max(dmax, dep[i] + f * (dep[i + 1] - dep[i]))
            elif v[i] > 0 and i == len(dep) - 2:
                dmax = dep[i + 1]
        rec.append((t, dmax))
    s = pd.Series(dict(rec)).sort_index()
    return s


def plot_hovmoller(dates_dep_mat, title, fname, vmin=-8, vmax=12):
    dep, mat = dates_dep_mat
    fig, ax = plt.subplots(figsize=(10, 3.6))
    T = mat.T.values.astype(float)
    pc = ax.pcolormesh(mat.index, dep, T, cmap="RdBu_r", vmin=vmin, vmax=vmax,
                       shading="auto")
    ax.contour(mat.index, dep, T, levels=[0], colors="k", linewidths=0.8)
    ax.set_ylim(min(dep), min(8.0, max(dep)))  # 聚焦 0-8m(岸坡活动层范围)
    ax.invert_yaxis()
    ax.set_ylabel("Depth (m)")
    ax.set_title(title)
    fig.colorbar(pc, ax=ax, label="T (°C)")
    fig.tight_layout()
    fig.savefig(OUT / fname)
    plt.close(fig)


KEYS = {"QSH-3#": {"file": "QSH-3#日均地温.xlsx", "sheet": "日均值"},
        "QSH-4#": {"file": "QSH-4#日均地温.xlsx", "sheet": "日平均值"}}

summary_rows = []
for site, cfg in KEYS.items():
    cables = load_ground_temp(DATA / cfg["file"], cfg["sheet"])
    print(f"\n##### {site} 电缆: {list(cables.keys())}")
    for gname, (dep, mat) in cables.items():
        short = gname.replace("电缆", "").replace("号", "").strip()
        tag = f"{site}_{short}"
        plot_hovmoller((dep, mat), f"{site} {gname} ground T", f"hovmoller_{tag}.png")
        s = thaw_depth(mat.index, dep, mat)
        if len(s) > 30:
            yearly = s.groupby(s.index.year).max()
            for yr, v in yearly.items():
                summary_rows.append({"site": site, "cable": gname, "year": yr,
                                     "max_thaw_depth_m": round(v, 2)})
            print(f"  {gname}: 年最大融化深度 = {dict(yearly.round(2))}")

summary = pd.DataFrame(summary_rows)
summary.to_csv(OUT / "max_thaw_depth_summary.csv", index=False)
print("\n已保存:", OUT / "max_thaw_depth_summary.csv")
print("图件:", sorted(p.name for p in OUT.glob("hovmoller_*.png")))
