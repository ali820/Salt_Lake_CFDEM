#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""有效融化时间占比 η 统计（Fig.12 预测的输入）
η = 一年中"坡脚土体温度 > 阈值"的天数占比（分深度、分阈值）
数据: QSH-3# 四号电缆(坡脚孔) 日均地温
"""
import pandas as pd
import numpy as np
from pathlib import Path

DATA = Path("/path/to/cfdem/data/地温湿度")

def load_cable(xlsx, sheet, cable_kw):
    hdr = pd.read_excel(xlsx, sheet_name=sheet, header=None, nrows=4)
    df = pd.read_excel(xlsx, sheet_name=sheet, header=None, skiprows=3)
    dates = pd.to_datetime(df[0], errors="coerce")
    groups = hdr.iloc[0].ffill()
    depths = hdr.iloc[2]
    names = [str(g) for g in groups]
    target = None
    for c in range(1, hdr.shape[1]):
        if cable_kw in names[c]:
            target = names[c]
            break
    cols = [c for c in range(1, hdr.shape[1]) if names[c] == target]
    dep, idx = [], []
    for cc in cols:
        try:
            d = float(depths[cc])
            if np.isfinite(d):
                dep.append(d); idx.append(cc)
        except (TypeError, ValueError):
            pass
    mat = df[idx].apply(pd.to_numeric, errors="coerce")
    mat.index = dates
    mat = mat[mat.index.notna()].sort_index()
    order = np.argsort(dep)
    return np.array(dep)[order], mat.iloc[:, order]

dep, mat = load_cable(DATA / "QSH-3#日均地温.xlsx", "日均值", "四号电缆")
print(f"坡脚孔: 深度 {dep[:6]}... m, {len(mat)} 天")

# 关注浅层(坡脚活动带): 0.5, 1.0, 2.0 m
thresholds = [0.0, -0.3]
depth_sel = [0.5, 1.0, 2.0]
years = range(2021, 2026)

print(f"\n{'年份':<6}{'深度':>6}" + "".join(f"T>{th:>5}℃" for th in thresholds) + "   (占全年天数比)")
eta_table = {}
for yr in years:
    sub = mat[mat.index.year == yr]
    if len(sub) < 300:
        continue
    for dd in depth_sel:
        j = np.argmin(np.abs(dep - dd))
        col = sub.iloc[:, j]
        row = f"{yr:<6}{dd:>4.1f}m"
        for th in thresholds:
            frac = (col > th).mean()
            row += f"   {frac:6.3f}"
            eta_table[(yr, dd, th)] = frac
        print(row)

# 同时统计渠道水温(LA3W 六号电缆) >0℃ 的时间占比(过流期)
dep6, mat6 = load_cable(DATA / "QSH-3#日均地温.xlsx", "日均值", "六号电缆")
if mat6 is not None:
    print(f"\n渠道水温缆: 深度(自渠底向上) {dep6[:5]}...")
    for yr in years:
        sub = mat6[mat6.index.year == yr]
        if len(sub) < 300:
            continue
        # 水下测点(深度>0.6m 为水下)
        col = sub.iloc[:, 2]  # 1.6m 水深附近
        print(f"{yr}: 水温>0℃ 天数比 = {(col > 0).mean():.3f}")
