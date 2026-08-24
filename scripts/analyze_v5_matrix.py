#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v5b 全矩阵分析（新指标: 分析区坡面→河槽输运）
输出: 各工况越线颗粒数/末段速率/坡脚迁移 → regime 相图数据 + 验证链输入
"""
import numpy as np, re, sys
from pathlib import Path

ROOT = Path("/path/to/cfdem/cases")
VP = 4/3*np.pi*0.0125**3

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].strip().split("\n")[0])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def analyze(case):
    post = ROOT/case/"DEM"/"post"
    ds = sorted(post.glob("dump*.liggghts_run"), key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    if not ds: return None
    s0, d0 = rd(ds[0])
    # 分析区坡面起源
    src_ids = set(int(p) for k, p in enumerate(d0["id"]) if d0["y"][k] > 0.65 and 1.0 < d0["x"][k] < 2.0)
    cross_t, n_t = [], []
    for f in ds[::2]:  # 隔帧提速
        s, d = rd(f)
        t = (s - 150000) * 5e-6
        ids = d["id"].astype(int)
        ymap = {}
        for k, p in enumerate(ids):
            pi = int(p)
            if pi in src_ids:
                ymap[pi] = d["y"][k]
        cross = sum(1 for p in src_ids if p in ymap and ymap[p] < 0.55)
        cross_t.append((t, cross))
    cross_t = np.array(cross_t)
    t, c = cross_t[:,0], cross_t[:,1]
    m = t > 0.5*t[-1]
    rate = np.polyfit(t[m], c[m], 1)[0] if m.sum() > 2 else 0.0
    return dict(T=t[-1], cross=c[-1], rate=rate, vol=rate*VP)

print(f"{'工况':<26}{'时长':>5}{'越线颗数':>9}{'末段速率/s':>10}{'m³/(s·m)':>11}")
R = {}
for T, lbl in [("Tf","冻结"), ("Tm","临界"), ("Tt","融化")]:
    for U in ["10","20","30"]:
        case = f"bankSlope_v5b_{T}_U{U}"
        r = analyze(case)
        if r:
            R[(T,U)] = r
            print(f"{case:<26}{r['T']:>5.1f}{r['cross']:>9.0f}{r['rate']:>10.1f}{r['vol']:>11.2e}")
np.save("/path/to/cfdem/data/analysis_output/v5b_matrix.npy", R, allow_pickle=True)
print("已存 v5b_matrix.npy")
