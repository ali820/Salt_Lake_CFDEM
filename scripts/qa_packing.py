#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""初始堆积 QA: 孔隙率(分区+z向剖面) + 配位数分布
用法: python3 qa_packing.py <dump文件> [更多dump...]
输出: 终端报告 + qa_packing_report.txt(多文件时追加)
"""
import sys, numpy as np
from pathlib import Path

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    blk = txt[1]
    step = int(blk.strip().split("\n")[0])
    header = [l for l in blk.split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = blk.split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def coordination(x, y, z, r, tol=1.002):
    """均匀网格链表法数接触: dist < (ri+rj)*tol"""
    pts = np.column_stack([x, y, z])
    rc = 2 * r.max() * tol
    cell = np.floor(pts / rc).astype(int)
    from collections import defaultdict
    cells = defaultdict(list)
    for i, c in enumerate(cell):
        cells[tuple(c)].append(i)
    Z = np.zeros(len(pts), dtype=int)
    for c, idx in cells.items():
        idx = np.asarray(idx)
        # 收集 27 邻胞候选
        cand = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    cand += cells.get((c[0]+dx, c[1]+dy, c[2]+dz), [])
        cand = np.asarray(cand)
        if len(cand) == 0:
            continue
        d2 = ((pts[idx, None, :] - pts[cand][None, :, :])**2).sum(-1)
        touch = d2 < ((r[idx, None] + r[cand][None]) * tol)**2
        # 排除自配对: cand 中等于自身的列
        ii, jj = np.nonzero(touch)
        keep = idx[ii] != cand[jj]
        for a in idx[ii[keep]]:
            Z[a] += 1
    return Z

def qa(f):
    step, d = rd(f)
    x, y, z, r = d["x"], d["y"], d["z"], d["radius"]
    n = len(x)
    Vp = 4/3*np.pi*r**3
    # --- 分区孔隙率 ---
    # 坡体楔形内部(留 2d 边距避免边界): y∈[0.65+2r~ , 2.95], z < (y-0.6)/3 - 2r, z>2r
    rep = [f"文件: {f}  (step={step}, N={n})"]
    m_slope = (y > 0.75) & (y < 2.9) & (z > 0.05) & (z < (y-0.6)/3 - 0.05)
    # 楔形取样区体积: 数值积分
    ys = np.linspace(0.75, 2.9, 200)
    V_slope_box = np.trapezoid(np.maximum((ys-0.6)/3 - 0.05 - 0.05, 0), ys) * 3.0  # ×x长3m
    vf_slope = Vp[m_slope].sum() / V_slope_box if V_slope_box > 0 else np.nan
    m_bed = (y > 0.05) & (y < 0.5) & (z > 0.05) & (z < 0.25)
    V_bed = 0.45 * 0.20 * 3.0
    vf_bed = Vp[m_bed].sum() / V_bed
    rep.append(f"[孔隙率] 坡体内部(边距5cm): φ={1-vf_slope:.3f} (固相分数 {vf_slope:.3f}, N={m_slope.sum()})")
    rep.append(f"[孔隙率] 平床区 z∈[0.05,0.25]: φ={1-vf_bed:.3f} (N={m_bed.sum()})")
    # z 向剖面(仅平床区, 边界干净)
    bins = np.arange(0.0, 0.55, 0.05)
    prof = []
    for z0, z1 in zip(bins[:-1], bins[1:]):
        m = (y > 0.05) & (y < 0.55) & (z >= z0) & (z < z1)
        # 按球心所在层近似
        v = Vp[m].sum(); V = 0.5*(z1-z0)*3.0
        prof.append(f"    z=[{z0:.2f},{z1:.2f}): φ={1-v/V:.3f} (N={m.sum()})")
    rep.append("[孔隙率 z 剖面, 平床区 y<0.55]\n" + "\n".join(prof))
    # --- 配位数 ---
    Z = coordination(x, y, z, r)
    m_in = m_slope | m_bed
    rep.append(f"[配位数] 内部颗粒(N={m_in.sum()}): 均值={Z[m_in].mean():.2f}, "
               f"中位={np.median(Z[m_in]):.0f}, 浮动颗粒(Z=0)占比={np.mean(Z[m_in]==0):.2%}, "
               f"Z<4 占比={np.mean(Z[m_in]<4):.2%}")
    hist = np.bincount(Z[m_in], minlength=13)[:13]
    rep.append("[Z 分布] " + " ".join(f"{i}:{c}" for i, c in enumerate(hist) if c > 0))
    out = "\n".join(rep)
    print(out + "\n")
    with open(Path(__file__).parent / "qa_packing_report.txt", "a") as fh:
        fh.write(out + "\n\n")

if __name__ == "__main__":
    for f in sys.argv[1:]:
        qa(f)
