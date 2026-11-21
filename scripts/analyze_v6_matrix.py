#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""bankSlope_v6 全矩阵分析 (3 种子 → 均值±标准差)
指标: 分析区(x∈[1,2])坡面起源(y>0.65)颗粒越坡脚线(y<0.55)计数 + 末段速率
输出: data/analysis_output/v6_matrix.npy + 终端表格
"""
import numpy as np, re, sys
from pathlib import Path

from release_gates import (
    CORE_GROUPS,
    OPTIONAL_GROUPS,
    SEEDS,
    matrix_completeness_errors,
)

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")
VP = 4/3*np.pi*0.0125**3


def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    blk = txt[1]
    step = int(blk.strip().split("\n")[0])
    header = [l for l in blk.split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = blk.split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}


def analyze(case):
    post = ROOT/case/"DEM"/"post"
    ds = sorted(post.glob("dump*.liggghts_run"),
                key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    if len(ds) < 5:
        return None
    s0, d0 = rd(ds[0])
    src = set(int(p) for k, p in enumerate(d0["id"]) if d0["y"][k] > 0.65 and 1.0 < d0["x"][k] < 2.0)
    # 首次越线事件累计 (单调), 避免"当前越线"非单调伪影
    seen, cross_t = set(), []
    for f in ds[::2]:
        s, d = rd(f)
        ymap = {int(p): d["y"][k] for k, p in enumerate(d["id"])}
        seen |= {p for p in src if p in ymap and ymap[p] < 0.55}
        cross_t.append(((s - s0) * 5e-6, len(seen)))
    cross_t = np.array(cross_t)
    t, c = cross_t[:, 0], cross_t[:, 1]
    # 脉冲速率: 上升段 (c 从 5%→95% 终点值) 线性拟合
    cend = c[-1]
    if cend > 5:
        mr = (c > 0.05*cend) & (c < 0.95*cend)
        rate = np.polyfit(t[mr], c[mr], 1)[0] if mr.sum() > 2 else 0.0
        t95 = t[np.argmax(c >= 0.95*cend)]  # 饱和时间
    else:
        rate, t95 = 0.0, np.nan
    return dict(T=t[-1], cross=float(cend), rate=float(rate), vol=float(rate*VP), t95=float(t95))


def main():
    R = {}
    print(f"{'工况':<24}{'种子':>4}{'时长':>6}{'越线':>6}{'末段速率/s':>10}")
    for T, U in CORE_GROUPS + OPTIONAL_GROUPS:
        for sd in SEEDS:
            case = f"bankSlope_v6_{T}_{U}_{sd}"
            r = analyze(case)
            if r:
                R[(T, U, sd)] = r
                print(f"{case:<24}{sd:>4}{r['T']:>6.1f}{r['cross']:>6.0f}{r['rate']:>10.2f}")

    # scaleDrag=10 jointly scales drag, pressure-gradient and viscous forces.
    # It is an intentional single-seed combined-force sensitivity product. It is
    # retained independently and never counted as one of the three seed runs.
    for T in ("Tt", "Tf"):
        case = f"bankSlope_v6_{T}_U20_s1_sd10"
        r = analyze(case)
        if r:
            R[(T, "U20", "sd10")] = r
            print(f"{case:<24}{'sd10':>4}{r['T']:>6.1f}{r['cross']:>6.0f}{r['rate']:>10.2f}")

    errors = matrix_completeness_errors(R)
    if errors:
        print("\nFATAL: v6 矩阵不完整，禁止生成均值±std 汇总:", file=sys.stderr)
        for error in errors:
            print(f"  ✗ {error}", file=sys.stderr)
        print(f"未更新 {OUT/'v6_matrix.npy'}", file=sys.stderr)
        return 1

    OUT.mkdir(exist_ok=True)
    np.save(OUT/"v6_matrix.npy", R, allow_pickle=True)
    print("\n=== 汇总 (3 种子 均值±std) ===")
    print(f"{'热态':<4}{'U':>4} {'越线数':>16} {'末段速率/s':>16} {'m³/(s·m)':>16}")
    for T, U in CORE_GROUPS + OPTIONAL_GROUPS:
        rs = [R[(T, U, sd)] for sd in SEEDS if (T, U, sd) in R]
        if not rs:  # A wholly absent optional sensitivity group is legal.
            continue
        cr = [r["cross"] for r in rs]; ra = [r["rate"] for r in rs]; vo = [r["vol"] for r in rs]
        print(f"{T:<4}{U[1:]:<5}{np.mean(cr):>8.1f}±{np.std(cr):<6.1f} {np.mean(ra):>10.2f}±{np.std(ra):<6.2f}"
              f" {np.mean(vo):>10.2e}±{np.std(vo):<6.1e}")
    print(f"\n已存 {OUT/'v6_matrix.npy'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
