#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WP3 v5a/v5b vs v4 对照分析（预注册指标）
①形态 ②分析区坡面侵蚀体积速率 ③坡脚行为 ④-x 越界数 ⑥出口淤积
新指标: 分析区(x∈[1,2])坡面起源(y0>0.65)颗粒越过坡脚线(y<0.55)的体积/时间
"""
import numpy as np, re
from pathlib import Path

ROOT = Path("/path/to/cfdem/cases")
VP = 4/3*np.pi*0.0125**3   # 单颗粒体积 m³
LB = 3.0                    # 域长(x 全长, 速率按每米渠长给出时再除)

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].strip().split("\n")[0])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def dumps_of(case):
    return sorted((ROOT/case/"DEM"/"post").glob("dump*.liggghts_run"),
                  key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))

def analyze(case):
    ds = dumps_of(case)
    if not ds: return None
    s0, d0 = rd(ds[0])
    # 分析区坡面起源颗粒集
    src = {}
    for k, pid in enumerate(d0["id"]):
        if d0["y"][k] > 0.65 and 1.0 < d0["x"][k] < 2.0:
            src[int(pid)] = k
    series = []   # (t, 越线颗粒数, 域内总颗粒数, -x越界数)
    for f in ds:
        s, d = rd(f)
        t = (s - 150000) * 5e-6
        ids = d["id"].astype(int)
        pos = {int(p): k for k, p in enumerate(ids)}
        cross = sum(1 for p in src if p in pos and d["y"][pos[p]] < 0.55)
        # 坡面起源(全域, y0>0.65)颗粒现位于 x<0 的数量 (仅开放端可能)
        src_all = getattr(analyze, "_src_all", None)
        nx = sum(1 for k, p in enumerate(ids) if d["x"][k] < 0.0)
        series.append((t, cross, len(ids), nx))
    return np.array(series), ds

for case in ["bankSlope_v5a_Tt_U20", "bankSlope_v5b_Tt_U20", "bankSlope_v4_Tt_U20"]:
    out = analyze(case)
    if not out:
        print(f"{case}: 无数据(可能在跑)"); continue
    S, ds = out
    t, cross = S[:, 0], S[:, 1]
    # 末段速率(后半段线性)
    m = t > 0.5 * t[-1]
    if m.sum() > 3 and t[-1] > 1:
        rate = np.polyfit(t[m], cross[m], 1)[0]     # 颗/s
        vol_rate = rate * VP / 1.0                # m³/s (分析区宽1m, 即每米渠长)
        print(f"{case}: t={t[-1]:.1f}s, 分析区越线 {cross[-1]:.0f} 颗, "
              f"末段速率 {rate:.1f} 颗/s = {vol_rate:.2e} m³/(s·m), "
              f"域内剩余 {S[-1,2]:.0f}, x<0 颗粒 {S[-1,3]:.0f}")
    else:
        print(f"{case}: t={t[-1]:.2f}s (进行中), 越线 {cross[-1]:.0f}, 剩余 {S[-1,2]:.0f}, x<0 {S[-1,3]:.0f}")

# 出口端淤积 (v5b): x∈[2,2.7], y<0.6 平底床区颗粒层厚度
ds = dumps_of("bankSlope_v5b_Tt_U20")
if ds:
    s, d = rd(ds[-1])
    m = (d["x"] > 2.0) & (d["x"] < 2.7) & (d["y"] < 0.6)
    if m.sum() > 50:
        zb = d["z"][m]
        print(f"\nv5b 出口带床面颗粒层 z95 = {np.percentile(zb, 95):.3f} m (检查阈值 <0.02+粒径≈0.045)")
