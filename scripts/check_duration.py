#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""核查: 冻结/临界算例 3 s 内坡面流失数是否已达准稳态(平台期)
回答"为什么只模拟 3 s"的审稿质疑.
"""
import numpy as np, re
from pathlib import Path

ROOT = Path("/path/to/cfdem/cases")
D = 0.025

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    step = int(txt[1].strip().split("\n")[0])
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return step, {n: data[:, i] for i, n in enumerate(header)}

def lost_series(case):
    post = ROOT / case / "DEM" / "post"
    dumps = sorted(post.glob("dump*.liggghts_run"),
                   key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    _, d0 = rd(dumps[0])
    slope_ids = set(int(i) for k, i in enumerate(d0["id"]) if d0["y"][k] > 0.65)
    out = []
    for f in dumps:
        step, d = rd(f)
        ids = set(d["id"].astype(int))
        out.append((step * 5e-6, len(slope_ids - ids)))
    return np.array(out)

for case in ["bankSlope_v4_Tf_U30", "bankSlope_v4_Tf_U10",
             "bankSlope_v4_Tm_U30", "bankSlope_v4_Tm_U10",
             "bankSlope_v4_Tt_U20"]:
    ts = lost_series(case)
    # 末段(后 1/3 时间)流失增量 vs 总流失
    t, n = ts[:, 0], ts[:, 1]
    i2 = int(len(t) * 2 / 3)
    rate_tail = (n[-1] - n[i2]) / (t[-1] - t[i2])
    print(f"{case}: 总流失={n[-1]:.0f}, t=[{t[0]:.2f},{t[-1]:.1f}]s, "
          f"后1/3段流失速率={rate_tail:.1f} 颗/s "
          f"(占总量 {100*(n[-1]-n[i2])/max(n[-1],1):.0f}%)")
    # 打印时程采样点
    idx = np.linspace(0, len(t)-1, 8).astype(int)
    print("   t(s):", " ".join(f"{t[i]:.2f}" for i in idx))
    print("   Nlost:", " ".join(f"{n[i]:.0f}" for i in idx))
