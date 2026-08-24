#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""V&V 套件分析: v2a基线 vs 粗网格 vs 细步长 vs 冻结态 — 侵蚀量对比"""
import numpy as np
from pathlib import Path
import re

ROOT = Path("/path/to/cfdem/cases")
D_P = 0.02

def read_dump(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return {n: data[:, i] for i, n in enumerate(header)}

def stats(case):
    post = ROOT / case / "DEM" / "post"
    dumps = sorted(post.glob("dump*.liggghts_run"),
                   key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    d0, d1 = read_dump(dumps[0]), read_dump(dumps[-1])
    idx0 = {int(i): k for k, i in enumerate(d0["id"])}
    disps = []
    for k, pid in enumerate(d1["id"]):
        j = idx0.get(int(pid))
        if j is not None:
            disps.append(np.hypot(d1["x"][k] - d0["x"][j], d1["z"][k] - d0["z"][j]))
    disps = np.array(disps)
    return dict(n0=len(d0["id"]), n1=len(d1["id"]),
                lost=len(d0["id"]) - len(d1["id"]),
                moved=int(np.sum(disps > D_P)), maxd=disps.max())

print(f"{'算例':<22} {'初始':>7} {'末态':>7} {'冲出':>6} {'移动>1d':>8} {'最大位移m':>9}")
for c, note in [("bankSlope_v2a", "基线(融化态,E=1e9)"),
                ("bankSlope_v2a_meshC", "粗网格 4.4d"),
                ("bankSlope_v2a_dtF", "细步长 dt/2"),
                ("bankSlope_v2b", "冻结态 γ*=5e7")]:
    s = stats(c)
    print(f"{c:<22} {s['n0']:>7} {s['n1']:>7} {s['lost']:>6} {s['moved']:>8} {s['maxd']:>9.3f}  # {note}")

# 平床 U=1.0 起动情况
s = stats("bedShear")
print(f"\n{'bedShear (U=1.0m/s)':<22} {s['n0']:>7} {s['n1']:>7} {s['lost']:>6} {s['moved']:>8} {s['maxd']:>9.3f}")
