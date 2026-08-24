#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.4 年最大融化深度时程（多测点）— 投稿级"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
import pandas as pd
from pathlib import Path

OUT = Path("/path/to/cfdem/data/analysis_output")
df = pd.read_csv(OUT / "max_thaw_depth_summary.csv")

set_pub_style()
fig, ax = plt.subplots(figsize=(SINGLE * 1.25, SINGLE * 0.95))
series = [
    ("QSH-3#", "三号电缆", "o", "tab:blue", "Sec.3 shoulder"),
    ("QSH-3#", "四号电缆", "s", "tab:red", "Sec.3 toe"),
    ("QSH-3#", "五号电缆", "^", "tab:green", "Sec.3 center"),
    ("QSH-4#", "三号电缆", "o", "tab:cyan", "Sec.4 shoulder"),
    ("QSH-4#", "四号电缆", "s", "tab:orange", "Sec.4 toe"),
]
used = set()
for site, cable, mk, c, lbl in series:
    sub = df[(df.site == site) & (df.cable == cable)]
    sub = sub[sub.year <= 2024]                     # 2025 数据不完整
    if "center" in lbl:
        sub = sub[sub.year <= 2023]                 # 槽中心电缆 2024-10 起故障
    if len(sub) == 0:
        continue
    ls = "-" if site == "QSH-3#" else "--"
    label = lbl if lbl not in used else None
    used.add(lbl)
    ax.plot(sub.year, sub.max_thaw_depth_m, marker=mk, ls=ls, color=c, ms=4, lw=1.1, label=label)
ax.set_xlabel("Year")
ax.set_ylabel("Max. seasonal thaw depth (m)")
ax.legend(fontsize=6.8)
ax.grid(alpha=0.25, lw=0.4)
ax.set_xlim(2019.6, 2025.4)
fig.tight_layout()
save(fig, "Fig4_thaw_depth")
