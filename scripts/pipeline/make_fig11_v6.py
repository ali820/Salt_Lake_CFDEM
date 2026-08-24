#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.11 能力-需求一致性 (v6): 年后退 vs 侵蚀活跃时间 + 靶标带 — 数据: v6_matrix.npy"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *

R = np.load("/path/to/cfdem/data/analysis_output/v6_matrix.npy", allow_pickle=True).item()
rs = [R[("Tt","U20",s)]["vol"] for s in ("s1","s2","s3") if ("Tt","U20",s) in R]
rate, rate_e = np.mean(rs), np.std(rs)
YR = 3.15e7

set_pub_style()
fig, ax = plt.subplots(figsize=(SINGLE*1.2, SINGLE*0.95))
hrs = np.linspace(0, 40, 100)
for H, c in [(4.7, "tab:blue"), (6.0, "tab:gray")]:
    Rsim = rate*(hrs/8760)*YR/H
    ax.plot(hrs, Rsim, color=c, lw=1.3, label=f"CFD-DEM, H = {H} m")
    ax.fill_between(hrs, (rate-rate_e)*(hrs/8760)*YR/H, (rate+rate_e)*(hrs/8760)*YR/H,
                    color=c, alpha=0.15, lw=0)
ax.axhspan(2.5, 2.9, color="tab:red", alpha=0.12)
ax.axhspan(1.3, 5.2, color="tab:red", alpha=0.05)
ax.text(32, 2.62, "DSM widening 2.5–2.9 m/a", fontsize=6.5, color="tab:red", ha="center")
ax.text(32, 4.6, "per-bank uncertainty band 1.3–5.2 m/a", fontsize=6, color="tab:red", ha="center", alpha=0.8)
ax.axvspan(4, 19, color="k", alpha=0.08)
ax.text(24, 0.7, "closure window 4–19 h/a\n(0.1–0.4% of thaw season)", fontsize=6.5, ha="center")
ax.set_xlabel("Erosion-active flow duration within thaw season (h/a)")
ax.set_ylabel("Annual retreat (m/a)")
ax.set_xlim(0, 40); ax.set_ylim(0, 6.2)
ax.legend(fontsize=6.5, loc="upper left")
ax.set_title("Capacity–demand consistency (U = 2 m/s pulse rate)", fontsize=8, loc="left")
fig.tight_layout()
save(fig, "Fig11_validation")
print("Fig.11 done")
