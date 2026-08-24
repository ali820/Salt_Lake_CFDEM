#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.10 相图 (v6): 热态×流速, 首次越线事件 3种子均值±std — 数据: v6_matrix.npy"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *

R = np.load("/path/to/cfdem/data/analysis_output/v6_matrix.npy", allow_pickle=True).item()
Ts = ["Tf","Tm","Tt"]; Tl = ["frozen\n−1 °C","critical\n−0.3 °C","thawed\n≥0 °C"]
Us = ["U10","U20","U30"]; Ul = ["1","2","3"]
# U15 只有 Tt —— 单独标注
u15 = [R[("Tt","U15",s)]["cross"] for s in ("s1","s2","s3") if ("Tt","U15",s) in R]

set_pub_style()
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(DOUBLE, 62*MM), gridspec_kw={"width_ratios":[1.25,1]})

M = np.zeros((3,3)); E = np.zeros((3,3))
for i,T in enumerate(Ts):
    for j,U in enumerate(Us):
        v=[R[(T,U,s)]["cross"] for s in ("s1","s2","s3") if (T,U,s) in R]
        M[i,j]=np.mean(v); E[i,j]=np.std(v)
Mlog = np.log10(M+0.4)  # 0→log0.4
im = ax.imshow(Mlog, cmap="RdYlBu_r", aspect="auto", vmin=np.log10(0.4), vmax=np.log10(1200))
for i in range(3):
    for j in range(3):
        txt = "0" if M[i,j]<2 else f"{M[i,j]:.0f}±{E[i,j]:.0f}"
        ax.text(j, i, txt, ha="center", va="center", fontsize=7.5,
                color="white" if M[i,j]>60 else "black")
ax.set_xticks(range(3)); ax.set_xticklabels(Ul)
ax.set_yticks(range(3)); ax.set_yticklabels(Tl)
ax.set_xlabel("mean flow velocity U (m/s)")
ax.set_title("(a) Regime map: first-crossing grains per 10 s\n(3-seed mean ± std; cell colour log-scaled)", fontsize=8, loc="left")
cb = plt.colorbar(im, ax=ax, shrink=0.8)
cb.set_ticks(np.log10([1,10,100,1000])); cb.set_ticklabels(["1","10","100","1000"])

# (b) 融化态脉冲时程: 需从 dump 重算? 用 npy 无此数据 —— 画速率-流速关系
rts, rts_e = [], []
for U in Us:
    v=[R[("Tt",U,s)]["rate"] for s in ("s1","s2","s3") if ("Tt",U,s) in R]
    rts.append(np.mean(v)); rts_e.append(np.std(v))
# 加 U15 — 干净的 4 点数组 (U10/U15/U20/U30)
u15r=[R[("Tt","U15",s)]["rate"] for s in ("s1","s2","s3") if ("Tt","U15",s) in R]
xu=[1.0, 1.5, 2.0, 3.0]
yu=[rts[0], np.mean(u15r), rts[1], rts[2]]
ye=[rts_e[0], np.std(u15r), rts_e[1], rts_e[2]]
ax2.errorbar(xu, yu, yerr=ye, fmt="o-", color="tab:blue", ms=4, lw=1.1, capsize=2.5)
ax2.axvspan(1.0, 1.5, color="tab:orange", alpha=0.15)
ax2.text(1.22, max(yu)*0.55, "onset\nwindow", fontsize=6.5, ha="center")
ax2.set_xlabel("U (m/s)"); ax2.set_ylabel("pulse-phase delivery rate (grains/s)")
ax2.set_title("(b) Thawed bank: pulse rate vs. velocity", fontsize=8, loc="left")
ax2.grid(alpha=0.25, lw=0.4)
fig.tight_layout()
save(fig, "Fig10_regime_map")
print("Fig.10 done")
