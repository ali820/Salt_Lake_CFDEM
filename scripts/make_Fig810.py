#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.8 横断面侵蚀对比(新坡体) + Fig.10 相图 — 投稿级"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
from pathlib import Path
import re
from matplotlib.colors import LogNorm

ROOT = Path("/path/to/cfdem/cases")

def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return {n: data[:, i] for i, n in enumerate(header)}

def dumps_of(case):
    return sorted((ROOT / case / "DEM" / "post").glob("dump*.liggghts_run"),
                  key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))

set_pub_style()
# ---------- Fig.8: y-z 横断面 ----------
CASES = [("bankSlope_v5b_Tf_U20", "(a) frozen, $\\gamma$=2.6×10⁷ J/m³"),
         ("bankSlope_v5b_Tm_U20", "(b) partially thawed, $\\gamma$=1.38×10⁷ J/m³"),
         ("bankSlope_v5b_Tt_U20", "(c) thawed, $\\gamma$=0")]
fig, axes = plt.subplots(3, 1, figsize=(DOUBLE * 0.66, 3 * 40 * MM), sharex=True)
fig.subplots_adjust(right=0.84, hspace=0.12)  # 右侧留色条区
for ax, (case, ttl) in zip(axes, CASES):
    ds = dumps_of(case)
    d0, d1 = rd(ds[0]), rd(ds[-1])
    pos0 = {int(i): (d0["y"][k], d0["z"][k]) for k, i in enumerate(d0["id"])}
    m = (d1["x"] > 0.3) & (d1["x"] < 2.7)   # 自由区(去除冻结带)
    disp = np.full(len(d1["id"]), np.nan)
    for k, pid in enumerate(d1["id"]):
        p = pos0.get(int(pid))
        if p:
            disp[k] = np.hypot(d1["y"][k] - p[0], d1["z"][k] - p[1])
    # 底层: 所有颗粒浅灰; 上层: 位移>2mm 的颗粒按位移着色
    ax.scatter(d1["y"][m], d1["z"][m], s=0.4, c="0.82", linewidths=0, rasterized=True)
    act = m & (disp > 0.002)
    sc = ax.scatter(d1["y"][act], d1["z"][act], s=0.6, c=disp[act], cmap="hot_r",
                    vmin=0, vmax=0.3, linewidths=0, rasterized=True)
    # 初始坡面轮廓线(从参考帧提取表面 z95, 与散点同取自由区) — 取代设计1:3线
    ybins = np.arange(0.3, 3.05, 0.06)
    zsurf = []
    for i in range(len(ybins) - 1):
        mm = (d0["y"] >= ybins[i]) & (d0["y"] < ybins[i + 1]) & (d0["x"] > 0.3) & (d0["x"] < 2.7)
        zsurf.append(np.percentile(d0["z"][mm], 95) if mm.sum() > 10 else np.nan)
    yc = 0.5 * (ybins[:-1] + ybins[1:])
    slope_line, = ax.plot(yc, zsurf, color="steelblue", ls="--", lw=0.9)
    ax.set_title(ttl, fontsize=8, loc="left")
    ax.set_ylabel("z (m)")
    ax.set_xlim(0, 3.05); ax.set_ylim(-0.02, 0.9)
    ax.set_aspect("equal")
# 设计坡线图例(放在 (a) 左上空白区)
axes[0].legend([slope_line], ["initial bank surface"], loc="upper left", fontsize=7)
axes[0].text(0.02, 0.52, "y–z view: particles in free reach\n0.3 < x < 2.7 m (end bands excluded)",
             transform=axes[0].transAxes, fontsize=6, color="0.35")
# 独立色条区(不遮图)
cax = fig.add_axes([0.87, 0.08, 0.03, 0.84])
cb = fig.colorbar(sc, cax=cax, label="Displacement (m)")
axes[-1].set_xlabel("y (m)  (channel → bank)")
save(fig, "Fig8_cross_sections")

# ---------- Fig.10: 相图双联 (v5b, 新指标: 分析区坡面→河槽输运速率) ----------
GLBL = ["thawed\n(γ=0)", "−0.3 °C\n(γ=1.38×10⁷)", "−1 °C\n(γ=2.6×10⁷)"]
Z = np.array([[1.79, 3.95, 9.90], [0, 0, 0], [0, 0, 0]], dtype=float)
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(DOUBLE * 0.95, SINGLE * 0.95),
                              gridspec_kw={"width_ratios": [1.25, 1]})
# (a) 机制相图
im = ax.pcolormesh(range(4), range(4), Z, cmap="YlOrRd", vmin=0, vmax=10)
for i in range(3):
    for j in range(3):
        v = Z[i, j]
        txt = "locked" if v == 0 else f"{v:.1f}"
        ax.text(j + 0.5, i + 0.5, txt, ha="center", va="center",
                fontsize=8, fontweight="bold",
                color="0.35" if v == 0 else "black")
ax.set_xticks(np.arange(3) + 0.5, ["1", "2", "3"])
ax.set_yticks(np.arange(3) + 0.5, GLBL, fontsize=7)
ax.set_xlabel("Flow velocity (m/s)")
ax.set_title("(a) Erosion regime map", loc="left", fontsize=8.5)
cb = fig.colorbar(im, ax=ax, pad=0.02)
cb.set_label("Delivery ($10^{-5}$ m$^3$ s$^{-1}$ m$^{-1}$)", fontsize=7)
cb.ax.tick_params(labelsize=6.5)
ax.text(0.03, 0.03, "analysis window x∈[1,2] m;\nt = 3 s (cohesive), 10 s (thawed)",
        transform=ax.transAxes, fontsize=5.5, va="bottom",
        bbox=dict(fc="white", ec="0.6", lw=0.5, alpha=0.9))
# (b) 融化态速率-流速
Us = [1, 2, 3]
rates = [1.79, 3.95, 9.90]
ax2.plot(Us, rates, "o-", color="tab:red", lw=1.4, ms=5)
for u, r in zip(Us, rates):
    ax2.annotate(f"{r:.1f}", (u, r), xytext=(0, 6), textcoords="offset points",
                 ha="center", fontsize=7)
ax2.set_xlabel("Flow velocity (m/s)")
ax2.set_ylabel("Delivery ($10^{-5}$ m$^3$ s$^{-1}$ m$^{-1}$)")
ax2.set_title("(b) Thawed-bank delivery rate", loc="left", fontsize=8.5)
ax2.set_xticks(Us); ax2.set_xlim(0.7, 3.3); ax2.set_ylim(0, 11)
ax2.grid(alpha=0.25, lw=0.4)
fig.tight_layout()
save(fig, "Fig10_regime_map")
