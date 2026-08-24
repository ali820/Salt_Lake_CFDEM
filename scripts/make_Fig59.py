#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.5 模型框架示意图 + Fig.9 坡面位移场 — 投稿级"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
from pathlib import Path
import re
import matplotlib.patches as mpatches

set_pub_style()

# ---------- Fig.5: 模型框架示意 ----------
fig = plt.figure(figsize=(DOUBLE, 108 * MM))
ax1 = fig.add_axes([0.07, 0.66, 0.90, 0.30])   # (a) 真实断面(半幅)
ax2 = fig.add_axes([0.07, 0.06, 0.44, 0.50])   # (b) 模型窗口放大
ax3 = fig.add_axes([0.56, 0.06, 0.41, 0.50])   # (c) 流程

# (a) 真实工程断面(渠中心→右岸): 渠深4.7m, 底宽半幅12.5m, 坡1:3(14.1m), 水深1m
bed_x, toe_x, sho_x, D = 0, 12.5, 26.6, 4.7
soil = [[0, 0], [toe_x, 0], [sho_x, D], [29, D], [29, -0.6], [0, -0.6]]
ax1.add_patch(mpatches.Polygon(soil, closed=True, fc="wheat", ec="k", lw=0.8))
water = [[0, 0], [toe_x, 0], [toe_x + 3.0, 1.0], [0, 1.0]]
ax1.add_patch(mpatches.Polygon(water, closed=True, fc="lightblue", alpha=0.65, ec="none"))
ax1.plot([0, toe_x, sho_x, 29], [1.0, 1.0, 1.0, 1.0], color="tab:blue", lw=0.8)
# 尺寸标注
ax1.annotate("", xy=(toe_x, -0.42), xytext=(0, -0.42),
             arrowprops=dict(arrowstyle="<->", lw=0.7, color="0.3"))
ax1.text(toe_x / 2, -0.66, "bottom width 25 m (half shown)", fontsize=6, ha="center", color="0.3")
ax1.annotate("", xy=(sho_x + 0.9, D), xytext=(sho_x + 0.9, 0),
             arrowprops=dict(arrowstyle="<->", lw=0.7, color="0.3"))
ax1.text(sho_x + 1.3, D / 2, "4.7 m", fontsize=6, color="0.3", va="center")
ax1.text(toe_x + 3.6, 1.13, "water depth 1 m", fontsize=6, color="tab:blue", ha="center")
ax1.text(toe_x + 7.5, 2.0, "1:3", fontsize=7, color="0.2", rotation=17.5)
# 模型窗口红框: 坡脚 y∈[11.9,14.9], z∈[0,0.8]
ax1.add_patch(mpatches.Rectangle([toe_x - 0.6, 0], 3.0, 0.8, fill=False,
                                 ec="red", lw=1.6))
ax1.annotate("CFD-DEM window", xy=(toe_x - 0.6, 0.8), xytext=(6.5, 2.6),
             fontsize=7, color="red",
             arrowprops=dict(arrowstyle="->", color="red", lw=0.8))
ax1.text(6.5, 2.15, "(b)", fontsize=8, color="red")
# 监测缆真实位置
for xv, zv, lab, dx, dy in [
        (2.0, 0, "channel-center cable (3S5H)", -0.8, 0.85),
        (toe_x, 0, "bank-toe cable (3S4H)", -5.3, 0.32),
        (sho_x, D, "bank-shoulder cable (3S3H)", -5.5, 0.35)]:
    ax1.plot([xv], [zv], "v", color="darkred", ms=7)
    ax1.annotate(lab, (xv, zv), xytext=(xv + dx, zv + dy), fontsize=6.5,
                 arrowprops=dict(arrowstyle="-", lw=0.5))
ax1.set_xlim(-0.3, 29.5); ax1.set_ylim(-0.75, 5.6)
ax1.set_xlabel("y (m)  (channel centre → bank)", fontsize=7.5)
ax1.set_ylabel("z (m)", fontsize=7.5)
ax1.tick_params(labelsize=6.5)
ax1.set_title("(a) Engineering cross-section (design) & monitoring", loc="left", fontsize=8.5)

# (b) 模型窗口放大(原(a)内容, 修正: 岸肩缆移出, 切面标注)
ax2.add_patch(mpatches.Polygon([[0, 0], [3.1, 0], [3.1, 0.8], [3.0, 0.8], [0.6, 0]],
                               closed=True, fc="wheat", ec="k", lw=0.8))
ax2.add_patch(mpatches.Rectangle([0, 0], 3.1, 0.5, fc="lightblue", alpha=0.65))
ax2.plot([0.6, 3.0], [0, 0.8], "k-", lw=1.2)
ax2.plot([3.0, 3.0], [0, 0.8], "r--", lw=1.0)
ax2.annotate("cut plane (model wall):\nbank continues 3.9 m\nto shoulder", (3.0, 0.8),
             xytext=(1.15, 1.18), fontsize=6, color="red",
             arrowprops=dict(arrowstyle="->", color="red", lw=0.6))
ax2.annotate("water (CFD)\nOpenFOAM-6", (0.35, 0.28), fontsize=7, ha="center")
ax2.annotate("frozen soil bank (DEM)\nLIGGGHTS + SJKR γ(T)", (2.30, 0.18),
             fontsize=7, ha="center")
ax2.annotate("", xy=(1.35, 0.55), xytext=(0.5, 0.55),
             arrowprops=dict(arrowstyle="->", lw=1.2, color="tab:blue"))
ax2.text(0.9, 0.6, "U", fontsize=9, color="tab:blue", style="italic")
ax2.plot([0.62], [0.02], "v", color="darkred", ms=7)
ax2.annotate("bank-toe cable (3S4H)\n(thermal boundary)", (0.62, 0.02), xytext=(0.9, -0.06),
             fontsize=6, arrowprops=dict(arrowstyle="-", lw=0.5))
ax2.annotate("", xy=(0.15, 1.0), xytext=(0.15, 0), arrowprops=dict(arrowstyle="<->", lw=0.6, color="tab:blue"))
ax2.text(0.25, 0.82, "1 m", fontsize=6, color="tab:blue")
ax2.set_xlim(-0.05, 3.25); ax2.set_ylim(-0.12, 1.42)
ax2.set_xlabel("y (m)", fontsize=7.5); ax2.set_ylabel("z (m)", fontsize=7.5)
ax2.tick_params(labelsize=6.5)
ax2.set_title("(b) CFD-DEM window: toe region (zoom)", loc="left", fontsize=8.5)

# (c) 耦合流程
ax3.axis("off")
boxes = [
    (0.5, 0.88, "Field monitoring\n(5-yr T & VWC, UAV DSM)", "honeydew"),
    (0.18, 0.58, "γ(T) from unfrozen\nwater + direct shear\n(DEM shear box)", "lightyellow"),
    (0.82, 0.58, "CFD-DEM coupling\nOpenFOAM-6 + LIGGGHTS\n(unresolved, k-ε)", "lightcyan"),
    (0.5, 0.28, "Bank erosion simulation\n3 T-states × 3 U", "lavender"),
    (0.5, 0.04, "Validation vs DSM retreat\n(2.5–3 m/a)", "mistyrose"),
]
for x, y, txt, fc in boxes:
    ax3.add_patch(mpatches.FancyBboxPatch((x - 0.19, y - 0.065), 0.38, 0.13,
                  boxstyle="round,pad=0.012", fc=fc, ec="k", lw=0.7,
                  transform=ax3.transAxes))
    ax3.text(x, y, txt, transform=ax3.transAxes, ha="center", va="center", fontsize=6.5)
arrows = [((0.32, 0.81), (0.22, 0.67)), ((0.68, 0.81), (0.78, 0.67)),
          ((0.18, 0.50), (0.42, 0.37)), ((0.82, 0.50), (0.58, 0.37)),
          ((0.5, 0.20), (0.5, 0.13)), ((0.61, 0.28), (0.74, 0.53))]
for (x0, y0), (x1, y1) in arrows:
    ax3.annotate("", xy=(x1, y1), xytext=(x0, y0), xycoords=ax3.transAxes,
                 arrowprops=dict(arrowstyle="->", lw=0.9))
ax3.set_title("(c) Workflow", loc="left", fontsize=8.5)
save(fig, "Fig5_framework")

# ---------- Fig.9: 坡面位移场(顶视) ----------
def rd(f):
    txt = open(f).read().split("ITEM: TIMESTEP")
    header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data = np.array([r.split() for r in rows if r.strip()], dtype=float)
    return {n: data[:, i] for i, n in enumerate(header)}

post = Path("/path/to/cfdem/cases/bankSlope_v5b_Tt_U20/DEM/post")
ds = sorted(post.glob("dump*.liggghts_run"), key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
d0, d1 = rd(ds[len(ds) // 3]), rd(ds[-1])
pos0 = {int(i): (d0["x"][k], d0["y"][k], d0["z"][k]) for k, i in enumerate(d0["id"])}
xs, ys, mags = [], [], []
for k, pid in enumerate(d1["id"]):
    p = pos0.get(int(pid))
    if p and d1["y"][k] > 0.62:
        dx, dy = d1["x"][k] - p[0], d1["y"][k] - p[1]
        m = np.hypot(dx, dy)
        if m > 0.01:
            xs.append(d1["x"][k]); ys.append(d1["y"][k]); mags.append(m)
xs, ys, mags = np.array(xs), np.array(ys), np.array(mags)
fig, ax = plt.subplots(figsize=(DOUBLE * 0.8, DOUBLE * 0.42))
# 密度散点比 quiver 更干净
sc = ax.scatter(xs, ys, s=1.2, c=mags, cmap="hot_r", vmin=0, vmax=0.3, rasterized=True)
ax.axhline(0.6, color="steelblue", ls="--", lw=0.9, label="design bank toe")
ax.set_xlabel("x (m, flow direction)")
ax.set_ylabel("y (m)")
ax.set_title("Bank-surface displacement > 1 cm, thawed, U=2 m/s, t=10 s", loc="left", fontsize=8.5)
ax.set_xlim(0, 3); ax.set_ylim(0.4, 3.05)
fig.colorbar(sc, ax=ax, label="|displacement| (m)", pad=0.02)
ax.legend(fontsize=7)
fig.tight_layout()
save(fig, "FigS2_displacement_field")
print("Fig.5 / Fig.9 done")
