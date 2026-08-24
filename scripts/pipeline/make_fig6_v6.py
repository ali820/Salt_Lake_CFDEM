#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.6 直剪标定 (v6): (a) τ-δ 曲线 (b) Mohr 包线 (c) 粒径收敛
数据: cases/shearbox_v6*/shear_result_v6_*.txt —— 禁硬编码"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
from pathlib import Path

set_pub_style()
fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 55*MM))

def load(d, g, mur="0.07", snf="20800"):
    f = Path(f"/path/to/cfdem/cases/{d}")/f"shear_result_v6_{g}_{mur}_{snf}.txt"
    a = np.loadtxt(f)
    t, tau, sn = a[:,0], a[:,1], a[:,2]
    t0 = t[-1]-3.0
    u = 0.02*(t-t0)*1000  # mm
    return u, tau/1e3, sn/1e3

# (a) τ-δ 曲线
ax = axes[0]
for g, c, lab in [("0.0","tab:gray","γ = 0"), ("1.3e7","tab:orange","γ = 1.3×10⁷"), ("2.6e7","tab:blue","γ = 2.6×10⁷ J/m³")]:
    u, tau, sn = load("shearbox_v6", g)
    ax.plot(u, tau, color=c, lw=1.0, label=lab)
ax.axhline(373, color="tab:red", ls="--", lw=1.0, label="lab mean (−1 °C)")
ax.set_xlabel("Shear displacement (mm)"); ax.set_ylabel("τ (kPa)")
ax.set_title("(a) DEM direct shear, σ$_n$ = 200 kPa", fontsize=8, loc="left")
ax.legend(fontsize=6.5, loc="lower right"); ax.grid(alpha=0.25, lw=0.4)

# (b) Mohr 包线 (实测 σn)
ax = axes[1]
SNF2SIG = {5200: 50, 10400: 100, 20800: 200}
for g, c, lab in [("0.0","tab:gray","γ = 0"), ("1.3e7","tab:orange","γ = 1.3×10⁷"), ("2.6e7","tab:blue","γ = 2.6×10⁷")]:
    pts = []
    for snf, sig in SNF2SIG.items():
        try:
            u, tau, sn = load("shearbox_v6", g, snf=str(snf))
            m = (u>30)&(u<50)
            pts.append((sn[m].mean(), tau[m].mean(), tau[m].std()))
        except FileNotFoundError:
            pass
    pts = np.array(pts)
    A = np.polyfit(pts[:,0], pts[:,1], 1)
    xline = np.linspace(0, 220, 10)
    ax.errorbar(pts[:,0], pts[:,1], yerr=pts[:,2], fmt="o", color=c, ms=3.5, capsize=2, label=lab)
    ax.plot(xline, np.polyval(A, xline), color=c, lw=0.9)
    ax.text(120, np.polyval(A,120)+8, f"slope={A[0]:.2f}", color=c, fontsize=6.5)
ax.plot(200, 373, "r*", ms=10, zorder=5, label="lab (−1 °C, σ$_n$=200)")
ax.set_xlabel("σ$_n$ measured (kPa)"); ax.set_ylabel("τ (kPa)")
ax.set_title("(b) Mohr envelopes (measured σ$_n$)", fontsize=8, loc="left")
ax.legend(fontsize=6.5, loc="upper left"); ax.grid(alpha=0.25, lw=0.4)
ax.set_xlim(0, 230); ax.set_ylim(0, 420)

# (c) 粒径收敛 (峰值 τ, γ=2.6e7)
ax = axes[2]
sizes, peaks, plats = [], [], []
for d, lab in [("shearbox_v6","25"), ("shearbox_v6_d12","12.5"), ("shearbox_v6_d08","8.25")]:
    u, tau, sn = load(d, "2.6e7")
    m = (u>30)&(u<50)
    sizes.append(lab); peaks.append(tau.max()); plats.append(tau[m].mean())
x = np.arange(3)
ax.bar(x-0.17, peaks, 0.34, color="tab:blue", label="peak τ")
ax.bar(x+0.17, plats, 0.34, color="tab:cyan", label="plateau τ (δ=30–50 mm)")
ax.axhline(373, color="tab:red", ls="--", lw=1.0)
ax.set_xticks(x); ax.set_xticklabels([f"d={s} mm" for s in sizes])
ax.set_ylabel("τ (kPa)"); ax.set_ylim(0, 450)
ax.set_title("(c) Grain-size convergence (γ = 2.6×10⁷)", fontsize=8, loc="left")
ax.legend(fontsize=6.5); ax.grid(alpha=0.25, lw=0.4, axis="y")
ax.annotate("d=8.25 mm not yet saturated\nat δ=60 mm (lower bound)", xy=(2, plats[2]), xytext=(1.15, 240),
            fontsize=6, arrowprops=dict(arrowstyle="->", lw=0.6))

fig.tight_layout()
save(fig, "Fig6_shear_calibration")
print("Fig.6 done")
