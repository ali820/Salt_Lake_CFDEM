#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.6 标定图 (v2: 滚动摩擦+γ 双参数标定) — 投稿级
(a) φ_eff vs μ_r (γ=0, σn=200kPa)
(b) τ vs γ (μ_r=0.07) + 实测 373 kPa 目标线
"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *

set_pub_style()
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(DOUBLE, 62 * MM))

# (a) μ_r 标定
mur = [0, 0.05, 0.07, 0.1, 0.2, 0.3]
tau = [82, 120, 125, 135, 141, 171]
err = [34, 24, 28, 24, 29, 37]
phi = [22.0, 30.1, 31.0, 33.0, 34.5, 39.3]
ax1.errorbar(mur, phi, yerr=None, fmt="o-", color="tab:blue", ms=4, lw=1.2)
ax1.axhspan(30, 35, color="tab:green", alpha=0.12)
ax1.text(0.16, 35.5, "gravel range 30–35°", fontsize=6.5, color="tab:green")
ax1.plot([0.07], [31.0], "s", ms=8, mfc="none", mec="tab:red", mew=1.4)
ax1.annotate("selected μ$_r$=0.07", (0.07, 31.0), xytext=(0.115, 26.5), fontsize=7,
             color="tab:red", arrowprops=dict(arrowstyle="->", lw=0.7, color="tab:red"))
ax1.set_xlabel("Rolling friction coefficient μ$_r$")
ax1.set_ylabel("Macroscopic friction angle φ$_{eff}$ (°)")
ax1.set_title("(a) Rolling friction calibration (γ=0, σ$_n$=200 kPa)", loc="left", fontsize=8.5)
ax1.set_ylim(18, 42)

# (b) γ 标定
gam = [0, 2.5, 2.6, 3.0]
tau2 = [125, 351, 365, 434]
err2 = [28, 19, 20, 37]
ax2.errorbar(gam, tau2, yerr=err2, fmt="o-", color="tab:blue", ms=4, lw=1.2, capsize=2)
ax2.axhline(373, color="tab:red", ls="--", lw=1.0)
ax2.text(0.35, 383, "lab mean 373 kPa (−1 °C direct shear)", fontsize=6.5, color="tab:red")
ax2.plot([2.6], [365], "s", ms=8, mfc="none", mec="tab:red", mew=1.4)
ax2.annotate("γ*=2.6×10⁷ J/m³", (2.6, 365), xytext=(1.1, 420), fontsize=7,
             color="tab:red", arrowprops=dict(arrowstyle="->", lw=0.7, color="tab:red"))
ax2.set_xlabel("Cohesion energy density γ (10⁷ J/m³)")
ax2.set_ylabel("Shear strength τ (kPa)")
ax2.set_title("(b) Cohesion calibration (μ$_r$=0.07, σ$_n$=200 kPa)", loc="left", fontsize=8.5)
ax2.set_ylim(60, 500)
fig.tight_layout()
save(fig, "Fig6_shear_calibration")
print("Fig.6 done")
