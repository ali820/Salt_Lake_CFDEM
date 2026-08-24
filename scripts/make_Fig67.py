#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.6 直剪标定 + Fig.7 γ(T) — 投稿级"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
from pathlib import Path

CASE = Path("/path/to/cfdem/cases/shearbox/dt_test")
V = 0.02

# ---------- Fig.6 ----------
set_pub_style()
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(DOUBLE, 62 * MM))
gammas = ["0", "3e7", "4e7", "5e7", "6e7", "8e7"]
cmap = plt.get_cmap("viridis")
rows = []
for i, g in enumerate(gammas):
    d = np.loadtxt(CASE / f"shear_result_{g}.txt", comments="#")
    t, tau, sn = d[:, 0], d[:, 1], d[:, 2]
    delta = (t - t[0]) * V * 1000
    k = 15
    tau_s = np.convolve(tau, np.ones(k) / k, mode="same")
    gv = float(g)
    glbl = "0" if gv == 0 else f"{gv/1e7:.0f}×10⁷"
    ax1.plot(delta, tau_s / 1000, lw=0.9, color=cmap(i / (len(gammas) - 1)),
             label=glbl)
    m = (delta > 25) & (delta < 55)
    rows.append((float(g), tau[m].mean() / 1000, tau[m].std() / 1000))
ax1.axhline(373, color="k", ls="--", lw=0.8)
ax1.text(32, 385, "lab mean 373 kPa (−1 °C)", fontsize=7)
ax1.set_xlabel("Shear displacement (mm)")
ax1.set_ylabel(r"Shear stress $\tau$ (kPa)")
ax1.set_ylim(0, 700)
ax1.legend(title=r"$\gamma$ (J/m³)", fontsize=6.5, title_fontsize=7)
ax1.set_title("(a) DEM direct shear curves", loc="left")

gs = np.array([r[0] for r in rows]); ts = np.array([r[1] for r in rows]); es = np.array([r[2] for r in rows])
ax2.errorbar(gs / 1e7, ts, yerr=es, fmt="o-", ms=3.5, lw=0.9, capsize=2.5, color="tab:blue")
ax2.axhline(373, color="k", ls="--", lw=0.8)
ax2.plot([5.0], [358.3], "r*", ms=10, zorder=5)
ax2.annotate(r"$\gamma^*$ = 5×10⁷ J/m³" + "\n" + r"$\tau$ = 358 kPa", (5.0, 358.3),
             xytext=(1.2, 430), fontsize=7.5, color="r",
             arrowprops=dict(arrowstyle="->", color="r", lw=0.7))
ax2.set_xlabel(r"Cohesion energy density $\gamma$ (×10⁷ J/m³)")
ax2.set_ylabel(r"$\tau$ @ $\sigma_n$≈210 kPa (kPa)")
ax2.set_title("(b) Calibration to laboratory test", loc="left")
ax2.set_xlim(0, 8.3)
fig.tight_layout()
save(fig, "Fig6_shear_calibration")

# ---------- Fig.7 ----------
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(DOUBLE, 62 * MM))
T_meas = np.array([-10, -5, -1, -0.5, -0.1, 0.5])
samples = {
    "ZK1Y-3": [5.98, 7.10, 10.69, 13.12, 17.22, 20.53],
    "ZK4Y-2": [6.85, 7.96, 12.39, 15.02, 20.27, 22.80],
    "ZK5Y-4": [6.19, 6.82, 9.18, 10.93, 13.96, 18.24],
    "ZK6Y-3": [6.12, 6.58, 9.02, 11.85, 13.79, 15.85],
}
for i, (name, wu) in enumerate(samples.items()):
    ax1.plot(T_meas, wu, "o-", ms=3.5, lw=0.9, color=cmap(i / 3), label=name)
ax1.axhspan(12, 27, color="tab:blue", alpha=0.08)
ax1.text(-9.9, 12.3, "field VWC range (0.3–1.5 m depth)", fontsize=6.5, color="tab:blue")
ax1.set_xlabel("Temperature (°C)")
ax1.set_ylabel(r"Unfrozen water content $w_u$ (vol%)")
ax1.set_title("(a) Measured unfrozen water content", loc="left")
ax1.set_xlim(-10.3, 1.2); ax1.set_ylim(4, 25)
ax1.legend(fontsize=6.5, loc="lower right")

d = np.loadtxt("/path/to/cfdem/data/analysis_output/gamma_T_model.csv",
               delimiter=",", skiprows=1)
T, gam = d[:, 0], d[:, 1]
ax2.plot(T, gam / 1e7, "-", color="tab:red", lw=1.4)
ax2.plot([-1], [5.0], "k*", ms=10, zorder=5)
ax2.annotate("calibrated anchor\n(−1 °C, 5×10⁷)", (-1, 5.0), xytext=(-7.2, 3.6),
             fontsize=7, arrowprops=dict(arrowstyle="->", lw=0.7))
ax2.axvline(0, color="gray", lw=0.7, ls=":")
for Tx, gx, lab in [(-1.0, 5.0, "frozen\n(−1 °C)"), (-0.3, 2.65, "critical\n(−0.3 °C)"), (0.02, 0.02, "thawed\n(0 °C)")]:
    ax2.plot([Tx], [gx], "s", color="tab:blue", ms=5, zorder=6)
    ax2.annotate(lab, (Tx, gx), xytext=(Tx - 2.3, gx + 0.75), fontsize=6.5,
                 color="tab:blue", ha="center")
ax2.text(-9.8, 0.35, "squares: 3 thermal states\nused in the case matrix", fontsize=6.5, color="tab:blue")
ax2.set_xlabel("Temperature (°C)")
ax2.set_ylabel(r"$\gamma$ (×10⁷ J/m³)")
ax2.set_title("(b) Adopted γ(T) model (ice-bond scaling)", loc="left")
ax2.set_xlim(-10.3, 1.2); ax2.set_ylim(-0.3, 8.2)
fig.tight_layout()
save(fig, "Fig7_gamma_T")
