#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""SJKR γ 标定分析: τ-δ 曲线、τ(γ) 插值反演 γ* (目标 τ=373kPa @ σn=200kPa)"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

CASE = Path("/path/to/cfdem/cases/shearbox")
OUT = Path("/path/to/cfdem/data/analysis_output")
TARGET = 373e3  # Pa, -1℃ 原状样直剪均值
V_SHEAR = 0.02  # m/s

gammas = ["0", "1e6", "3e6", "1e7", "3e7", "4e7", "5e7", "6e7", "8e7"]
data = {}
for g in gammas:
    f = CASE / f"shear_result_{g}.txt"
    if f.exists():
        d = np.loadtxt(f, comments="#")
        data[float(g)] = d

# 图1: τ-δ 曲线
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4))
taus = []
for g, d in sorted(data.items()):
    t, tau, sn = d[:, 0], d[:, 1], d[:, 2]
    delta = (t - t[0]) * V_SHEAR * 1000  # mm
    # 滑动平均
    k = 5
    tau_s = np.convolve(tau, np.ones(k) / k, mode="same")
    ax1.plot(delta, tau_s / 1000, label=f"γ={g:.0e}")
    # 平台段(δ=25~55mm)均值
    m = (delta > 25) & (delta < 55)
    taus.append((g, tau[m].mean(), tau[m].std()))
    print(f"γ={g:8.0e}: 平台段 τ = {tau[m].mean()/1000:7.1f} ± {tau[m].std()/1000:5.1f} kPa")

ax1.axhline(TARGET / 1000, color="k", ls="--", label="lab: τ=373 kPa @ -1℃")
ax1.set_xlabel("shear displacement δ (mm)")
ax1.set_ylabel("shear stress τ (kPa)")
ax1.legend(fontsize=7)
ax1.grid(alpha=0.3)

# 图2: τ(γ) 标定曲线 + 插值反演
gs = np.array([t[0] for t in taus])
ts = np.array([t[1] for t in taus])
es = np.array([t[2] for t in taus])
ax2.errorbar(gs, ts / 1000, yerr=es / 1000, fmt="o-", capsize=4)
ax2.axhline(TARGET / 1000, color="k", ls="--")
ax2.set_xscale("log")
ax2.set_xlabel("cohesionEnergyDensity γ (J/m³)")
ax2.set_ylabel("τ @ σn=200kPa (kPa)")
ax2.grid(alpha=0.3)

# 插值反演 γ*(373 kPa)
if ts.max() >= TARGET:
    γstar = np.interp(TARGET, ts, gs)
    ax2.plot([γstar], [TARGET / 1000], "r*", ms=15)
    ax2.annotate(f"γ* = {γstar:.2e}", (γstar, TARGET / 1000),
                 textcoords="offset points", xytext=(10, -15), color="r")
    print(f"\n>>> 标定结果: γ* = {γstar:.3e} J/m³ (τ=373kPa)")
else:
    print(f"\n>>> 最大 τ={ts.max()/1000:.0f} kPa < 373 kPa, 需扩大 γ 上限")
ax2.set_title("SJKR γ calibration curve")
fig.tight_layout()
fig.savefig(OUT / "sjkr_calibration.png")
print("已保存:", OUT / "sjkr_calibration.png")
