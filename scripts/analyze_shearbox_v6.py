#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""shearbox_v6 Mohr 包线分析
从 shear_result_v6_{gamma}_{mur}_{snf}.txt 提取剪切强度:
  τ = δ∈[30,50]mm 平台段均值±std (避开起动与端部)
输出: φ_eff (γ=0 线性拟合), c(γ) (固定 μ_r 的截距), 与实验 373 kPa@200kPa 对比
"""
import numpy as np, re
from pathlib import Path

D = Path("/path/to/cfdem/cases/shearbox_v6")
AREA = 0.4*0.26
SNF2SIG = {5200: 50, 10400: 100, 20800: 200}  # kPa

def tau_plateau(f):
    a = np.loadtxt(f)
    t, tau, sn, ztop, zplate = a[:,0], a[:,1], a[:,2], a[:,3], a[:,4]
    # 剪切位移 = 0.02*(t - t_shear_start); 剪切阶段为最后 3 s
    t0 = t[-1] - 3.0
    u = 0.02*(t - t0)
    m = (u > 0.030) & (u < 0.050)
    if m.sum() < 5:
        m = (u > 0.020) & (u < 0.055)
    return tau[m].mean(), tau[m].std(), sn[m].mean()

recs = []
for f in sorted(D.glob("shear_result_v6_*.txt")):
    m = re.match(r"shear_result_v6_(.+)_(.+)_(.+)\.txt", f.name)
    gamma, mur, snf = float(m.group(1)), float(m.group(2)), int(float(m.group(3)))
    tp, ts, snm = tau_plateau(f)
    recs.append(dict(gamma=gamma, mur=mur, snf=snf, sig=SNF2SIG[snf], tau=tp, std=ts, sig_meas=snm))

print(f"{'γ':>9} {'μ_r':>5} {'σn档':>5} {'σn实测':>8} {'τ(kPa)':>9} {'±':>7}")
for r in sorted(recs, key=lambda r: (r["gamma"], r["mur"], r["sig"])):
    print(f"{r['gamma']:>9.2g} {r['mur']:>5} {r['sig']:>5} {r['sig_meas']/1e3:>8.1f} "
          f"{r['tau']/1e3:>9.1f} {r['std']/1e3:>7.1f}")

# φ_eff: γ=0, 各 μ_r, τ-σn 线性拟合过原点
print("\n[φ_eff (γ=0, 过原点拟合)]")
for mur in sorted(set(r["mur"] for r in recs)):
    rs = [r for r in recs if r["gamma"] == 0 and r["mur"] == mur]
    if len(rs) >= 2:
        s = np.array([r["sig_meas"]/1e3 for r in rs]); ta = np.array([r["tau"]/1e3 for r in rs])
        k = (s*ta).sum()/(s*s).sum()
        print(f"  μ_r={mur}: tanφ={k:.3f} → φ_eff={np.degrees(np.arctan(k)):.1f}°  (n={len(rs)})")

# c(γ): 固定 μ_r=0.07, τ = c + σn·tanφ, 线性拟合
print("\n[Mohr 包线 (μ_r=0.07)]")
for g in sorted(set(r["gamma"] for r in recs)):
    rs = [r for r in recs if r["gamma"] == g and r["mur"] == 0.07]
    if len(rs) >= 2:
        s = np.array([r["sig_meas"]/1e3 for r in rs]); ta = np.array([r["tau"]/1e3 for r in rs])
        A = np.polyfit(s, ta, 1)
        print(f"  γ={g:.3g}: τ = {A[1]:.1f} + σn×{A[0]:.3f} → c={A[1]:.1f} kPa, φ={np.degrees(np.arctan(A[0])):.1f}°; "
              f"τ(200)={np.polyval(A,200):.0f} kPa (实验 373)")
