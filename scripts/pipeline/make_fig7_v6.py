#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.7 γ(T): (a) 未冻水实测 (b) γ(T) 模型 — 数据源 gamma_T_model.csv + build_gamma_T.samples"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
sys.path.insert(0, "/path/to/cfdem/scripts")
import importlib.util
spec = importlib.util.spec_from_file_location("bgt", "/path/to/cfdem/scripts/build_gamma_T.py")
# 不执行绘图主流程: 直接读模块级数据 —— build_gamma_T.py 顶层会执行, 改为解析其 samples 定义
import re
src = open("/path/to/cfdem/scripts/build_gamma_T.py").read()
T_meas = np.array([-10, -5, -1, -0.5, -0.1, 0.5])
samples = eval(re.search(r"samples = (\{.*?\})", src, re.S).group(1))
d = np.loadtxt("/path/to/cfdem/data/analysis_output/gamma_T_model.csv", delimiter=",", skiprows=1)

set_pub_style()
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(DOUBLE, 62*MM))
for name, wu in samples.items():
    ax1.plot(T_meas, wu, "o-", ms=3, lw=0.9, label=name)
ax1.set_xlabel("T (°C)"); ax1.set_ylabel("unfrozen water content w$_u$ (vol%)")
ax1.set_title("(a) Measured unfrozen water (test report)", fontsize=8, loc="left")
ax1.legend(fontsize=6.5); ax1.grid(alpha=0.25, lw=0.4)
ax1.axvspan(-1, 0, color="tab:orange", alpha=0.08)
ax1.text(-0.9, 18, "phase-change\ninterval", fontsize=6.5, color="tab:orange")

ax2.plot(d[:,0], d[:,1]/1e7, "b-", lw=1.4, label="γ(T) = γ*·w$_{ice}$(T)/w$_{ice}$(−1 °C)")
ax2.plot([-1], [2.6], "bs", ms=5)
ax2.annotate("anchor: γ* = 2.6×10⁷ J/m³\n(−1 °C, shear calibration)", xy=(-1, 2.6), xytext=(-2.4, 3.6),
             fontsize=6.5, arrowprops=dict(arrowstyle="->", lw=0.6))
ax2.plot([-0.3], [1.38], "o", color="tab:orange", ms=5)
ax2.annotate("critical state −0.3 °C\n(largest uncertainty, §5.3)", xy=(-0.3, 1.38), xytext=(-1.5, 0.4),
             fontsize=6.5, arrowprops=dict(arrowstyle="->", lw=0.6))
ax2.axvline(0, color="gray", lw=0.7, ls=":")
ax2.set_xlabel("T (°C)"); ax2.set_ylabel("γ (×10⁷ J/m³)")
ax2.set_title("(b) Temperature-dependent cohesion γ(T)", fontsize=8, loc="left")
ax2.legend(fontsize=6.5); ax2.grid(alpha=0.25, lw=0.4)
fig.tight_layout()
save(fig, "Fig7_gamma_T")
print("Fig.7 done")
