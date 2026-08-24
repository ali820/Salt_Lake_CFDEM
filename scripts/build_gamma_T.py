#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""γ(T) 黏聚能-温度曲线构建
物理模型: 冻土黏聚强度由孔隙冰胶结主导 → γ(T) ∝ w_ice(T) = w_total - w_u(T)
数据来源: 测试报告表5 未冻水含量实测(5TM, 体积含水率), 4 组土样
锚点: γ(-1℃) = 2.6e7 J/m³ (v6 标定: shearbox_v6, d=25, μ_r=0.07, τ=365≈373kPa 实测, 2026-08-19)
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path

OUT = Path("/path/to/cfdem/data/analysis_output")

# 测试报告表5: 未冻水含量(体积%) 4 组土样
T_meas = np.array([-10, -5, -1, -0.5, -0.1, 0.5])
samples = {
    "ZK1Y-3": [5.98, 7.10, 10.69, 13.12, 17.22, 20.53],
    "ZK4Y-2": [6.85, 7.96, 12.39, 15.02, 20.27, 22.80],
    "ZK5Y-4": [6.19, 6.82, 9.18, 10.93, 13.96, 18.24],
    "ZK6Y-3": [6.12, 6.58, 9.02, 11.85, 13.79, 15.85],
}
GAMMA_STAR = 2.6e7  # J/m³ @ -1℃ (v6 标定, 替代作废的 v1 标定 5e7)

# 总量 = 0.5℃(全融)值; 冰含量 = 总量 - 未冻水
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.3))
gamma_curves = []
for name, wu in samples.items():
    wu = np.array(wu)
    w_total = wu[-1]
    w_ice = w_total - wu
    # 归一化到 -1℃
    w_ice_m1 = np.interp(-1.0, T_meas, w_ice)
    ratio = w_ice / w_ice_m1
    gamma = GAMMA_STAR * ratio
    gamma_curves.append((T_meas, gamma))
    ax1.plot(T_meas, wu, "o-", label=name)
    ax2.plot(T_meas, gamma / 1e7, "o-", label=name)

# 均值曲线(用于模型) + 加密插值
gam_mean = np.mean([g for _, g in gamma_curves], axis=0)
ax2.plot(T_meas, gam_mean / 1e7, "k-", lw=2.5, label="mean (adopted)")
T_dense = np.linspace(-3, 0.5, 200)
gam_dense = np.interp(T_dense, T_meas, gam_mean)
gam_dense[T_dense >= 0] = 0.0   # 融化态: 残余黏聚相对冻土可忽略(文档化)
ax2.plot(T_dense, gam_dense / 1e7, "r--", lw=1.2, label="interp (model input)")
ax2.axvline(0, color="gray", lw=0.8)

ax1.set_xlabel("T (°C)"); ax1.set_ylabel("unfrozen water content w_u (vol%)")
ax1.set_title("(a) Measured unfrozen water (test report)")
ax1.legend(fontsize=7); ax1.grid(alpha=0.3)
ax2.set_xlabel("T (°C)"); ax2.set_ylabel("γ (×10⁷ J/m³)")
ax2.set_title("(b) γ(T) cohesion-temperature model")
ax2.legend(fontsize=7); ax2.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "gamma_T_curve.png", dpi=150)
print("已保存:", OUT / "gamma_T_curve.png")

# 导出模型输入表
out = np.column_stack([T_dense, gam_dense])
np.savetxt(OUT / "gamma_T_model.csv", out, delimiter=",",
           header="T_degC,gamma_J_per_m3", comments="")
print("模型输入表:", OUT / "gamma_T_model.csv")
for T, g in [(-3, None), (-2, None), (-1, None), (-0.5, None), (-0.3, None), (-0.1, None), (0, None)]:
    print(f"  T={T:>5}℃ → γ={np.interp(T, T_dense, gam_dense):.2e} J/m³")
