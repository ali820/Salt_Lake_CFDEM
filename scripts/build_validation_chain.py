#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""WP5 验证链重建 — 每步打印中间量, 可复算
链: 模拟速率(v5b, 分析区坡面→河槽) × 有效时间 ÷ 全岸高 H → 年后退 R
对比: DSM 上口展宽 2.5~2.9 m/a (3# 剖面)
"""
import numpy as np

VP = 4/3*np.pi*0.0125**3
YR = 3.15e7  # s

print("="*70)
print("验证链 (build_validation_chain.py 输出)")
print("="*70)

# ---- 1. 模拟速率 (v5b 融化态, 分析区 x∈[1,2] 坡面起源越坡脚线颗粒) ----
# 来自 analyze_v5_matrix.py (v5b_matrix.npy)
R5 = np.load("/path/to/cfdem/data/analysis_output/v5b_matrix.npy", allow_pickle=True).item()
print("\n[1] v5b 融化态坡面输运速率 (分析区, m³/(s·m)):")
for U in ["10","20","30"]:
    v = R5[("Tt",U)]["vol"]
    print(f"    U={int(U[0])} m/s: {R5[('Tt',U)]['cross']:.0f} 颗/10 s, "
          f"末段 {R5[('Tt',U)]['rate']:.1f} 颗/s → {v:.2e}")
rate_U2 = R5[("Tt","20")]["vol"]

# ---- 2. 有效时间 ----
# 融化季占比: 地温记录坡脚 0.5 m 深 T>0℃ 天数比 = 0.48~0.54 (compute_eta.py)
f_thaw = 0.51
print(f"\n[2] 有效时间:")
print(f"    坡脚融化季占比 (地温实测, 2021-2024): {f_thaw:.2f}")
# 过流/侵蚀活跃因子: 无水文数据, 取假设值并 ±50% 敏感性 (用户待办: 水位过程线)
# 物理含义: 融化季中"强流(≥2 m/s 量级)+坡面无碎屑屏蔽"的小时数占比
for f_flow in [0.01, 0.02, 0.03]:
    eta = f_thaw * f_flow
    hrs = eta * 8760
    print(f"    侵蚀活跃因子 f_flow={f_flow:.0%} → η={eta:.3%} ≈ {hrs:.0f} h/a")

# ---- 3. 全岸高 ----
print(f"\n[3] 全岸高 H = 4.7 m (设计) ~ 6 m (DSM 下切后)")

# ---- 4. 年后退 ----
print(f"\n[4] 年后退 R = 速率 × η ÷ H:")
print(f"{'f_flow':>7} {'H=4.7m':>9} {'H=6m':>9}")
for f_flow in [0.005, 0.01, 0.02, 0.03]:
    eta = f_thaw * f_flow
    r47 = rate_U2 * eta * YR / 4.7
    r60 = rate_U2 * eta * YR / 6.0
    print(f"{f_flow:>7.1%} {r47:>8.2f}m {r60:>8.2f}m")

# ---- 5. 反演闭合所需活跃时间 ----
print(f"\n[5] 反演: 闭合 DSM 2.5~2.9 m/a 所需侵蚀活跃时间")
for H in [4.7, 6.0]:
    for Rtgt in [2.5, 2.9]:
        eta_need = Rtgt * H / (rate_U2 * YR)
        print(f"    H={H} m, R={Rtgt} m/a → η={eta_need:.3%} ≈ {eta_need*8760:.0f} h/a "
              f"(占融化季 {eta_need/f_thaw:.1%})")
print("\n解读: 若年侵蚀活跃时间 ~30~120 h (汛期数次强流事件), 链即闭合.")
print("该数字为当前最弱环节, 需水位/流量过程线实测约束 (用户待办).")
