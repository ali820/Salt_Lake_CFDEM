#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""P1-3 验证链重建 (v6): 每步打印中间量, 可复算
链: v6 模拟速率(3种子均值±std) × 有效时间 ÷ 全岸高 H → 年后退 R
对比: DSM 上口展宽 2.5~2.9 m/a (稳健靶标) + 单岸/两岸不确定度带 1.3~5.2 m/a
"""
import numpy as np

VP = 4/3*np.pi*0.0125**3
YR = 3.15e7  # s

R6 = np.load("/path/to/cfdem/data/analysis_output/v6_matrix.npy",
             allow_pickle=True).item()

print("="*72)
print("v6 验证链 (build_validation_chain_v6.py)")
print("="*72)

# ---- 1. 模拟速率 (融化态, 3 种子) ----
print("\n[1] v6 融化态坡面→河槽输运速率 (m³/(s·m), 3种子均值±std):")
rate = {}
for U in ("U10","U20","U30"):
    rs = [R6[("Tt",U,sd)]["vol"] for sd in ("s1","s2","s3") if ("Tt",U,sd) in R6]
    cr = [R6[("Tt",U,sd)]["cross"] for sd in ("s1","s2","s3") if ("Tt",U,sd) in R6]
    rate[U] = (np.mean(rs), np.std(rs))
    print(f"    {U}: 越线 {np.mean(cr):.0f}±{np.std(cr):.0f} 颗/10s → {np.mean(rs):.2e}±{np.std(rs):.1e}")
r2, r2s = rate["U20"]

# ---- 2. 有效时间 ----
f_thaw = 0.51
print(f"\n[2] 坡脚融化季占比(地温实测): {f_thaw}; 侵蚀活跃因子 f_flow 无独立约束(待水位过程线)")

# ---- 3. 年后退 vs 活跃时间 (x轴=融化季内活跃小时, 不重复乘 f_thaw) ----
print("\n[3] R = rate × t_active × 3600 / H  (± 为种子间 std 传播):")
print(f"{'t(h/a)':>8} {'H=4.7':>14} {'H=6.0':>14}")
for hrs in (50, 83, 100, 123, 160, 240):
    for H in (4.7, 6.0):
        r = r2*hrs*3600/H; e = r2s*hrs*3600/H
        print(f"{hrs:>8} {r:>7.2f}±{e:.2f}", end="")
    print()

# ---- 4. 反演闭合所需活跃时间 (靶标带) ----
print("\n[4] 反演: 闭合不同验证靶标所需 t_active:")
targets = [("上口展宽(两岸共享→单岸)", 1.3, 1.45),
           ("上口展宽(直接对比)", 2.5, 2.9),
           ("单岸主导上限", 5.2, 5.2)]
for H in (4.7, 6.0):
    for tag, lo, hi in targets:
        tlo, thi = lo*H/(r2*YR)*8760, hi*H/(r2*YR)*8760
        print(f"    H={H}, {tag} {lo}~{hi} m/a → t={tlo:.0f}~{thi:.0f} h/a "
              f"(占融化季 {tlo/8760/f_thaw:.1%}~{thi/8760/f_thaw:.1%})")
print("\n解读: 若年侵蚀活跃时间在上述区间(汛期数次强流), 链即在该靶标带内闭合。")
print("不确定度: 种子间std(上表) + 单岸/两岸歧义(因子~4) + f_flow无约束 + 粗粒化regime解读。")
