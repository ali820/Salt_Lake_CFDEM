#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.12 预测图: 坡脚热状态演化 + 侵蚀状态切换时间线 + 累计后退包络
逻辑(可辩护):
- 实测融化深度/热态时间占比 → 线性趋势外推(标注"趋势延续"假设)
- 侵蚀状态分区由 v4 相图结果支撑(锁定/过渡/剧蚀)
- 累计后退 = 实测速率(2.7 m/a, 已验证) × 趋势延续; 包络给 ±40%
"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
import pandas as pd
from pathlib import Path

OUT = Path("/path/to/cfdem/data/analysis_output")
df = pd.read_csv(OUT / "max_thaw_depth_summary.csv")
toe = df[(df.site == "QSH-3#") & (df.cable == "四号电缆")].sort_values("year")
toe = toe[toe.year <= 2024]

# 线性趋势: 融化深度增速
z = np.polyfit(toe.year, toe.max_thaw_depth_m, 1)
print(f"坡脚融化深度增速: {z[0]:.2f} m/a (R²={np.corrcoef(toe.year, toe.max_thaw_depth_m)[0,1]**2:.2f})")

years_f = np.arange(2020, 2034)
proj = np.polyval(z, years_f)

set_pub_style()
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(DOUBLE, 62 * MM))

# (a) 融化深度: 实测 + 外推
ax1.plot(toe.year, toe.max_thaw_depth_m, "o-", color="tab:blue", ms=4, lw=1.1,
         label="measured (Sec.3 toe)")
ax1.plot(years_f, proj, "--", color="tab:red", lw=1.1,
         label=f"trend projection (+{z[0]:.2f} m/a)")
# √t 减速支(扩散控制下限): 以 2020→2024 实测变化描定
z24, z20 = toe.max_thaw_depth_m.iloc[-1], toe.max_thaw_depth_m.iloc[0]
dec = z24 + (z24 - z20) * (np.sqrt((years_f - 2020) / (2024 - 2020)) - 1)
dec[years_f <= 2024] = np.nan
ax1.plot(years_f, dec, "-.", color="0.45", lw=1.1,
         label="decelerated (√t) branch")
ax1.axvspan(2024.5, 2033, color="tab:red", alpha=0.06)
ax1.text(2026.2, 3.0, "trend-persistence scenario (upper bound);\ndiffusion-limited thaw likely decelerates",
         fontsize=6, color="tab:red")
ax1.set_xlabel("Year"); ax1.set_ylabel("Max. thaw depth at bank toe (m)")
ax1.legend(fontsize=7, loc="upper left")
ax1.grid(alpha=0.25, lw=0.4)
ax1.set_title("(a) Toe thaw depth: measured & projected", loc="left")
ax1.set_xlim(2019.6, 2033.2)

# (b) 累计后退包络(2023 为起点, DSM 实测速率 2.7 m/a 中性, ±40% 包络, 10 年)
yrs = np.arange(2023, 2034)
base = 2.7 * (yrs - 2023)
ax2.plot(yrs, base, "-", color="tab:red", lw=1.3, label="2.7 m/a (DSM 2022–23 rate)")
ax2.fill_between(yrs, 0.6 * base, 1.4 * base, color="tab:red", alpha=0.15,
                 label="±40% envelope")
ax2.plot([2023], [0], "ko", ms=4)
ax2.annotate("2023 DSM baseline\n(toe in year-round\ncritical state since 2023)",
             (2023, 0), xytext=(2024.0, 10), fontsize=6.5,
             arrowprops=dict(arrowstyle="->", lw=0.6))
ax2.text(2027.6, 2.5, "constant-rate scenario (upper bound);\nchannel widening will reduce shear\nand self-limit retreat", fontsize=6, color="tab:red")
ax2.set_xlabel("Year"); ax2.set_ylabel("Cumulative bank retreat (m)")
ax2.set_xlim(2022.6, 2033.2)
ax2.set_ylim(0, 30)
ax2.legend(fontsize=7, loc="upper left")
ax2.grid(alpha=0.25, lw=0.4)
ax2.set_title("(b) Projected cumulative retreat (trend-persistence)", loc="left")

fig.tight_layout()
save(fig, "Fig12_projection")

# 输出关键数字
print(f"2023 起 10 年后(2033)中性预测后退: {2.7*10:.0f} m (包络 {0.6*27:.0f}~{1.4*27:.0f} m)")
