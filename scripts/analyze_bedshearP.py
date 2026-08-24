#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""周期湍流平床 Shields 分析:
1. 从 CFD 末态 U(z) 对数律段拟合 u* → τ_b = ρu*² → θ
2. 从 DEM dump 统计起动颗粒数 N_e(t)（位移>1d）→ 输运速率
3. 输运率-θ 外推 → θ_c(DEM)，对比文献 0.03~0.05（粗颗粒非黏性）
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import re

ROOT = Path("/path/to/cfdem/cases")
OUT = Path("/path/to/cfdem/data/analysis_output")
RHO, G, D = 1000.0, 9.81, 0.02
DRHO = 1500.0
DT_DEM = 5e-6
NZ, NY, NX = 18, 4, 46
CASES = {"1.0": "bedShearP", "1.5": "bedShearP_U15", "2.0": "bedShearP_U20",
         "2.5": "bedShearP_U25", "3.0": "bedShearP_U30"}

def read_U_profile(casedir):
    import os, subprocess
    cfd = ROOT / casedir / "CFD"
    if not (cfd / "6" / "U").exists():
        subprocess.run(["reconstructPar", "-latestTime", "-fields", "(U)"],
                       cwd=cfd, capture_output=True)
    ts = sorted([d for d in os.listdir(cfd) if re.match(r"^\d", d)], key=float)
    t = ts[-1]
    txt = open(cfd / t / "U").read()
    m = re.search(r"internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    vals = re.findall(r"\(([^)]+)\)", m.group(2))
    U = np.array([v.split() for v in vals], dtype=float)
    Um = U.reshape(NZ, NY, NX, 3)[:, :, :, 0].mean(axis=(1, 2))
    return Um

def fit_ustar(Um):
    """对数律拟合: U = (u*/κ) ln(z/z0), 用 z∈[0.2, 0.7]m 段"""
    z = (np.arange(NZ) + 0.5) * 1.2 / NZ
    m = (z > 0.2) & (z < 0.7)
    # U = a*ln z + b → u* = a*κ
    a, b = np.polyfit(np.log(z[m]), Um[m], 1)
    ustar = a * 0.41
    return ustar

def entrainment(casedir):
    post = ROOT / casedir / "DEM" / "post"
    dumps = sorted(post.glob("dump*.liggghts_run"),
                   key=lambda f: int(re.search(r"dump(\d+)\.", f.name).group(1)))
    if not dumps:
        return None, None
    def rd(f):
        txt = open(f).read().split("ITEM: TIMESTEP")
        step = int(txt[1].split("\n")[1])
        header = [l for l in txt[1].split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
        rows = txt[1].split("ITEM: ATOMS")[1].strip().split("\n")[1:]
        data = np.array([r.split() for r in rows if r.strip()], dtype=float)
        return step, {n: data[:, i] for i, n in enumerate(header)}
    s0, d0 = rd(dumps[0])
    pos0 = {int(i): (d0["x"][k], d0["z"][k]) for k, i in enumerate(d0["id"])}
    ts, nes = [], []
    for f in dumps[1:]:
        s, d = rd(f)
        ne = sum(1 for k, pid in enumerate(d["id"])
                 if int(pid) not in pos0 or
                 np.hypot(d["x"][k] - pos0[int(pid)][0], d["z"][k] - pos0[int(pid)][1]) > D)
        ts.append(s * DT_DEM); nes.append(ne)
    return np.array(ts), np.array(nes)

rows = []
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
for U, case in CASES.items():
    f = ROOT / case / "DEM" / "post"
    if not (f / "coupling_forces.txt").exists():
        print(f"U={U}: 未完成"); continue
    Um = read_U_profile(case)
    ustar = fit_ustar(Um)
    tau = RHO * ustar**2
    theta = tau / (DRHO * G * D)
    ts, nes = entrainment(case)
    m = ts >= 3.0     # 准稳段
    rate = np.polyfit(ts[m], nes[m], 1)[0] if m.sum() > 2 else np.nan
    rows.append((float(U), ustar, tau, theta, rate))
    ax1.plot(ts, nes, label=f"U={U} (θ={theta:.3f})")
    print(f"U={U}: u*={ustar:.3f} m/s, τ_b={tau:.2f} Pa, θ={theta:.4f}, 输运率={rate:.1f}/s")

ax1.set_xlabel("t (s)"); ax1.set_ylabel("N_e (>1d)")
ax1.legend(fontsize=7); ax1.grid(alpha=0.3)

rs = np.array([r for r in rows if not np.isnan(r[4])])
if len(rs) >= 2:
    ax2.plot(rs[:, 3], rs[:, 4], "o-")
    pos = rs[rs[:, 4] > 0.5]
    if len(pos) >= 2:
        zf = np.polyfit(pos[:, 3], pos[:, 4], 1)
        th_c = -zf[1] / zf[0]
        thl = np.linspace(max(th_c, 0), rs[:, 3].max(), 10)
        ax2.plot(thl, zf[0] * thl + zf[1], "k--", lw=0.8)
        ax2.plot([th_c], [0], "r*", ms=14)
        ax2.annotate(f"θ_c(DEM)={th_c:.3f}", (th_c, 0), xytext=(8, 8),
                     textcoords="offset points", color="r")
        print(f"\n>>> θ_c(DEM) = {th_c:.4f}")
ax2.axvspan(0.03, 0.05, color="g", alpha=0.15)
ax2.set_xlabel("Shields θ"); ax2.set_ylabel("transport rate (particles/s)")
ax2.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(OUT / "bedshearP_shields.png", dpi=140)
print("已保存:", OUT / "bedshearP_shields.png")
