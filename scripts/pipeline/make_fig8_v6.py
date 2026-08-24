#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.8 岸坡断面 (v6): 坡面剖面 初态 vs 末态, 4 工况 — 数据: DEM dumps"""
import sys, re
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
from pathlib import Path

def rd(f):
    txt=open(f).read().split("ITEM: TIMESTEP"); blk=txt[1]
    step=int(blk.strip().split("\n")[0])
    header=[l for l in blk.split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows=blk.split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data=np.array([r.split() for r in rows if r.strip()],dtype=float)
    return step,{n:data[:,i] for i,n in enumerate(header)}

def profile(case):
    post=Path(f"/path/to/cfdem/cases/{case}/DEM/post")
    ds=sorted(post.glob("dump*.liggghts_run"),key=lambda f:int(re.search(r"dump(\d+)\.",f.name).group(1)))
    profs=[]
    for f in (ds[0], ds[-1]):
        s,d=rd(f)
        m=(d["x"]>1.0)&(d["x"]<2.0)
        yb=np.arange(0.6,3.01,0.1); zp=[]
        for y0 in yb:
            mm=m&(d["y"]>=y0)&(d["y"]<y0+0.1)
            zp.append(np.percentile(d["z"][mm],95) if mm.sum()>3 else np.nan)
        profs.append((yb, np.array(zp)))
    return profs

set_pub_style()
fig, axes = plt.subplots(1, 4, figsize=(DOUBLE, 50*MM), sharey=True)
cases = [("bankSlope_v6_Tf_U20_s1","frozen, U=2 m/s"),
         ("bankSlope_v6_Tm_U20_s1","critical, U=2 m/s"),
         ("bankSlope_v6_Tt_U20_s1","thawed, U=2 m/s"),
         ("bankSlope_v6_Tt_U30_s1","thawed, U=3 m/s")]
for ax, (case, lab) in zip(axes, cases):
    (yb,z0),(yb2,z1) = profile(case)
    ax.plot(z0, yb, "k-", lw=1.2, label="initial")
    ax.plot(z1, yb2, "r-", lw=1.2, label="t = 10 s")
    ax.set_title(lab, fontsize=7.5)
    ax.grid(alpha=0.25, lw=0.4)
    ax.set_xlabel("surface elevation z (m)")
    ax.set_xlim(-0.05, 0.85); ax.set_ylim(0.5, 3.0)
axes[0].set_ylabel("y (m)")
axes[0].legend(fontsize=6.5, loc="lower right")
fig.tight_layout()
save(fig, "Fig8_cross_sections")
print("Fig.8 done")
