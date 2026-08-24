#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.DoD (v6): 坡面高程变化图 Δz = z_initial − z_final (红=侵蚀, 蓝=淤积)
数据: v6 dump (Tf/Tm/Tt @ U20 + Tt U30), colorbar 置于图下方不遮挡"""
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

def surf(case, which):
    post=Path(f"/path/to/cfdem/cases/{case}/DEM/post")
    ds=sorted(post.glob("dump*.liggghts_run"),key=lambda f:int(re.search(r"dump(\d+)\.",f.name).group(1)))
    s,d = rd(ds[0] if which=="i" else ds[-1])
    # (x,y) 网格表面高程: 各格 95 分位 z
    xb=np.arange(0,3.01,0.075); yb=np.arange(0.55,3.01,0.075)
    Z=np.full((len(yb)-1,len(xb)-1), np.nan)
    for i in range(len(yb)-1):
        for j in range(len(xb)-1):
            m=(d["x"]>=xb[j])&(d["x"]<xb[j+1])&(d["y"]>=yb[i])&(d["y"]<yb[i+1])
            if m.sum()>2: Z[i,j]=np.percentile(d["z"][m],95)
    return xb, yb, Z

set_pub_style()
fig, axes = plt.subplots(2, 2, figsize=(DOUBLE, 105*MM))
cases=[("bankSlope_v6_Tf_U20_s1","(a) frozen, U=2 m/s"),
       ("bankSlope_v6_Tm_U20_s1","(b) critical, U=2 m/s"),
       ("bankSlope_v6_Tt_U20_s1","(c) thawed, U=2 m/s"),
       ("bankSlope_v6_Tt_U30_s1","(d) thawed, U=3 m/s")]
pc=None
for ax,(case,lab) in zip(axes.flat, cases):
    xb,yb,Zi=surf(case,"i"); _,_,Zf=surf(case,"f")
    D=Zi-Zf
    pc=ax.pcolormesh(xb,yb,D,cmap="RdBu_r",vmin=-0.06,vmax=0.06,shading="auto")
    ax.axhline(0.6,color="k",ls="--",lw=0.7)
    ax.text(0.05,0.66,"bank toe",fontsize=6)
    ax.axvline(1.0,color="gray",ls=":",lw=0.5); ax.axvline(2.0,color="gray",ls=":",lw=0.5)
    ax.set_title(lab,fontsize=8,loc="left")
    ax.set_xlim(0,3); ax.set_ylim(0.55,3.0)
for ax in axes[0,:]:
    ax.set_xticklabels([]); ax.set_xlabel("")
for ax in axes[1,:]:
    ax.set_xlabel("x (m, flow direction)")
for ax in axes[:,1]:
    ax.set_yticklabels([]); ax.set_ylabel("")
for ax in axes[:,0]:
    ax.set_ylabel("y (m, channel → bank)")
fig.subplots_adjust(bottom=0.20, hspace=0.18, wspace=0.08, top=0.96)
cb=fig.colorbar(pc, ax=axes, orientation="horizontal", fraction=0.02, pad=0.12)
cb.set_label("Δz = z$_{initial}$ − z$_{final}$ (m)   (red: erosion, blue: deposition)")
save(fig,"FigDoD_erosion_map")
print("FigDoD done")
