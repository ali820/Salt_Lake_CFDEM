#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.9 位移场 (v6): 分析区颗粒位移 (y-z 投影), 冻结 vs 融化 — 数据: DEM dumps"""
import sys, re
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
from pathlib import Path

def rd(f):
    txt=open(f).read().split("ITEM: TIMESTEP"); blk=txt[1]
    header=[l for l in blk.split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows=blk.split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data=np.array([r.split() for r in rows if r.strip()],dtype=float)
    return {n:data[:,i] for i,n in enumerate(header)}

def disp(case):
    post=Path(f"/path/to/cfdem/cases/{case}/DEM/post")
    ds=sorted(post.glob("dump*.liggghts_run"),key=lambda f:int(re.search(r"dump(\d+)\.",f.name).group(1)))
    d0=rd(ds[0]); d1=rd(ds[-1])
    i0={int(i):k for k,i in enumerate(d0["id"])}
    rec=[]
    for k,pid in enumerate(d1["id"]):
        j=i0.get(int(pid))
        if j is None: continue
        if not (1.0<d0["x"][j]<2.0): continue
        dy=d1["y"][k]-d0["y"][j]; dz=d1["z"][k]-d0["z"][j]
        rec.append((d0["y"][j], d0["z"][j], dy, dz))
    r=np.array(rec)
    return r[:,0], r[:,1], r[:,2], r[:,3]

set_pub_style()
fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 62*MM))
for ax, case, lab in [(axes[0],"bankSlope_v6_Tf_U20_s1","(a) frozen, U = 2 m/s"),
                      (axes[1],"bankSlope_v6_Tt_U20_s1","(b) thawed, U = 2 m/s")]:
    y,z,dy,dz = disp(case)
    mag=np.sqrt(dy**2+dz**2)
    from matplotlib.colors import LogNorm
    sc=ax.scatter(z, y, c=mag+1e-4, s=0.3, cmap="viridis", norm=LogNorm(vmin=1e-3, vmax=1.0), rasterized=True)
    ax.set_xlabel("z (m)"); ax.set_ylabel("y (m)")
    ax.set_title(lab, fontsize=8, loc="left")
    ax.set_xlim(-0.05, 1.0); ax.set_ylim(0.4, 3.0)
    plt.colorbar(sc, ax=ax, label="|displacement| (m)", shrink=0.85)
fig.tight_layout()
save(fig, "Fig9_displacement_field")
print("Fig.9 done")
