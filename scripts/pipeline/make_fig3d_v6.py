#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.9c (v6): 岸坡三维形貌 — 冻结 vs 融化 (U=2 m/s, t=10 s), 颗粒按位移量着色
数据: v6 dump (1:6 抽样)"""
import sys, re
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
from pathlib import Path
from matplotlib.colors import LogNorm

def rd(f):
    txt=open(f).read().split("ITEM: TIMESTEP"); blk=txt[1]
    header=[l for l in blk.split("\n") if l.startswith("ITEM: ATOMS")][0].split()[2:]
    rows=blk.split("ITEM: ATOMS")[1].strip().split("\n")[1:]
    data=np.array([r.split() for r in rows if r.strip()],dtype=float)
    return {n:data[:,i] for i,n in enumerate(header)}

def load(case):
    post=Path(f"/path/to/cfdem/cases/{case}/DEM/post")
    ds=sorted(post.glob("dump*.liggghts_run"),key=lambda f:int(re.search(r"dump(\d+)\.",f.name).group(1)))
    d0=rd(ds[0]); d1=rd(ds[-1])
    i0={int(i):k for k,i in enumerate(d0["id"])}
    X,Y,Z,M=[],[],[],[]
    for k,pid in enumerate(d1["id"]):
        j=i0.get(int(pid))
        if j is None: continue
        dd=np.linalg.norm([d1["x"][k]-d0["x"][j],d1["y"][k]-d0["y"][j],d1["z"][k]-d0["z"][j]])
        X.append(d1["x"][k]); Y.append(d1["y"][k]); Z.append(d1["z"][k]); M.append(dd)
    return np.array(X),np.array(Y),np.array(Z),np.array(M)

set_pub_style()
fig = plt.figure(figsize=(DOUBLE, 78*MM))
for i,(case,lab) in enumerate([("bankSlope_v6_Tf_U20_s1","(a) frozen, U = 2 m/s"),
                                ("bankSlope_v6_Tt_U20_s1","(b) thawed, U = 2 m/s")]):
    X,Y,Z,M = load(case)
    sel = np.arange(0, len(X), 6)  # 1:6 抽样
    ax = fig.add_subplot(1, 2, i+1, projection="3d")
    sc = ax.scatter(X[sel], Y[sel], Z[sel], c=M[sel]+1e-4, s=0.6, cmap="viridis",
                    norm=LogNorm(vmin=1e-3, vmax=1.0), rasterized=True, depthshade=False)
    ax.view_init(elev=18, azim=-62)
    ax.set_xlabel("x (m)", fontsize=7, labelpad=-8); ax.set_ylabel("y (m)", fontsize=7, labelpad=-8)
    ax.set_zlabel("z (m)", fontsize=7, labelpad=-8)
    ax.set_xlim(0,3); ax.set_ylim(0,3); ax.set_zlim(0,1.8)
    ax.set_box_aspect((3,3,1.2))
    ax.tick_params(labelsize=6, pad=-3)
    ax.set_title(lab, fontsize=8, loc="left")
    if i==1:
        cb = fig.colorbar(sc, ax=ax, shrink=0.55, pad=0.14)
        cb.set_label("|displacement| (m)", fontsize=7)
fig.tight_layout()
save(fig, "Fig9c_3d_bank")
print("Fig.9c 3D done")
