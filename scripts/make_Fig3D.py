#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig.9 3D 岸坡侵蚀三联图合成 — ParaView 渲染帧 + Times 标注
(a) 初始岸坡 (b) 冻结 t=3s (c) 融化 t=10s; 流向箭头标注
输入: figures/fig3d_parts/{a_initial,b_frozen,c_thawed}.png
输出: figures/Fig9_3d_bank.png/.pdf
"""
import sys
sys.path.insert(0, "/path/to/cfdem/scripts")
from pubstyle import *
import matplotlib.image as mpimg
from pathlib import Path

PARTS = Path("/path/to/cfdem/figures/fig3d_parts")
set_pub_style()

panels = [("a_initial.png", "(a) initial bank (t = 0)", False),
          ("b_frozen.png", "(b) frozen bank, t = 3 s (U = 2 m/s)", True),
          ("c_thawed.png", "(c) thawed bank, t = 10 s (U = 2 m/s)", True)]

def tight_crop(img, thr=250, pad=8):
    """裁掉白边(保留色标); 用行/列计数阈值抗边缘杂点"""
    mask = (img[..., :3] < thr / 255).any(axis=2)
    rowc, colc = mask.sum(axis=1), mask.sum(axis=0)
    rlim, clim = max(3, int(0.004 * img.shape[1])), max(3, int(0.004 * img.shape[0]))
    ys = np.where(rowc > rlim)[0]
    xs = np.where(colc > clim)[0]
    y0, y1 = max(ys.min() - pad, 0), min(ys.max() + pad, img.shape[0])
    x0, x1 = max(xs.min() - pad, 0), min(xs.max() + pad, img.shape[1])
    return img[y0:y1, x0:x1]

imgs = [tight_crop(mpimg.imread(PARTS / f)) for f, _, _ in panels]
h, w = imgs[0].shape[:2]

fig, axes = plt.subplots(3, 1, figsize=(SINGLE * 1.35, SINGLE * 1.35 * 3 * h / w))
for ax, (img, (f, ttl, arrow)) in zip(axes, zip(imgs, panels)):
    ax.imshow(img, aspect="auto")  # 各帧裁边后宽高比微差, 充满轴框消除空隙
    ax.set_axis_off()
    ax.set_title(ttl, fontsize=8.5, loc="left", pad=2)
    if arrow:
        # 流向: +x 在画面中指向右下(~15°), 置于左上空白区
        ax.annotate("", xy=(0.30, 0.86), xytext=(0.13, 0.93),
                    xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="-|>", lw=1.4, color="k"))
        ax.text(0.115, 0.955, "flow", transform=ax.transAxes, fontsize=8, style="italic")
fig.subplots_adjust(left=0.0, right=1.0, top=0.99, bottom=0.01, hspace=0.04)
save(fig, "Fig9_3d_bank")
print("saved Fig9_3d_bank")
