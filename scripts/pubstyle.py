#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""出版级图件样式模块 — 所有 Fig 脚本统一引用
规范: Engineering Geology 双栏 174mm / 单栏 85mm, 300dpi+, Times, 英文
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

def set_pub_style():
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Nimbus Roman", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 8,
        "axes.linewidth": 0.6,
        "axes.labelsize": 8.5,
        "axes.titlesize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "legend.fontsize": 7,
        "legend.frameon": False,
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    })

MM = 1 / 25.4
SINGLE = 85 * MM   # 单栏
DOUBLE = 174 * MM  # 双栏

FIGDIR = "/path/to/cfdem/figures"

def save(fig, name):
    fig.savefig(f"{FIGDIR}/{name}.png")
    fig.savefig(f"{FIGDIR}/{name}.pdf")
    print(f"saved figures/{name}.png/.pdf")
