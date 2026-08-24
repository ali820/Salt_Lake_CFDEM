#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""投稿级 3D 岸坡渲染 v2 — v5b, 裁掉冻结带, 按位移(粒径倍数)着色
(a) 初始岸坡(按 z) (b) 冻结 t=3s(按 disp) (c) 融化 t=10s(按 disp)
"""
from paraview.simple import *
from pathlib import Path
import sys

OUT = Path("/path/to/cfdem/figures/fig3d_parts")
OUT.mkdir(exist_ok=True)
CASE = Path("/path/to/cfdem/cases")
PANELS = [
    (CASE/"bankSlope_v5b_Tf_U20/DEM/post/vtk/particles_00150000.vtk", "z", "a_initial"),
    (CASE/"bankSlope_v5b_Tf_U20/DEM/post/vtk/particles_00750000.vtk", "z", "b_frozen"),
    (CASE/"bankSlope_v5b_Tt_U20/DEM/post/vtk/particles_02150000.vtk", "z", "c_thawed"),
]
GHOST = CASE/"bankSlope_v5b_Tf_U20/DEM/post/vtk/particles_00150000.vtk"  # 初始岸坡(幽灵叠加)
X0, X1 = 0.32, 2.68          # 裁掉冻结带
CAM_POS = [7.0, -5.0, 2.2]
CAM_FOC = [1.5, 1.6, 0.35]
PSCALE = 1.7
ONLY = sys.argv[1] if len(sys.argv) > 1 else None

for vtk, field, tag in PANELS:
    if ONLY and ONLY not in tag:
        continue
    reader = OpenDataFile(str(vtk))
    c1 = Clip(Input=reader)
    c1.ClipType = 'Plane'; c1.ClipType.Origin = [X0, 0, 0]; c1.ClipType.Normal = [-1, 0, 0]
    c2 = Clip(Input=c1)
    c2.ClipType = 'Plane'; c2.ClipType.Origin = [X1, 0, 0]; c2.ClipType.Normal = [1, 0, 0]
    glyph = Glyph(Input=c2, GlyphType='Sphere', GlyphMode='All Points')
    glyph.ScaleArray = ['POINTS', 'radius']
    glyph.ScaleFactor = 2.6
    glyph.GlyphType.ThetaResolution = 16
    glyph.GlyphType.PhiResolution = 16

    rv = CreateView('RenderView')
    rv.ViewSize = [1600, 950]
    rv.UseColorPaletteForBackground = 0
    rv.Background = [1, 1, 1]
    rv.Background2 = [1, 1, 1]
    rv.BackgroundColorMode = "Single Color"
    rv.OrientationAxesVisibility = 1
    rv.OrientationAxesLabelColor = [0, 0, 0]
    disp = Show(glyph, rv)
    ColorBy(disp, ('POINTS', field))
    lut = GetColorTransferFunction(field)
    if field == 'z':
        lut.ApplyPreset('Earth', True)
        lut.RescaleTransferFunction(0.0, 0.8)
        title = 'z (m)'
    else:
        # 自定义: 白→黄→橙→红→深红 (0=未动, ≥10d 饱和)
        lut.RGBPoints = [0.0, 0.96, 0.96, 0.96,
                         1.0, 1.0, 0.9, 0.45,
                         3.0, 1.0, 0.55, 0.1,
                         6.0, 0.8, 0.05, 0.05,
                         10.0, 0.35, 0.0, 0.0]
        lut.RescaleTransferFunction(0.0, 10.0)
        title = '|displacement| (d)'
    try:
        rv.EnableRayTracing = 1
        rv.Shadows = 1
        rv.AmbientSamples = 4
        rv.SamplesPerPixel = 4
        disp.OSPRayMaterial = 'Principled'
    except Exception:
        disp.Specular = 0.35; disp.SpecularPower = 24
    sb = GetScalarBar(lut, rv)
    sb.Visibility = 1
    sb.Title = title
    sb.ComponentTitle = ''
    sb.AutomaticLabelFormat = 0
    sb.LabelFormat = '%.1f'
    sb.AddRangeLabels = 0
    sb.DrawDataRange = 0
    sb.LabelColor = [0, 0, 0]
    sb.TitleColor = [0, 0, 0]
    disp.SetScalarBarVisibility(rv, True)
    # 地面参考面
    try:
        fl = Plane()
        fl.Origin = [-0.2, -0.2, 0.0]
        fl.Point1 = [3.2, -0.2, 0.0]
        fl.Point2 = [-0.2, 3.2, 0.0]
        fl.XResolution = 1; fl.YResolution = 1
        fld = Show(fl, rv)
        fld.DiffuseColor = [0.93, 0.93, 0.93]
        fld.OSPRayMaterial = 'Principled'
    except Exception as e:
        print("地面失败:", e)
    rv.CameraPosition = CAM_POS
    rv.CameraFocalPoint = CAM_FOC
    rv.CameraViewUp = [0, 0, 1]
    rv.CameraParallelProjection = 1
    rv.CameraParallelScale = PSCALE
    # 初始岸坡线框参照 (b/c 面板): 坡脚线+坡顶线+两条坡肩棱线
    if tag != "a_initial":
        zc = 0.66  # 初始坡顶实测高(z95)
        for pts in [[(X0, 0.6, 0.0125), (X1, 0.6, 0.0125)],      # 坡脚线
                    [(X0, 3.0, zc), (X1, 3.0, zc)],              # 坡顶线
                    [(X0, 0.6, 0.0125), (X0, 3.0, zc)],          # 左棱
                    [(X1, 0.6, 0.0125), (X1, 3.0, zc)]]:         # 右棱
            ln = PolyLineSource()
            ln.Points = [c for p in pts for c in p]  # 展平为 [x0,y0,z0,x1,y1,z1]
            tb = Tube(Input=ln)
            tb.Radius = 0.007
            tb.NumberofSides = 8
            ld = Show(tb, rv)
            ld.DiffuseColor = [0.1, 0.1, 0.1]
            try:
                ld.OSPRayMaterial = 'Principled'
            except Exception:
                pass
    out = OUT / f"{tag}.png"
    SaveScreenshot(str(out), rv, ImageResolution=(1600, 950))
    print("RENDERED", out)
    for obj in ['disp', 'glyph', 'c2', 'c1', 'reader', 'fld', 'fl', 'rv']:
        try:
            Delete(eval(obj))
        except Exception:
            pass
