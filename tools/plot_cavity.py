"""Regenerate the README cavity figure with ParaView's pvpython.

Usage:
    pvpython tools/plot_cavity.py [lid_driven_cavity_step_100000.vtk] [out.png]
"""
import os
import re
import sys

from paraview.simple import (ColorBy, GetActiveViewOrCreate, GetColorTransferFunction,
                             GetScalarBar, LegacyVTKReader, Render, SaveScreenshot,
                             Show, StreamTracer, Text)

vtk = sys.argv[1] if len(sys.argv) > 1 else "lid_driven_cavity_step_100000.vtk"
out = sys.argv[2] if len(sys.argv) > 2 else "docs/lid_driven_cavity.png"

view = GetActiveViewOrCreate("RenderView")
view.ViewSize = [900, 900]
view.Background = [1, 1, 1]

data = LegacyVTKReader(FileNames=[vtk])
disp = Show(data, view)
ColorBy(disp, ("POINTS", "Velocity", "Magnitude"))
lut = GetColorTransferFunction("Velocity")
lut.RescaleTransferFunction(0.0, 0.1)
bar = GetScalarBar(lut, view)
bar.Title = "Velocity Magnitude"
disp.SetScalarBarVisibility(view, True)

# Streamlines seeded along a horizontal line through the cavity centre.
bounds = data.GetDataInformation().GetBounds()
cx, cy = (bounds[0] + bounds[1]) / 2, (bounds[2] + bounds[3]) / 2
tracer = StreamTracer(Input=data, SeedType="High Resolution Line Source")
tracer.Vectors = ["POINTS", "Velocity"]
tracer.SeedType.Point1 = [bounds[0] + 5, cy, 0]
tracer.SeedType.Point2 = [bounds[1] - 5, cy, 0]
tracer.SeedType.Resolution = 40
tracer.MaximumStreamlineLength = 4 * (bounds[1] - bounds[0])
tdisp = Show(tracer, view)
tdisp.ColorArrayName = [None, ""]
tdisp.DiffuseColor = [0.1, 0.1, 0.1]
tdisp.LineWidth = 1.0

m = re.search(r"step_(\d+)", os.path.basename(vtk))
step = int(m.group(1)) if m else 100000
title = Text()
title.Text = "Lid-driven cavity, Re=1000, step %d" % step
title_disp = Show(title, view)
title_disp.Position = [0.02, 0.93]
title_disp.FontSize = 28
title_disp.Color = [0.0, 0.0, 0.0]

view.ResetCamera()
Render(view)
SaveScreenshot(out, view, ImageResolution=[900, 900])
print("wrote", out)
