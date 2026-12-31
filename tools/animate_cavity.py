"""Render an animation from step_*.vtk files with ParaView's pvpython.

For a smooth animation set output_every smaller in the case file first,
e.g. output_every = 2000 (and print_every = 2000), then rerun lbm.exe.

Usage:
    pvpython tools/animate_cavity.py [pattern] [out.gif]
    pvpython tools/animate_cavity.py "lid_driven_cavity_step_*.vtk" cavity.gif

Writes one PNG per frame next to the GIF (frames/); if Pillow is importable
in pvpython the frames are also assembled into the GIF, otherwise assemble
with any tool, e.g. ImageMagick:  magick -delay 8 frames/*.png cavity.gif
"""
import glob
import os
import re
import sys

from paraview.simple import (ColorBy, GetActiveViewOrCreate, GetColorTransferFunction,
                             Hide, LegacyVTKReader, Render, SaveScreenshot, Show, Text)

pattern = sys.argv[1] if len(sys.argv) > 1 else "lid_driven_cavity_step_*.vtk"
out = sys.argv[2] if len(sys.argv) > 2 else "cavity.gif"
files = sorted(glob.glob(pattern))
if not files:
    sys.exit("no files match " + pattern)

os.makedirs("frames", exist_ok=True)
view = GetActiveViewOrCreate("RenderView")
view.ViewSize = [700, 700]
view.Background = [1, 1, 1]

# One reusable title overlay, updated per frame (like a matplotlib title).
title = Text()
title_disp = Show(title, view)
title_disp.Position = [0.02, 0.93]
title_disp.FontSize = 28
title_disp.Color = [0.0, 0.0, 0.0]

frames = []
for i, vtk in enumerate(files):
    data = LegacyVTKReader(FileNames=[vtk])
    disp = Show(data, view)
    ColorBy(disp, ("POINTS", "Velocity", "Magnitude"))
    GetColorTransferFunction("Velocity").RescaleTransferFunction(0.0, 0.1)
    disp.SetScalarBarVisibility(view, True)
    m = re.search(r"step_(\d+)", os.path.basename(vtk))
    title.Text = "step %d" % int(m.group(1)) if m else os.path.basename(vtk)
    view.ResetCamera()
    Render(view)
    frame = os.path.join("frames", "frame_%04d.png" % i)
    SaveScreenshot(frame, view, ImageResolution=[700, 700])
    frames.append(frame)
    print("wrote", frame, "from", vtk)
    Hide(data, view)  # next frame replaces this one; title source is reused

try:
    from PIL import Image
    imgs = [Image.open(f) for f in frames]
    imgs[0].save(out, save_all=True, append_images=imgs[1:], duration=80, loop=0)
    print("wrote", out)
except ImportError:
    print("Pillow not in pvpython; assemble frames/ into a GIF externally.")
