"""
make_mmb3d_frames_v4.py
Purpose : render PNG tiles of the 3D MMB run (mmb3d_v4.i): the half-width model mirrored about the mid
          plane z = 12.7 mm to show the full width, true-scale deformation, upper arm semi-transparent
          so the damage front on the interface (viridis 0..1) shows across the width, lever in gray.
Tool    : ParaView pvbatch (run: pvbatch make_mmb3d_frames_v4.py <exodus> <out_dir>).
Inputs  : MOOSE Exodus of mmb3d_v4.i (disp_x, disp_y, disp_z; elemental damage on lower-arm interface cells).
Outputs : <out_dir>/tile_0000.png ... (2400 x 1100 px, white background, fixed perspective camera),
          <out_dir>/tile_times.csv (time of each tile).
Style   : Academic_Style_Kit Guides/Figures.md Section 7; colorbar and curve added in matplotlib.
Changes : v4 writes tile_times.csv (for make_mmb2d_video_v3.py).
          v3 zooms in (dolly 1.6; v2 left wide margins).
          v2 fits the camera to the whole model (v1 cut it off), makes the lever translucent, and
          draws the lower arm only where undamaged so damaged cells no longer z-fight with it.
"""
import os
import sys
from paraview.simple import *

exo, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
W, H = 2400, 1100

r = ExodusIIReader(FileName=exo)
r.ApplyDisplacements = 0
r.ElementVariables = ["damage"]
r.PointVariables = ["disp_"]
r.UpdatePipelineInformation()
times = list(r.TimestepValues)

def part(name):
    b = MergeBlocks(Input=ExtractBlock(Input=r, Selectors=[f"/Root/ElementBlocks/{name}"]))
    w = WarpByVector(Input=b, Vectors=["POINTS", "disp_"], ScaleFactor=1.0)
    m = Reflect(Input=w)
    m.Plane = "Z Max"                      # mirror about z = 12.7 (the symmetry plane)
    m.CopyInput = 1
    return m

lower, upper, lever = part("lower_arm"), part("upper_arm"), part("lever")
damaged = Threshold(Input=lower, Scalars=["CELLS", "damage"], LowerThreshold=1e-3, UpperThreshold=1.0)
intact = Threshold(Input=lower, Scalars=["CELLS", "damage"], LowerThreshold=-1.0, UpperThreshold=1e-3)

view = CreateView("RenderView")
view.ViewSize = [W, H]
view.OrientationAxesVisibility = 0
try:
    view.UseColorPaletteForBackground = 0
except AttributeError:
    pass
view.Background = [1, 1, 1]

def solid(src, rgb, opacity=1.0):
    d = Show(src, view)
    d.SetRepresentationType("Surface")
    d.ColorArrayName = ["POINTS", ""]
    d.AmbientColor = d.DiffuseColor = rgb
    d.Ambient, d.Diffuse = 0.45, 0.55
    d.Opacity = opacity
    return d

solid(intact, [0.80, 0.80, 0.80])
solid(upper, [0.70, 0.80, 0.92], opacity=0.45)
solid(lever, [0.55, 0.55, 0.55], opacity=0.35)
d_dmg = Show(damaged, view)
ColorBy(d_dmg, ("CELLS", "damage"))
lut = GetColorTransferFunction("damage")
lut.ApplyPreset("Viridis", True)
lut.AutomaticRescaleRangeMode = "Never"
lut.RescaleTransferFunction(0.0, 1.0)
d_dmg.SetScalarBarVisibility(view, False)

view.ViewTime = times[0]
Render(view)
view.CameraFocalPoint = [47.0, 6.0, 12.7]
view.CameraPosition = [47.0 + 80.0, 6.0 + 50.0, 12.7 + 95.0]
view.CameraViewUp = [0.0, 1.0, 0.0]
view.CameraViewAngle = 24.0
view.ResetCamera(False)
GetActiveCamera().Dolly(1.6)

open(os.path.join(out, "tile_times.csv"), "w").write("tile,time\n" + "".join(f"{k},{t!r}\n" for k, t in enumerate(times)))
for k, t in enumerate(times):
    view.ViewTime = t
    Render(view)
    SaveScreenshot(os.path.join(out, f"tile_{k:04d}.png"), view, ImageResolution=[W, H],
                   TransparentBackground=0)
print(f"wrote {len(times)} tiles to {out}")
