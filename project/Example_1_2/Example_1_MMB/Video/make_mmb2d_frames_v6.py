"""
make_mmb2d_frames_v6.py
Purpose : render one PNG tile per output step of a 2D MMB run (mmb2d_v4.i): true-scale deformation,
          specimen light gray, lever and posts dark gray, damaged interface elements drawn as thick
          viridis edges (damage 0..1), so the separation and the damage front are both visible.
Tool    : ParaView pvbatch (run: pvbatch make_mmb2d_frames_v6.py <exodus> <csv> <out_dir>).
Inputs  : MOOSE Exodus (disp_x, disp_y, elemental damage) and the run's CSV (tie-point displacements).
Outputs : <out_dir>/tile_0000.png ... (2400 x 700 px, white background, fixed camera) and
          <out_dir>/tile_times.csv (time of each tile, for matching CSV rows).
Style   : Academic_Style_Kit Guides/Figures.md Section 7 (white, fixed camera, fixed 0..1 range,
          viridis); colorbar and text are added in matplotlib (make_mmb2d_video_v1.py).
Changes : v6 writes tile_times.csv and takes the posts from the nearest CSV time (the Exodus may hold
          only every n-th step).
          v5 turns off the reader's own displacement (ApplyDisplacements = 0; v4 displaced twice),
          draws the damaged elements as thick wireframe colored by damage (v4 edges came out
          black), lighter lever, camera framed for the true motion (y -4.4 .. 30 mm).
          v4 sets the camera after the first render (v3 view was reset by ParaView), draws the
          damaged elements as thick edges (a 0.1 mm row is below one pixel), draws the lever posts
          from the CSV, and frames the raised lever of mmb2d_v4.i.
          v3: preset "Viridis"; v2: solid colors with ColorArrayName.
"""
import csv
import os
import sys
from paraview.simple import *

exo, csv_file, out = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(out, exist_ok=True)
L, h, yl = 51.0, 1.56, 1.56 + 15.0
W, H = 2400, 700
X0, X1, YC = -12.0, 106.0, 12.8          # framed region: x from X0 to X1, centered at y = YC

rows = {round(float(r["time"]), 10): r for r in csv.DictReader(open(csv_file))}

r = ExodusIIReader(FileName=exo)
r.ApplyDisplacements = 0
r.ElementVariables = ["damage"]
r.PointVariables = ["disp_"]
r.UpdatePipelineInformation()
times = list(r.TimestepValues)

merged = MergeBlocks(Input=r)
warp = WarpByVector(Input=merged, Vectors=["POINTS", "disp_"], ScaleFactor=1.0)
lever = WarpByVector(Input=MergeBlocks(Input=ExtractBlock(Input=r, Selectors=["/Root/ElementBlocks/lever"])),
                     Vectors=["POINTS", "disp_"], ScaleFactor=1.0)
damaged = Threshold(Input=warp, Scalars=["CELLS", "damage"], LowerThreshold=1e-3, UpperThreshold=1.0)
post_mid, post_end = Line(), Line()

view = CreateView("RenderView")
view.ViewSize = [W, H]
view.OrientationAxesVisibility = 0
try:
    view.UseColorPaletteForBackground = 0
except AttributeError:
    pass
view.Background = [1, 1, 1]

def solid(src, rgb, rep="Surface", width=1.0):
    d = Show(src, view)
    d.SetRepresentationType(rep)
    d.ColorArrayName = ["POINTS", ""]
    d.AmbientColor = d.DiffuseColor = rgb
    d.LineWidth = width
    return d

solid(warp, [0.80, 0.80, 0.80])
solid(lever, [0.62, 0.62, 0.62])
solid(post_mid, [0.30, 0.30, 0.30], width=4.0)
solid(post_end, [0.30, 0.30, 0.30], width=4.0)
d_dmg = Show(damaged, view)
d_dmg.SetRepresentationType("Wireframe")
ColorBy(d_dmg, ("CELLS", "damage"))
d_dmg.LineWidth = 6.0
lut = GetColorTransferFunction("damage")
lut.ApplyPreset("Viridis", True)
lut.AutomaticRescaleRangeMode = "Never"
lut.RescaleTransferFunction(0.0, 1.0)
d_dmg.SetScalarBarVisibility(view, False)

view.ViewTime = times[0]
Render(view)
view.CameraParallelProjection = 1
xc = 0.5 * (X0 + X1)
view.CameraPosition = [xc, YC, 500.0]
view.CameraFocalPoint = [xc, YC, 0.0]
view.CameraViewUp = [0.0, 1.0, 0.0]
view.CameraParallelScale = (X1 - X0) * H / W / 2.0

ctimes = sorted(rows)
open(os.path.join(out, "tile_times.csv"), "w").write("tile,time\n" + "".join(f"{k},{t!r}\n" for k, t in enumerate(times)))
for k, t in enumerate(times):
    row = rows[min(ctimes, key=lambda c: abs(c - t))]
    if row is not None:
        g = lambda n: float(row[n])
        post_mid.Point1 = [L + g("tie_mid_spec_x"), h + g("tie_mid_spec_y"), 0.01]
        post_mid.Point2 = [L + g("tie_mid_lever_x"), yl + g("tie_mid_lever_y"), 0.01]
        post_end.Point1 = [2 * L + g("tie_end_spec_x"), h + g("tie_end_spec_y"), 0.01]
        post_end.Point2 = [2 * L + g("tie_end_lever_x"), yl + g("tie_end_lever_y"), 0.01]
    view.ViewTime = t
    Render(view)
    SaveScreenshot(os.path.join(out, f"tile_{k:04d}.png"), view, ImageResolution=[W, H],
                   TransparentBackground=0)
print(f"wrote {len(times)} tiles to {out}")
