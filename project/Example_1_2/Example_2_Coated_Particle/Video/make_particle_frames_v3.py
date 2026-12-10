"""
make_particle_frames_v3.py
Purpose : render PNG tiles of the 3D coated-particle run: the octant mirrored to z <= 0 and seen from
          above (as in Paulino's figure, so the three layered cut faces show), displacement magnified
          (the true opening is about 1e-4 mm), matrix opaque so the magnified gap shows white, interface
          damage in viridis 0..1.
Tool    : ParaView pvbatch (run: pvbatch make_particle_frames_v3.py <exodus> <out_dir> <scale> <times_txt>).
Inputs  : MOOSE Exodus of particle_v4.i (disp_x, disp_y, disp_z; elemental damage on the coating
          elements next to the interface).
Outputs : <out_dir>/tile_0000.png ... (1400 x 1300 px, white background, fixed camera), one tile per
          time in <times_txt> (from select_particle_steps_v1.py); <out_dir>/tile_times.csv.
Style   : Academic_Style_Kit Guides/Figures.md Section 7. Colorbar, text and curve added in matplotlib.
Changes : v3 takes a list of output times instead of every n-th step, and writes tile_times.csv
          so the video script matches CSV rows by time.
          v2 makes the matrix opaque (v1 at 35 % opacity hid the gap), uses flatter lighting with
          the sketch colors, and outlines each block (feature edges).
"""
import os
import sys
from paraview.simple import *

exo, out, scale = sys.argv[1], sys.argv[2], float(sys.argv[3])
wanted = [float(x) for x in open(sys.argv[4]).read().split()]
os.makedirs(out, exist_ok=True)
W, H = 1400, 1300

r = ExodusIIReader(FileName=exo)
r.ApplyDisplacements = 0
r.ElementVariables = ["damage"]
r.PointVariables = ["disp_"]
r.UpdatePipelineInformation()
avail = list(r.TimestepValues)
times = [min(avail, key=lambda a: abs(a - w)) for w in wanted]

def block(name):
    b = MergeBlocks(Input=ExtractBlock(Input=r, Selectors=[f"/Root/ElementBlocks/{name}"]))
    w = WarpByVector(Input=b, Vectors=["POINTS", "disp_"], ScaleFactor=scale)
    return Transform(Input=w, Transform="Transform")

parts = {n: block(n) for n in ("particle", "coating", "matrix")}
for t in parts.values():
    t.Transform.Scale = [1.0, 1.0, -1.0]          # mirror: octant z <= 0, seen from above
damaged = Threshold(Input=parts["coating"], Scalars=["CELLS", "damage"], LowerThreshold=1e-3,
                    UpperThreshold=1.0)

view = CreateView("RenderView")
view.ViewSize = [W, H]
view.OrientationAxesVisibility = 0
try:
    view.UseColorPaletteForBackground = 0
except AttributeError:
    pass
view.Background = [1, 1, 1]

def solid(src, rgb):
    d = Show(src, view)
    d.SetRepresentationType("Surface")
    d.ColorArrayName = ["POINTS", ""]
    d.AmbientColor = d.DiffuseColor = rgb
    d.Ambient, d.Diffuse = 0.55, 0.45
    e = Show(FeatureEdges(Input=ExtractSurface(Input=src)), view)
    e.ColorArrayName = ["POINTS", ""]
    e.AmbientColor = e.DiffuseColor = [0.15, 0.15, 0.15]
    e.LineWidth = 1.5
    return d

solid(parts["particle"], [0.78, 0.78, 0.78])
solid(parts["coating"], [0.89, 0.95, 0.99])
solid(parts["matrix"], [0.93, 0.93, 0.93])
d_dmg = Show(damaged, view)
d_dmg.Ambient, d_dmg.Diffuse = 0.55, 0.45
ColorBy(d_dmg, ("CELLS", "damage"))
lut = GetColorTransferFunction("damage")
lut.ApplyPreset("Viridis", True)
lut.AutomaticRescaleRangeMode = "Never"
lut.RescaleTransferFunction(0.0, 1.0)
d_dmg.SetScalarBarVisibility(view, False)

view.ViewTime = times[0]
Render(view)
view.CameraPosition = [-3.0, -3.0, 2.6]
view.CameraFocalPoint = [0.55, 0.55, -0.55]
view.CameraViewUp = [0.0, 0.0, 1.0]
view.CameraParallelProjection = 1
view.CameraParallelScale = 1.25

for k, t in enumerate(times):
    view.ViewTime = t
    Render(view)
    SaveScreenshot(os.path.join(out, f"tile_{k:04d}.png"), view, ImageResolution=[W, H],
                   TransparentBackground=0)
with open(os.path.join(out, "tile_times.csv"), "w") as f:
    f.write("tile,time\n" + "".join(f"{k},{t:.10g}\n" for k, t in enumerate(times)))
print(f"wrote {len(times)} tiles to {out}")
