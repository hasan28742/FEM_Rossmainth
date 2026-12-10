"""
make_particle_frames_v4.py
Purpose : render PNG tiles of the 3D coated-particle run as a head-on quarter cross-section (the cut
          plane z = 0 of the octant), the same view as the sketch ex2_sim_v2. Nothing lies behind a slice,
          so the magnified gap between coating and matrix shows as white background.
Tool    : ParaView pvbatch (run: pvbatch make_particle_frames_v4.py <exodus> <out_dir> <scale> <times_txt>).
Inputs  : MOOSE Exodus of particle_v4.i (disp_x, disp_y, disp_z; elemental damage on the coating
          elements next to the interface); times from select_particle_steps_v1.py.
Outputs : <out_dir>/tile_0000.png ... (1300 x 1300 px, white background, fixed camera),
          <out_dir>/tile_times.csv.
Style   : Academic_Style_Kit Guides/Figures.md Section 7. Colorbar, text and curve added in matplotlib.
Changes : v4 shows the cut plane head-on instead of the 3D octant from above: in v3 the opened gap was
          seen against the matrix cavity wall (gray), not against white, and did not stand out.
          v3 took a list of output times and wrote tile_times.csv.
"""
import os
import sys
from paraview.simple import *

exo, out, scale = sys.argv[1], sys.argv[2], float(sys.argv[3])
wanted = [float(x) for x in open(sys.argv[4]).read().split()]
os.makedirs(out, exist_ok=True)
W, H = 1300, 1300
Z_CUT = 1e-6                                       # just inside the octant (z >= 0), on the sym_z face

r = ExodusIIReader(FileName=exo)
r.ApplyDisplacements = 0
r.ElementVariables = ["damage"]
r.PointVariables = ["disp_"]
r.UpdatePipelineInformation()
avail = list(r.TimestepValues)
times = [min(avail, key=lambda a: abs(a - w)) for w in wanted]

def cut(src):
    s = Slice(Input=src)
    s.SliceType = "Plane"
    s.SliceType.Origin = [0.0, 0.0, Z_CUT]
    s.SliceType.Normal = [0.0, 0.0, 1.0]
    s.Triangulatetheslice = 0                       # keep the hex faces as quads
    return WarpByVector(Input=s, Vectors=["POINTS", "disp_"], ScaleFactor=scale)

def block(name):
    return MergeBlocks(Input=ExtractBlock(Input=r, Selectors=[f"/Root/ElementBlocks/{name}"]))

blk = {n: block(n) for n in ("particle", "coating", "matrix")}
parts = {n: cut(b) for n, b in blk.items()}
damaged = cut(Threshold(Input=blk["coating"], Scalars=["CELLS", "damage"], LowerThreshold=1e-3,
                        UpperThreshold=1.0))

view = CreateView("RenderView")
view.ViewSize = [W, H]
view.OrientationAxesVisibility = 0
try:
    view.UseColorPaletteForBackground = 0
except AttributeError:
    pass
view.Background = [1, 1, 1]

def flat(src, rgb):
    d = Show(src, view)
    d.SetRepresentationType("Surface")
    d.ColorArrayName = ["POINTS", ""]
    d.AmbientColor = d.DiffuseColor = rgb
    d.Ambient, d.Diffuse = 1.0, 0.0                 # flat 2D look, no shading
    d.SetRepresentationType("Surface With Edges")   # faint element edges: the mesh stays visible
    d.EdgeColor = [0.62, 0.62, 0.62]
    e = Show(FeatureEdges(Input=src, BoundaryEdges=1, FeatureEdges=0, NonManifoldEdges=0,
                          ManifoldEdges=0), view)
    e.ColorArrayName = ["POINTS", ""]
    e.AmbientColor = e.DiffuseColor = [0.15, 0.15, 0.15]
    e.LineWidth = 2.0
    return d

flat(parts["particle"], [0.70, 0.70, 0.70])        # sketch colors: particle gray, coating light blue,
flat(parts["coating"], [0.80, 0.90, 0.98])         # matrix light gray
flat(parts["matrix"], [0.88, 0.88, 0.88])
d_dmg = Show(damaged, view)
d_dmg.Ambient, d_dmg.Diffuse = 1.0, 0.0
d_dmg.SetRepresentationType("Surface With Edges")
d_dmg.EdgeColor = [0.62, 0.62, 0.62]
ColorBy(d_dmg, ("CELLS", "damage"))
lut = GetColorTransferFunction("damage")
lut.ApplyPreset("Viridis", True)
lut.AutomaticRescaleRangeMode = "Never"
lut.RescaleTransferFunction(0.0, 1.0)
d_dmg.SetScalarBarVisibility(view, False)

view.ViewTime = times[0]
Render(view)
view.CameraPosition = [0.76, 0.76, 10.0]
view.CameraFocalPoint = [0.76, 0.76, 0.0]
view.CameraViewUp = [0.0, 1.0, 0.0]
view.CameraParallelProjection = 1
view.CameraParallelScale = 0.82

for k, t in enumerate(times):
    view.ViewTime = t
    Render(view)
    SaveScreenshot(os.path.join(out, f"tile_{k:04d}.png"), view, ImageResolution=[W, H],
                   TransparentBackground=0)
with open(os.path.join(out, "tile_times.csv"), "w") as f:
    f.write("tile,time\n" + "".join(f"{k},{t:.10g}\n" for k, t in enumerate(times)))
print(f"wrote {len(times)} tiles to {out}")
