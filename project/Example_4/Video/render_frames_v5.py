"""
render_frames_v5.py  (run with pvbatch)
Purpose : Example 4 video, left panel. Mid-plane cut (y = 0) of the thesis case T45S05
          (Step 2), deformed with displacements x10 so the slip on the 45 deg fracture
          is visible. Rock colored by von Mises stress (MPa); the fracture line colored
          by its cohesive damage d (0 = intact, 1 = debonded).
Tool    : ParaView 6.1 pvbatch; Academic_Style_Kit look (Times, white background,
          viridis for the field, fixed color ranges and camera for every frame)
Inputs  : argv[1] = Step-2 Exodus file (step2_deviatoric.e), argv[2] = frame folder
Outputs : <frame folder>/render_0000.png ... (1000 x 944 px, one per time step)
Change  : one Render() before the camera is set (ParaView resets the camera on the first
          render, which undid the v4 zoom)
          (v4 vs v3: camera zoomed out and recentred: at the end of Step 2 the slipped lower block
          ran under the color bars (x10 slip is about 30 mm on screen)
          (v3 vs v2: fracture colors light gray (d = 0) to red (d = 1) instead of the reversed "Reds"
          preset; color-bar range labels as plain numbers;
          v2 vs v1: preset name "Viridis" for ParaView 6.1)
"""
import os
import sys

from paraview.simple import (ExodusIIReader, MergeBlocks, WarpByVector, Slice, Calculator,
                             GetActiveViewOrCreate, Show, Hide, ColorBy, GetColorTransferFunction,
                             GetScalarBar, Text, SaveScreenshot, Render)

EXO, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
SCALE = 10.0                    # displacement magnification
W, H = 1000, 944                # px; left part of a 1920 x 944 frame (12.0 x 5.9 in at 160 px/in)
VM_MAX = 80.0                   # MPa, fixed color range for von Mises

# rock: the two volume blocks only
rock_r = ExodusIIReader(FileName=EXO)
rock_r.ElementBlocks = ['Unnamed block ID: 1', 'Unnamed block ID: 2']
rock_r.SideSetArrayStatus = []
rock_r.PointVariables = ['disp_']
rock_r.ElementVariables = ['vonmises']
rock = MergeBlocks(Input=rock_r)
rock_w = WarpByVector(Input=rock, Vectors=['POINTS', 'disp_'], ScaleFactor=SCALE)
rock_s = Slice(Input=rock_w, SliceType='Plane')
rock_s.SliceType.Origin = [0.0, 0.0, 0.075]
rock_s.SliceType.Normal = [0.0, 1.0, 0.0]
vm = Calculator(Input=rock_s, AttributeType='Cell Data', ResultArrayName='vm_MPa',
                Function='vonmises/1e6')

# fracture: the upper-interface side set
frac_r = ExodusIIReader(FileName=EXO)
frac_r.ElementBlocks = []
frac_r.SideSetArrayStatus = ['upper_interface']
frac_r.PointVariables = ['disp_', 'czm_damage']
frac = MergeBlocks(Input=frac_r)
frac_w = WarpByVector(Input=frac, Vectors=['POINTS', 'disp_'], ScaleFactor=SCALE)
frac_s = Slice(Input=frac_w, SliceType='Plane')
frac_s.SliceType.Origin = [0.0, 0.0, 0.075]
frac_s.SliceType.Normal = [0.0, 1.0, 0.0]

view = GetActiveViewOrCreate('RenderView')
view.ViewSize = [W, H]
view.Background = [1, 1, 1]
try:
    view.UseColorPaletteForBackground = 0
except AttributeError:
    pass
view.OrientationAxesVisibility = 0
view.CameraParallelProjection = 1

d_rock = Show(vm, view)
ColorBy(d_rock, ('CELLS', 'vm_MPa'))
lut_vm = GetColorTransferFunction('vm_MPa')
lut_vm.ApplyPreset('Viridis', True)
lut_vm.RescaleTransferFunction(0.0, VM_MAX)
lut_vm.AutomaticRescaleRangeMode = 'Never'
d_rock.SetScalarBarVisibility(view, True)

d_frac = Show(frac_s, view)
ColorBy(d_frac, ('POINTS', 'czm_damage'))
d_frac.LineWidth = 7.0
lut_d = GetColorTransferFunction('czm_damage')
lut_d.RGBPoints = [0.0, 0.878, 0.878, 0.878, 1.0, 0.718, 0.110, 0.110]   # #E0E0E0 -> #B71C1C
lut_d.RescaleTransferFunction(0.0, 1.0)
lut_d.AutomaticRescaleRangeMode = 'Never'
d_frac.SetScalarBarVisibility(view, True)

for lut, title, pos, fmt in [(lut_vm, 'von Mises (MPa)', [0.80, 0.52], '{:.0f}'), (lut_d, 'fracture damage d', [0.80, 0.08], '{:.1f}')]:
    bar = GetScalarBar(lut, view)
    bar.Title = title
    bar.ComponentTitle = ''
    bar.TitleFontFamily = 'Times'
    bar.LabelFontFamily = 'Times'
    bar.TitleFontSize = 30
    bar.LabelFontSize = 26
    bar.TitleColor = [0, 0, 0]
    bar.LabelColor = [0, 0, 0]
    bar.WindowLocation = 'Any Location'
    bar.Position = pos
    bar.ScalarBarLength = 0.38
    bar.RangeLabelFormat = fmt
    bar.LabelFormat = fmt

note = Text(Text='displacements x10')
d_note = Show(note, view)
d_note.FontFamily = 'Times'
d_note.FontSize = 30
d_note.Color = [0, 0, 0]
d_note.WindowLocation = 'Upper Left Corner'

# camera: look along +y at the x-z plane; block is 100 mm wide, 150 mm tall
Render(view)   # first render resets the camera; set ours afterwards
view.CameraPosition = [0.0, -1.0, 0.075]
view.CameraFocalPoint = [0.0, 0.0, 0.075]
view.CameraViewUp = [0.0, 0.0, 1.0]
view.CameraParallelScale = 0.112
# shift the block left so the color bars fit on the right
view.CameraPosition = [0.024, -1.0, 0.075]
view.CameraFocalPoint = [0.024, 0.0, 0.075]

times = list(rock_r.TimestepValues)
for i, t in enumerate(times):
    view.ViewTime = t
    Render(view)
    SaveScreenshot(os.path.join(OUT, f'render_{i:04d}.png'), view, ImageResolution=[W, H])
print(f'{len(times)} frames, t = {times[0]} .. {times[-1]}')
