# Simulation Video Guide (v2)

Changes: v2 adds Section 7 (playing the videos in PowerPoint, looping) and points to the loop-ready
MMB videos. v1 is in `Old_Versions/`.

How Hasan wants simulation results turned into presentation videos, and how the three videos of
the MATH 6660 cohesive-zone project (Dec 2026) were made. Hand this file to an agent at the start of a
new project. The agent reads it, asks the questions in Section 1, then works.

Before any figure, slide or video work, also read `/home/hasan/Academic_Style_Kit/AGENTS.md`
(style kit; do not edit it). This guide adds video rules on top of it.

Reference implementation (working scripts to copy and adapt):
`/home/hasan/Documents/FEM_Fall2027/project/Example_1_2/` (see its `INDEX.md`).

---

## 1. Ask Hasan first

Write the plan, ask these, and wait for "go" before long runs.

1. **Message.** What should the audience see in one sentence? (Example: "the crack front sweeps
   across the width", "the coating separates from the matrix all at once".)
2. **Audience.** Mixed math class, engineers, or a committee? This sets how much physics goes in
   the labels.
3. **Curve.** Which response curve goes beside the picture (load vs displacement, force vs
   opening)? Is there a closed form, a 1D model, or published data to draw as a reference?
4. **Scale.** True scale or magnified? Is the separation large enough to see at true scale?
5. **View.** 2D, 3D, or a cross-section of a 3D run? Is there a symmetry to mirror?
6. **Field.** What gets the color (interface damage is the default)? Fixed range?
7. **Slide slot.** Full slide (12.0 x 5.9 in) or half? How many seconds (default 7 to 10 s)?
8. **Extras.** Show the mesh? Need a still for the report? Need sketches of the real problem first?
9. **Budget.** Cores, hours of compute, deadline.

---

## 2. What the finished video looks like

One MP4 per case, 1920 x 944 px (style kit "full" slide box at 160 dpi), 15 fps, H.264,
`yuv420p`, last frame held 1.5 s. Plus `<name>_last.png` for slides and the report.

| Left half | Right half |
|---|---|
| ParaView picture of the deformed body | the response curve |
| plain colors per material, interface damage in viridis 0 to 1 | reference curves in gray dashed (closed form, LEFM, 1D model) |
| magnification label ("displacement x 500") when not true scale | the simulated curve drawn so far in blue, future path in light gray |
| colorbar "Interface damage, d" (0, 0.5, 1) | blue dot marking the current frame |
| layer legend (Particle, Coating, Matrix) when there are layers | readout text: current load or displacement, mean damage |

The three examples made with this guide (all in `Example_1_2/`):

| Video | Picture | Curve |
|---|---|---|
| `Example_1_MMB/Video/mmb2d_N100_video_v4.mp4` | 2D beam at true scale, lever drawn, damaged band as thick colored line | P vs end opening, with beam theory and LEFM |
| `Example_1_MMB/Video/mmb3d_N25_video_v3.mp4` | 3D, mirrored to full width, see-through upper arm, damage front on the interface | P vs end opening |
| `Example_2_Coated_Particle/Video/particle_v4_video_v3.mp4` | head-on quarter cross-section at x 500, mesh edges, white gap opening | F vs U, with bonded and debonded Lamé lines and a 1D model |

---

## 3. Rules that made them work

**Separation must be visible to a person in the back row.**
- Use true scale when the opening is already a few percent of the part size (MMB arms open 7 mm).
- Otherwise magnify and say so on the frame. Pick the factor so the final gap is about 10 to 15 % of
  the part size (particle: gap 3.2e-4 mm, x 500 gives 0.16 mm on a 1.2 mm radius).

**Show the gap against white, not against more material.**
- In a 3D view from above, an opened spherical gap shows the gray cavity wall, and nobody sees it.
- Use a 2D model, or `Slice` the 3D result on a symmetry plane and look at it head-on. Nothing is
  behind a slice, so the gap is white.
- For a 3D planar crack, make the upper part see-through (opacity 0.35 to 0.45) and color the
  damage on the interface below it. Mirror with `Reflect` to show the full width.

**Colors match the sketches.**
- One plain color per material, the same as in the sketches the slides open with (here particle gray
  0.70, coating light blue (0.80, 0.90, 0.98), matrix light gray 0.88).
- Only the interface damage is colored, viridis, fixed range 0 to 1, threshold d > 1e-3.
- Flat lighting for 2D pictures (Ambient 1, Diffuse 0). Thin dark outlines per block.
- Faint element edges (gray 0.62) for a math audience, so the mesh is visible.

**The curve proves the simulation is right.**
- Always draw at least one independent reference (closed form, LEFM, 1D model) in the kit's
  reference style. The audience sees the blue curve land on it.

**Even pace.**
- Pick frames evenly along the response curve (arc length of (U/Umax, F/Fmax)), not every n-th time
  step. Runs with small steps in one window would otherwise spend the whole video there.
  Script: `select_particle_steps_v1.py`. About 100 to 150 frames.
- Match each picture to its CSV row by time (`tile_times.csv`), never by index.

**Story order on the slides:** real-life sketch, then simulation sketch (geometry, loads, Γ_c,
data), then the video. Sketches are TikZ standalone panels, see `Example_1_2/Sketches/`.

---

## 4. Pipeline

```
MOOSE run ──► CSV (every step) + Exodus (every n-th step)
    │
    ├─► pvbatch frames script  ──► tiles/tile_0000.png ... + tile_times.csv
    │       (ParaView 6.1, /home/hasan/.local/bin/pvbatch)
    │
    └─► python video script (conda env meshtools, style kit slide mode)
            ──► frames/frame_0000.png ... ──► ffmpeg ──► <name>.mp4 + <name>_last.png
```

**MOOSE input needs, for the curve:**
- reaction load: `save_in` reaction variables and a `NodalSum` on the loaded node set;
- openings: `PointValue` of the displacement on both crack faces, difference in a
  `ParsedPostprocessor`;
- damage: a CONSTANT MONOMIAL AuxVariable filled by `MaterialRealAux` (property `damage`,
  `boundary` = the cohesive side set); `SideAverageValue` on that side set for mean damage,
  `ElementExtremeValue` for max. The same variable colors the interface in ParaView;
- `csv = true` every step; Exodus every 2 to 10 steps (`time_step_interval`). A 16k-hex model written
  every step gave a 2.8 GB Exodus file.

**Template scripts** (copy, then change names, camera, colors):

| Step | 2D | 3D planar crack | 3D cross-section |
|---|---|---|---|
| frame selection | | | `Example_2_Coated_Particle/Video/select_particle_steps_v1.py` |
| tiles (pvbatch) | `Example_1_MMB/Video/make_mmb2d_frames_v6.py` | `Example_1_MMB/Video/make_mmb3d_frames_v4.py` | `Example_2_Coated_Particle/Video/make_particle_frames_v4.py` |
| video (python) | `Example_1_MMB/Video/make_mmb2d_video_v4.py` | same as 2D | `Example_2_Coated_Particle/Video/make_particle_video_v3.py` |

Each script header states purpose, run command, inputs, outputs and changes from the previous version.

**Typical commands:**
```
pvbatch make_particle_frames_v4.py run_out.e tiles 500 frame_times.txt
conda activate meshtools
python make_particle_video_v3.py tiles run_out.csv ref_1d.csv 500 particle_video_v1
```

---

## 5. Pitfalls already paid for

**ParaView 6.1 (pvbatch)**
- `ExodusIIReader` applies displacements by default. Set `r.ApplyDisplacements = 0` before your own
  `WarpByVector`, or everything moves twice.
- `ColorBy(d, None)` fails; set `d.ColorArrayName = ["POINTS", ""]` for a plain color.
- The Viridis preset is named `"Viridis"`.
- The first `Render()` resets the camera; set the camera after it.
- `Slice` triangulates by default; set `Triangulatetheslice = 0` to keep quads.
- A thin damaged band is invisible as a surface in 2D; draw damaged cells as wireframe with
  `LineWidth = 6`, or as a separate thresholded layer.
- Coplanar surfaces flicker (z-fighting); draw the undamaged part as a separate threshold.
- Warnings like "Could not determine array range" are harmless.

**matplotlib and ffmpeg**
- The style kit sets `savefig.bbox = "tight"`, which changes the frame size from frame to frame. Set
  `rcParams["savefig.bbox"] = "standard"` and `figure.constrained_layout.use = False` for videos.
- libx264 needs even width and height: `-vf pad=ceil(iw/2)*2:ceil(ih/2)*2`.
- Hold the last frame: add `,tpad=stop_mode=clone:stop_duration=1.5` to the filter.
- Keep labels inside the figure: a horizontal colorbar at the bottom lost its label; vertical works.

**Simulation side (affects the curve, not just the picture)**
- An uncapped adaptive time step jumped over crack initiation and overshot the peak by 6 to 12 %.
  Cap `dtmax` through the softening part and check the peak does not move.
- Check the curve against the reference before making the video. A wrong curve in a nice video is
  worse than no video.

---

## 6. Folder habits (style kit rules applied)

- `_Trials/` for every attempt; a clean final folder per example with `INDEX.md`, holding only
  current inputs, meshes, run scripts, results CSV, analysis figures and videos.
- Every script is versioned (`_v1`, `_v2`, ...); a change makes a new version; superseded files go to
  `Old_Versions/`. Nothing is deleted.
- For every MOOSE input, a mesh-only Exodus (`moose -i x.i --mesh-only x_mesh.e`) so Hasan can check
  blocks, side sets and node sets in ParaView before running.
- Large Exodus results stay in `_Trials/`; final folders keep CSVs, videos and last-frame PNGs.
- Long runs go in the background; report progress with numbers (steps done, time per step, hours left).

---

## 7. Playing the videos in the talk (PowerPoint)

- Insert with **Insert, Video, This Device** (embedded, so the deck works on any computer).
- Select the video, **Playback** tab: **Start = Automatically**, tick **Loop until Stopped**; leave
  Play Full Screen and Hide While Not Playing off.
- The video then starts when the slide appears and repeats until the next slide, in slide show and
  Presenter View, however long Hasan talks. A click goes to the next slide; Alt+P (Windows)
  pauses and resumes.
- Every video holds its last frame 1.5 s (`tpad`), so each loop rests on the final state before
  restarting.
- Test once in Presenter View on the presenting computer.
