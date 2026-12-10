# INDEX: Example_1_MMB (mixed-mode bending, Camanho law in MOOSE)

Clean, current files only. Superseded files are in `Old_Versions/`; all trial history is in
`../_Trials/` (see `../_Trials/Trials_Log.md`). Last updated: 2026-12-09.

| Folder | File | What it is |
|---|---|---|
| `MMB_2D/` | `make_mmb2d_mesh_v1.py` → `mmb2d_mesh_v1.msh` | gmsh mesh: 24,720 QUAD4, dx = 0.1 mm, pre-crack faces separate; 683 bonded interface edges (as Paulino) |
| | `mmb2d_v5.i` | MOOSE input: plane stress (as plane strain with E*, nu*), Camanho law on the bonded interface, stiff lever 15 mm above, displacement control, time step capped (dtmax = 0.02); strength variable `N` |
| | `mmb2d_v5_mesh.e` | mesh only (blocks, side sets, node sets) for ParaView |
| | `run_mmb2d_v5_all_v1.sh` | N = 100, 50, 25, 10 MPa in parallel, serial MOOSE each (about 30 min) |
| `MMB_3D/` | `make_mmb3d_mesh_v3.py` → `mmb3d_mesh_v3.msh` | gmsh mesh: 29,664 HEX8, half width, x split at 51, 68.3, 102 |
| | `mmb3d_v5.i` | 3D input: half width + symmetry plane, 3D lever with line ties, cohesive law on the bonded part (`czm_bonded`), N = S = 25 MPa, dtmax = 0.04 |
| | `mmb3d_v5_mesh.e`, `run_mmb3d_v5_v1.sh` | mesh only; run script (8 MPI ranks, about 33 min) |
| `Results/` | `mmb2d_v5_N<N>.csv`, `mmb3d_v5_out.csv` | P (N, full width), delta (end opening, mm), lever and support checks |
| `Analysis/` | `make_mmb_lefm_v1.py` → `mmb_lefm_v1.csv` | beam theory and LEFM (a < L, a > L) reference curves |
| | `make_mmb_overlay_v2.py` → `mmb_overlay_v2.pdf/.png` | P-delta, four strengths vs beam theory and LEFM (slide "half" size) |
| `Video/` | `mmb2d_N100_video_v4.mp4` | 2D, 100 MPa: lever, true-scale peeling, damage front, P-delta marker (1920 x 944, 10.7 s, last frame held 1.5 s for looping) |
| | `mmb3d_N25_video_v3.mp4` | 3D, 25 MPa, mirrored to full width: damage front across the width (1920 x 944, 8.3 s, last frame held 1.5 s for looping) |
| | `make_mmb2d_frames_v6.py`, `make_mmb3d_frames_v4.py`, `make_mmb2d_video_v4.py` | ParaView tiles (2D, 3D) and video assembly |

Rerun: `cd MMB_2D && ./run_mmb2d_v5_all_v1.sh`; `cd MMB_3D && ./run_mmb3d_v5_v1.sh`. Exodus results
(hundreds of MB) stay in `../_Trials/Ex1_MMB_2D/` and `../_Trials/Ex1_MMB_3D/`.

## Key results

| N = S (MPa) | 2D peak P (N) | at delta (mm) |
|---|---|---|
| 100 | 126.8 | 2.45 |
| 50 | 124.2 | 2.53 |
| 25 | 120.1 | 2.66 |
| 10 | 111.1 | 2.87 |

- After the peak all curves follow LEFM (88.8 N at delta = 5.0 mm, LEFM 87.7 N) and rise once the crack
  passes the mid load (a > L), as in Paulino's figure (his 100 MPa peak is about 125 N).
- 3D (25 MPa): peak 122.4 N at delta = 2.59 mm, 2 % above 2D plane stress (a 25.4 mm wide plate).
- Time step matters: an uncapped adaptive step jumped across crack initiation and overshot the 100 MPa
  peak (134.6 N; 142.6 N on a finer mesh). Capping the step removed it. Mesh refinement alone did not.
