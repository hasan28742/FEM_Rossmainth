# INDEX: Example_1_2

Final project examples: Paulino's MMB test (Example 1) and coated particle debonding (Example 2),
solved in MOOSE with Camanho's bilinear mixed-mode cohesive law. Last updated: 2026-12-09.

## Where things are

| Folder or file | What it is | Status |
|---|---|---|
| `Plan_Overview.md`, `Plan_Example_1_MMB.md`, `Plan_Example_2_Coated_Particle.md` | plan v1 (goal, Paulino's data, method, decisions) | done; decisions taken: lever loading, half-width hex 3D, gmsh meshes, Paulino load case first |
| `Sketches/` | slide sketches (TikZ): big-picture opening slide, then problem statement, real problem and simulation for each example; `Sketches_v10.pdf` | **done**, see `Sketches/INDEX.md` |
| `Simulation_Video_Guide_v2.md` | how the videos were made and how you want them; hand it to an agent in a new project | **done** |
| `Example_1_MMB/` | clean final files for Example 1 (inputs to rerun, results, analysis, video) | **done** (2D and 3D), see `Example_1_MMB/INDEX.md` |
| `Example_2_Coated_Particle/` | clean final files for Example 2 (inputs to rerun, results, videos) | **done**, see `Example_2_Coated_Particle/INDEX.md` |
| `_Trials/` | all trial and error, with `Trials_Log.md` (every version and why it changed) | working area |
| `Paulino_Reference/` | Hasan's Paulino downloads, unpacked, read-only | reference |
| `*.zip` | Hasan's original downloads (three are byte-identical "(1)" duplicates) | untouched |

## Environments

MOOSE: `conda activate moose` (executable `moose`). Meshing: `conda activate meshtools` (gmsh 4.15.2,
meshio 5.3.5, netCDF4). ParaView 6.1.1 `pvbatch`, ffmpeg. Every `.i` has a `<name>_mesh.e` beside it
(mesh only: blocks, side sets, node sets) for checking in ParaView before running.
