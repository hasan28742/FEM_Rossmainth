# INDEX: Example_2_Coated_Particle (coated particle debonding, Camanho law in MOOSE)

Clean, current files only. Superseded files are in `Old_Versions/`; all trial history is in
`../_Trials/Ex2_Particle/` (see `../_Trials/Trials_Log.md`). Last updated: 2026-12-09.

| Folder | File | What it is |
|---|---|---|
| `Particle_3D/` | `make_particle_mesh_v1.py` → `particle_mesh_v1.msh` | gmsh cubed-sphere octant: 16,384 HEX8, particle r < 1, coating 1 to 1.2, matrix 1.2 to 1.3572 mm; 768 interface faces |
| | `particle_v4.i` | MOOSE input: octant with symmetry planes, outer u_r = U(t), Camanho law on the coating-matrix interface (K = 2e7, N = S = 10 MPa, G_c = 5e-4 N/mm), lagged jump, small steps only while debonding |
| | `particle_v4_mesh.e`, `run_particle_v4_v1.sh` | mesh only (blocks, side sets) for ParaView; run script (8 MPI ranks, about 2 h) |
| `Particle_1D/` | `particle_1d_v4.i`, `particle_1d_v4_mesh.e`, `run_particle_1d_v4_v1.sh` | 1D spherical (RSPHERICAL) check of the same problem, same solver settings (about 1 min) |
| `Particle_3D_Paulino_Mesh/` | `make_particle_mesh_from_inp_v2.py` → `particle_mesh_paulino_v2.msh` | Paulino's own mesh from his .inp (meshio): 120,420 HEX8, 3,230 interface faces as in his model |
| | `particle_paulino_v2.i`, `particle_paulino_v2_mesh.e`, `run_particle_paulino_v2_v1.sh` | same settings on his mesh. Not run to the end: about 46 s per step, about 17 h on 16 ranks; stopped at step 72 |
| `Results/` | `particle_v4_out.csv`, `particle_1d_v4_out.csv` | F (octant reaction; x 8 = full sphere), U, mean and max damage, mean opening and traction |
| `Video/` | `particle_v4_video_v3.mp4` | head-on quarter cross-section, displacement x 500, gap opens white; F-U with 1D and Lamé (1920 x 944, 9 s) |
| | `particle_v4_octant_video_v3.mp4` | same run, 3D octant seen from above (as Paulino's figure) |
| | `select_particle_steps_v1.py`, `make_particle_frames_v3.py` (octant), `make_particle_frames_v4.py` (cross-section), `make_particle_video_v3.py`, `make_particle_video_v4.py` | frame times, ParaView tiles, video assembly |

Rerun: `cd Particle_3D && ./run_particle_v4_v1.sh` (and `Particle_1D`). The 2.8 GB Exodus result stays in
`../_Trials/Ex2_Particle/`.

## Key results

| Check | MOOSE | Reference |
|---|---|---|
| Peak force, full sphere | 230.6 N (3D x 8) | 230.8 N (1D model) |
| Peak mean traction | 10.30 MPa | N = 10 MPa (lagged jump adds 3 %) |
| Bonded slope | follows Lamé | 4.18e6 N/mm (closed form) |
| Force at U = 0.3 µm, debonded | 169.4 N | 169.5 N (Lamé shell, free inner surface) |

- The whole interface reaches the strength at once (uniform radial pull), so it debonds in one event:
  damage from 0.01 to 0.99 between U = 0.054 and 0.067 µm.
- Newton cycles at that event with the plain law; the lagged jump plus small steps in the debond window fix it.
