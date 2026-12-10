# Example 4: a natural fracture in shale under triaxial loading

FEM for a subsurface problem, taken from Hasan's M.S. thesis (Mollah 2026, Ch. 3 and 4):
a Mowry Shale block with an inclined natural fracture, two-step triaxial loading,
Camanho bilinear law plus contact and Coulomb friction on the fracture.

Status (2026-12-09): problem statement and slide sketches done, waiting for Hasan's
feedback. No `.i` file yet.

## Current files

| What | File |
|---|---|
| Problem statement PDF (current) | `Problem_Statement/subsurface_problem_v2.pdf` (10 slide-sized pages) |
| Its source | `Problem_Statement/subsurface_problem_v2.tex` |
| Input data | `Problem_Statement/inputs_v2.csv` |
| Table script (current) | `Problem_Statement/make_tables_v2.py` (writes `table_inputs_v2.tex`, `table_derived_v2.tex`) |
| Bibliography | `Problem_Statement/references.bib` |
| LaTeX style | `Problem_Statement/Preamble.tex` (copy of Academic_Style_Kit, unchanged) |

## Slide figures (PDF + 300 dpi PNG, insert at 100%)

| Figure | Files | Slide box |
|---|---|---|
| 1. Reservoir, core, triaxial test | `Figures/fig_field_to_lab_v3.{tex,pdf,png}` | full, 12.0 x 5.9 in |
| 2. 2D model, doubled nodes on the fracture, theta sweep | `Figures/fig_model_sketch_v4.{tex,pdf,png}` | full |
| 3. Two-step loading and load history | `Figures/fig_loading_steps_v2.{tex,pdf,png}` | full |
| 4. Camanho law; shear strength under compression | `Figures/fig_interface_law_v2.{tex,pdf,png}` | full |
| 5. Jaeger U-curve (target for the FE sweep) | `Figures/make_jaeger_u_curve_v2.py` makes `jaeger_u_curve_v2.{pdf,png}` | left, 7.2 x 5.9 in |

Tools: TikZ for the sketches, matplotlib with `Core/academic_style.py` for the curve
(the kit defaults; Hasan has not yet confirmed the tool choice).

Older versions kept per the style kit: `fig_field_to_lab_v1..v2` (v1 misplaced the test
block: `\x0` is not a valid TeX name), `fig_model_sketch_v1..v3`, `fig_loading_steps_v1`,
`fig_interface_law_v1`, `jaeger_u_curve_v1`, `make_tables_v1.py` with `inputs_v1.csv`
and `table_*_v1.tex` (v1 split the block-height row at its commas),
`subsurface_problem_v1` (Table 1 ran into Table 2). LaTeX build files sit next to
each PDF.

## Sources behind the numbers

- Geometry (W = 100 mm; H = 100, 100, 150, 200, 500 mm for theta = 15 to 75 deg), loading
  protocol, interface parameters (K, sigma_s, G_c, eta, nu_CZM, mu, contact and friction
  penalties): thesis Ch. 4, same values as `../mowry-cdm-czm` manuscript Table "CZM interface
  and friction parameters" and `inputs/sweep/mesh/README.md`.
- E = 10 GPa, nu = 0.24: thesis Ch. 3, SER-B-TC1 calibration.
- P_c = 23.4 MPa: Dabbaghi et al. (2024), SER-B-TC1 test.
- Jaeger criterion with friction: thesis Ch. 4 (Jaeger and Cook 1979).
- MOOSE sqrt(2) bug on a closed interface: GitHub issue idaholab/moose#33901, closed
  2026-10-14; Hasan's conda MOOSE predates the fix.

## Open decisions for Hasan

1. Mechanical only (thesis case E1), or add undrained pore pressure (case E2)?
2. 2D plane strain (proposed: fast, clear video) or the thesis 3D cube?
3. Interface strengths: 5 and 25 MPa (50 MPa is the brittle limit, delta^f < delta^0).
4. MOOSE build: one with the #33901 fix, or keep the old build and enter G_IIc/sqrt(2).

## Run 01: 2D, theta = 45 deg, sigma_s = 5 MPa (2026-12-09)

Folder `Trial/Run_01_2D_Theta45_S5/`: `step1_confinement_v2.i`, `step2_deviatoric_v1.i`,
`run_v1.sh` (runs both; 11 min serial). Thesis E1 interface settings unchanged; no u_x
push on the top edge. `step1_confinement_v1.i` is superseded (nl_abs_tol 1e-6 skipped
the solves of load steps 2 to 9).

| Check | Expected | Run 01 |
|---|---|---|
| Elastic slope E/(1-nu^2) | 10.6 GPa | 10.4 GPa |
| Damage onset, 2 sigma_s | 10 MPa | 11.0 MPa |
| Peak (Jaeger, cohesion + friction) | 20 MPa | 49.9 MPa |
| Residual sliding (friction only) | 8.3 MPa | 0.2 MPa |

Causes, read from the output: (1) viscosity 0.05 s against a 1 s load step: damage lags
the rate-independent value (d = 0.31 vs 0.65 at 1.4 um slip), so the peak overshoots;
(2) friction penalty 1e7 Pa/m: at 3.1 mm slip the friction traction is 0.03 MPa,
far below mu sigma_n = 3.5 MPa, so friction never engages.

## Run 02: thesis deck T45S05 copied, bulk elastic (2026-12-09)

Folder `Trial/Run_02_Thesis_T45S05_Elastic/`: `Thesis_Original/` (thesis files,
unchanged), `mesh/` (thesis 45 deg meshes), `step*_v1.i` (CDM -> elastic, mesh paths,
file names), `step*_v2.i` (v1 + pore pressure removed). Both stop at t = 0 with the AD
derivative-container error: 3D mortar needs MOOSE configured with
`--with-derivative-size=200` (mowry-cdm-czm/environment.md). Every MOOSE build on this
machine has 64 (conda `moose`, its package cache, ~/Lip_CDM_Hasan/moose); the unchanged
thesis E1 deck fails the same way. 2D mortar fits in 64 (Run 01 ran).

## Run 03: thesis case T45S05, exact (2026-12-09)  <- the result used in the talk

Folder `Trial/Run_03_Thesis_T45S05_Exact/` (thesis layout: `theta45/ss5/`, `mesh/`).
`step1_confinement.i`, `step2_deviatoric.i` are byte-identical thesis copies; the run
uses `step*_v2.i` = the same files plus `minimum_projection_angle = 0.0` on the six
tangential mortar constraints (MOOSE 2026-08 requires one value per mortar pair; the
thesis sets 0.0 on all other objects). Simo-Ju CDM bulk, undrained Biot, Camanho CZM +
contact + friction: all as in the thesis. `run_v3.sh` runs both steps (6 MPI ranks,
14 min). (`run_v1.sh`, `run_v2.sh`: stopped before MOOSE, see their headers.)

Executable: `/home/hasan/projects/first_sm_ad200/first_sm-opt` = thesis app
(`mowry-cdm-czm/app`, unchanged) built against `/home/hasan/projects/moose_ad200`
(local clone of MOOSE 7332c81e2b, `--with-derivative-size=200`, conda env `moose-build`;
16 min build).

Reproduction check against `mowry-cdm-czm/data/sweep_study/theta45/ss5/step2_deviatoric.csv`:
peak sigma_1 - sigma_3 = 53.26 MPa at t = 0.36 in both; largest difference over all 100
steps 0.19 MPa; interface damage identical. The center pore pressure differs after
debonding (point probe on the sliding fracture).

## Video (current)

`Video/t45s05_slip_v2.mp4`: 1920 x 944 px (slide box "full", 12.0 x 5.9 in), 10 s,
101 frames. Left: mid-plane cut, displacements x10, rock colored by von Mises stress,
fracture colored by cohesive damage d. Right: sigma_1 - sigma_3 vs axial strain, this run
and the published thesis curve (they coincide), marker at the current time.
Made by `Video/render_frames_v5.py` (pvbatch) and `Video/compose_video_v2.py`; frames in
`Video/Local_Only/` (git-ignore). Older versions kept: `render_frames_v1..v4`,
`compose_video_v1` / `t45s05_slip_v1.mp4` (thesis curve hidden under this run).

Heavy files: the Exodus outputs in `Trial/` (Run_01 86 MB, Run_03 31 MB) and
`Video/Local_Only/` should stay out of git.

## Planned next (after approval)

`Trial/` for trial-and-error runs (every input and script versioned), then `Final/`
with the clean input, outputs, and animation.
