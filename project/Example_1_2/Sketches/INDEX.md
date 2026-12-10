# Sketches (Example_1_2/Sketches)

Slide sketches for the talk. The big-picture slide fills the "full" slide figure area (12.0 x 5.9 in);
every other panel is made at the slide "half" figure size (5.85 x 5.3 in), so the PNG
(300 dpi) or PDF inserts at 100%. Two side by side fill one "Two Figures" slide: real problem on the
left, simulation on the right. TikZ, Times (newtx), style-kit palette, text 16 pt or larger.

| Current file | Content |
|---|---|
| `Sketches_v10.pdf` | all seven current panels, in slide order (big picture first) |
| `big_picture_v6.pdf/.png` | opening slide, full width, 4 x 2 grid: eight uses of computational fracture mechanics (aircraft composites [Example 1], nuclear fuel particles [Example 2], turbine blade coatings [Example 3], wind turbine blades; electronic packages, concrete structures, metal structures (fatigue), subsurface rock [Example 4]); the crack is orange in every panel; Example tags in bold red |
| `ex1_problem_v2.pdf/.png` | Example 1, problem statement: Given (material, pre-crack, lever load, Camanho data), Find (u and d from the weak form; P vs delta), Output (curves vs beam theory and LEFM; videos) |
| `ex1_real_v2.pdf/.png` | Example 1, real problem: delamination of a composite laminate; zoom on opening (Mode I) and sliding (Mode II) |
| `ex1_sim_v1.pdf/.png` | Example 1, simulation: MMB specimen with lever, Omega_1, Omega_2, Gamma_c, a_0, L, c, h, delta, data |
| `ex2_problem_v3.pdf/.png` | Example 2, problem statement: Given (radii, moduli, outer pull, Camanho data), Find (u and d from the weak form; F vs U), Output (F-U vs Lame and 1D; video) |
| `ex2_real_v2.pdf/.png` | Example 2, real problem: coated particles in a matrix pulled on all sides; zoom on debonding |
| `ex2_sim_v2.pdf/.png` | Example 2, simulation: quarter section of the 3D octant, Gamma_c at r = 1.2 mm, symmetry, u_r = U(t), 3D icon |

Slide order per example: problem statement, real problem, simulation. Build: `./make_sketches_v10.sh` (LaTeX logs go to `Build_Logs/`). Shared settings:
`sketch_preamble_v1.tex`. Superseded versions are kept in `Old_Versions/` (nothing deleted).
