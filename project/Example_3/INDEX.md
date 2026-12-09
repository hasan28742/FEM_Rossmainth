# Example 3: thermal-shock debonding of a turbine-blade coating

Status (2026-12-09): done. One slide = problem sketch (left half) + animation (right half).

## For the slide (current)

| What | File |
|---|---|
| Problem sketch: blade, hot spot, FE geometry, BCs, data (5.85 x 5.3 in, insert at 100%) | `Problem_Statement/problem_sketch_v4.png` (+ `.pdf`, `.tex`) |
| Animation (fits the 5.85 x 5.3 in half box) | `Final/tbc_animation_v4.mp4` |
| Static fallback (last frame) | `Final/tbc_animation_v4_last_frame.png` |
| How to rebuild, model, result, caveats | `Final/README.md` |

## Result in three lines

- Damage starts at the free edge at t = 38.6 s (surface 864 C) and reaches
  d > 0.5 over the last 0.20 mm by 25 C (shear-driven, interface pressed closed).
- Top coat ends at -423 MPa, relaxed near the free edge; edge slides 0.62 um.
- Test (Kahraman & Taymaz 2012): 1 mm edge crack after 1500 cycles; one cycle
  with Camanho's law (no fatigue) gives the onset zone.

## Folders

| Folder | Contents |
|---|---|
| `Problem_Statement/` | slide sketch v1 to v4 (v4 current); background notes `tbc_problem_v4.pdf` (PDEs, weak form, full tables; not for slides); CSV data and table script; `references.bib` |
| `Trial/` | every trial input, run, and animation version (below) |
| `Final/` | clean copy: `tbc_v4.i`, scripts, MP4, `Results/` (55 MB, keep out of git), `Frames/` |

## Trial history (`Trial/`)

| Version | Change | Outcome |
|---|---|---|
| `tbc_v1.i` | first model, 3990 elements | 6 Newton its per step, tiny dt: too slow |
| `tbc_v2.i` | temperature coupled into the mechanics Jacobian | 42 s run; no damage (onset index 0.08 with N = 380, S = 1520 MPa) |
| `tbc_v3.i` | aged interface N = S = 196.5 MPa (Kyaw et al. 2016), finer edge mesh (5880 el.) | edge damage from 40 s, d > 0.5 over 0.16 mm |
| `tbc_v4.i` | G_IIc input / sqrt(2) to cancel the closed-branch sqrt(2) of this MOOSE build (issue #33901) | final: onset 38.6 s, d > 0.5 over 0.20 mm |
| `make_animation_v1..v3.py` | layout tests (v1 window empty, v2 coat drawn by its own shrinkage) | v3 correct; v4 in `Final/` adds folders and 300 dpi |

## Sources behind the numbers

- Test, thickness, alpha, k, rho, c, cooling rate: Kahraman and Taymaz (2012),
  https://www.wcc.ep.liu.se/index.php/PSE/article/download/485/399
- E, nu, G_Ic = 60, G_IIc = 240 J/m^2, stress-free dwell assumption:
  Krishnasamy et al. (2019), https://openaccess.city.ac.uk/id/eprint/22766/
- Aged interface strength 196.5 MPa: Kyaw et al. (2016),
  https://shura.shu.ac.uk/14264/
- Penalty stiffness rule: Turon et al. (2007). Law: Camanho et al. (2003); Camanho and Davila (2002).
- Assumed: interface conductances h0, h_gap (their effect is below 1 C here).

Note: the background notes PDF and `interface_v1.csv` still list the original
strong interface (N = 380, S = 1520 MPa); the slide sketches v3, v4 and the final run
use the aged value.

Note (2026-12-09): sketch v4 draws the bottom edge clamped (no rigid-body motion),
by choice, without a rerun. The run `Final/tbc_v4.i` holds the bottom only by a
corner pin (u_y = 0) plus the left symmetry rollers (u_x = 0); the bottom face is
free to shrink and bend. Sketch v3 shows the BCs exactly as run.
