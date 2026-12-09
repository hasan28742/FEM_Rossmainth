# Math_Slides: cohesive interface as a Poisson / Cauchy problem

Two slide images, each 12.0 x 5.9 in (full slide content area), 18 pt text.
Insert the PNGs at 100% (300 dpi).

| Slide | File (current) |
|---|---|
| 1. Poisson with an imperfect interface: strong form, integration by parts, weak form, limits | `interface_math_v4-1.png` |
| 2. Cauchy + Camanho law: strong, weak, Galerkin on the broken Q4 space, A dU = -R | `interface_math_v4-2.png` |

Source `interface_math_v4.tex` (+ `Preamble.tex`, copy of the style kit).
Build: `pdflatex interface_math_v4` then `pdftoppm -r 300 -png interface_math_v4.pdf interface_math_v4`.
Older versions v1 to v3 kept per the style kit (v1: equations ran off the page;
v2: (1-d)K label clashed with G_c; v3: last line wrapped).

## Derivation notes (document, not slides)

| File | What |
|---|---|
| `strong_to_weak_v6.pdf` | 17 pages, bullet style: two elastic blocks + cohesive interface (traction on top, A pinned, B roller). Where -div(sigma) = b comes from (body force vs traction), strong form, product rule + divergence theorem, top block and bottom block edge by edge, combined weak form, origin of the interface law (slice balance + Camanho 2001 eq. 10, K = E3/e_i from eq. 12), unit check, Poisson side by side. Sec. 11 (new in v4): hand calculation of the Poisson weak form (29) on two unit-square Q4 elements with one interface: 8 nodes (2 duplicated), 2x2 Gauss bulk, 2-point Gauss interface term to nodal values, colored 8x8 assembly, Dirichlet, solution 1 / 1.5 / 2.5, bonded 6-node limit. Sec. 4 (new in v5): what v, v+, v- are (Fig. 4, Table 2), and where v becomes v+ / v- (bullets after eqs. 15 and 19). 8 figures (TikZ), 10 tables. Equation numbers same as v4. |

Source `strong_to_weak_v6.tex` + `references.bib` (Camanho, Davila & Ambur 2001 = the PDF `../Caminho_Davial_2011.pdf`, which is NASA/TP-2001-211041; Camanho et al. 2003).
Build: `python3 make_q4_handcalc_v2.py; pdflatex strong_to_weak_v6; bibtex strong_to_weak_v6; pdflatex strong_to_weak_v6; pdflatex strong_to_weak_v6`.
Sec. 11 (v6) is in Hasan's FEM house style (~/Diff_Sim_Learning/warmup docs 01, 10, 11): Steps 1-13,
parent Q4, G, J, B = J^-1 G, 2x2 Gauss, interface element N^c, gather matrices L^e, K d = F.
Numbers: `make_q4_handcalc_v2.py` writes `q4_handcalc_v2.csv` and `q4_*_v2.tex`; it asserts every
matrix and the solution. v4/v5 Sec. 11 (lecture style, basis in x, y) used `make_q4_handcalc_v1.py`.
Normals: n-hat = outward unit normal of a block; n-hat_n, n-hat_t = unit normal (from
Omega- into Omega+) and unit tangent of the interface. v1 wrote nu and bold n;
v2 wrote n-hat and n-hat_c (both kept).
Tables there hold derivation steps, not data, so they are typed in the .tex.
