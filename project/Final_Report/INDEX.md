# INDEX: Final_Report (MATH 6660 write-up, due 2026-12-16 noon, at most 5 pages)

Standalone folder: everything needed to rebuild the PDF is here (copies, no links to other
folders). Last updated: 2026-12-09.

## Submit this

`report_v11.pdf`: 5 pages, Times 12 pt (newtx / TeX Gyre Termes), 1 in margins, US Letter.
Title: *Cohesive Zone Modeling of Interface Fracture*.

## Rebuild

```bash
./build_report_v11.sh      # pdflatex, bibtex, pdflatex, pdflatex; logs and page PNGs in Build_Logs/
```

Checked 2026-12-09: builds in an empty folder from only the files below, 0 warnings, 0 undefined
references, every page rendered and inspected.

## Files

| File | What it is |
|---|---|
| `report_v11.tex` | the report source (notation macros as in `../Math_Slides/strong_to_weak_v7.tex`) |
| `Preamble.tex` | copy of `Academic_Style_Kit/Templates/LaTeX/Preamble.tex`, unchanged |
| `references_v2.bib` | 15 entries, 11 cited; Camanho, Turon, MOOSE, thesis, Jaeger and Cook, Kahraman from the Example 3 and 4 bib files; Park and Paulino, Alfano and Sacco, Catalanotti et al. checked on Crossref (Benzeggagh and Kenane also checked; the text names B-K without citing it) |
| `build_report_v11.sh` | build script |
| `Figures/ex1_sim_v1.pdf` | Fig. 2a, MMB model (copy of `../Example_1_2/Sketches/ex1_sim_v1.pdf`) |
| `Figures/mmb_overlay_v2.pdf` | Fig. 2b, P-delta for four strengths (copy of `../Example_1_2/Example_1_MMB/Analysis/`) |
| `Figures/tbc_animation_v4_last_frame.{png,pdf}` | Fig. 2c, coating at 25 C (PNG from `../Example_3/Final/`) |
| `Figures/particle_v4_video_v3_last.{png,pdf}` | Fig. 3a, coated particle (PNG from `../Example_1_2/Example_2_Coated_Particle/Video/`) |
| `Figures/t45s05_slip_v2_last.{png,pdf}` | Fig. 3b, shale fracture (copy of `../Example_4/Video/Ex_4_A_natural_fracture_shale_under_triaxial_loading.png` = last frame of `t45s05_slip_v2.mp4`) |
| `Figures/make_frame_pdfs_v1.sh` | wraps the three PNG frames in PDFs (pdflatex, lossless) |
| `Tables/examples_v3.csv` → `make_table_examples_v3.py` → `table_examples_v3.tex` | Table 1 (interface data, mesh, check) |
| `Old_Versions/` | drafts v1 to v10 (v1 ran to 11 pages; each later version cut toward 5), their build scripts, the first bib file, unused figure copies, table v1 and v2 |

Figure 1 (bilinear law and interface element) is TikZ inside `report_v11.tex`.

## Content in one line per section

1. Introduction: CZM idea, Camanho et al. (2003), MOOSE.
2. Law: jump, traction, onset (quadratic criterion, delta_m^0 derived), B-K and delta_m^f from the
   triangle area, damage d derived from the softening line, viscous lag (backward Euler).
3. FE formulation: strong form with the interface condition, weak form derived block by block
   (broken H1 space, interface term), interface element N^c, residual and Newton tangent, penalty
   rule, softening slope < 0 breaks the ellipticity bound of Lecture 13.
4. Simulations: Table 1; Examples 1 to 4 with one check and one FE lesson each.
5. Compression: sqrt(2) closed branch (Camanho and Davila 2002 eq. 40, MOOSE issue 33901), no
   pressure dependence, friction added rather than shared (Alfano and Sacco 2006); future work.
6. Conclusion.

## Decisions taken while fitting 5 pages (Hasan may want to revisit)

- Example 3 shows only its result frame (Fig. 2c); its problem sketch was dropped for space.
- The Jaeger slip estimate for Example 4 (20 MPa against the 53 MPa peak) and its causes
  (viscous lag, soft friction penalty; see `../Example_4/INDEX.md`, Run 01) are not in the report:
  they need more explanation than the page limit allows. Future work (iii) points to the Jaeger test.
- Example 3 data sources Kyaw et al. (2016) and Krishnasamy et al. (2019) and the Dabbaghi et al.
  (2024) confining-pressure source are not cited (still in the bib file).
