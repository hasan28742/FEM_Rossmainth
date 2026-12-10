#!/bin/bash
# make_sketches_v10.sh
# Purpose : build the slide sketches (TikZ, standalone) into PDF (vector) and PNG (300 dpi), and
#           collect the CURRENT version of each panel, in slide order, into Sketches_v10.pdf.
# Run     : ./make_sketches_v10.sh
# Outputs : <name>.pdf, <name>.png (half panels 5.85 x 5.3 in; big_picture 12.0 x 5.9 in), Sketches_v10.pdf;
#           LaTeX logs in Build_Logs/.
# Changes : v10 uses big_picture_v6 (bold red Example tags).
#           v9 uses big_picture_v6 (Example 3 and Example 4 tags).
#           v8 uses big_picture_v6 (wind-blade zoom lines, single-hole fatigue panel).
#           v7 uses big_picture_v6 (4 x 2 grid, adds wind turbine blades and metal fatigue).
#           v6 uses big_picture_v6 (zoom line, rig, well fixes).
#           v5 adds the full-slide big-picture panel (big_picture_v1, 12.0 x 5.9 in) first.
#           v4 adds the problem-statement panels (ex1_problem, ex2_problem).
#           v3 writes LaTeX logs to Build_Logs/ (folder stays clean); v2 booklet holds only the
#           current panels.
CURRENT="big_picture_v6 ex1_problem_v2 ex1_real_v2 ex1_sim_v1 ex2_problem_v3 ex2_real_v2 ex2_sim_v2"
mkdir -p Build_Logs
for n in $CURRENT; do
  if [ ! -f "$n.pdf" ] || [ "$n.tex" -nt "$n.pdf" ] || [ sketch_preamble_v1.tex -nt "$n.pdf" ]; then
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=Build_Logs "$n.tex" > "Build_Logs/$n.build.log" 2>&1 \
      || { echo "$n: LaTeX FAILED (Build_Logs/$n.log)"; continue; }
    mv "Build_Logs/$n.pdf" .
    pdftoppm -r 300 -png -singlefile "$n.pdf" "$n"
    rm -f "Build_Logs/$n.aux"
  fi
  echo "$n: $(pdfinfo $n.pdf | grep 'Page size' | sed 's/  */ /g')"
done
pdfunite $(for n in $CURRENT; do echo $n.pdf; done) Sketches_v10.pdf && echo "Sketches_v10.pdf: $(pdfinfo Sketches_v10.pdf | grep Pages)"
