#!/bin/bash
# build_report_v11.sh
# Purpose : build report_v11.pdf (pdflatex, bibtex, pdflatex, pdflatex) and its page PNGs.
# Tool    : pdflatex, bibtex, pdftoppm. latexmk is unusable on this machine (system Perl
#           lacks File::Copy), so the passes are called directly.
# Inputs  : report_v11.tex, Preamble.tex, references_v2.bib, Figures/, Tables/
# Outputs : report_v11.pdf here; .aux/.log/.bbl/.blg in Build_Logs/; page PNGs in Build_Logs/
# Changes : v11 builds report_v11 (v10 built report_v10; v2 added the error print).
set -euo pipefail
cd "$(dirname "$0")"
NAME=report_v11
mkdir -p Build_Logs
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=Build_Logs $NAME.tex > /dev/null || { grep -m1 -A6 "^!" Build_Logs/$NAME.log; exit 1; }
(cd Build_Logs && BIBINPUTS=.. bibtex $NAME > /dev/null)
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=Build_Logs $NAME.tex > /dev/null || { grep -m1 -A6 "^!" Build_Logs/$NAME.log; exit 1; }
pdflatex -interaction=nonstopmode -halt-on-error -output-directory=Build_Logs $NAME.tex > /dev/null || { grep -m1 -A6 "^!" Build_Logs/$NAME.log; exit 1; }
mv Build_Logs/$NAME.pdf .
pdftoppm -r 60 -png $NAME.pdf Build_Logs/${NAME}_page
echo "$NAME.pdf: $(pdfinfo $NAME.pdf | awk '/^Pages/{print $2}') pages"
grep -E "Warning|Overfull|Underfull|undefined" Build_Logs/$NAME.log | grep -v -E "Font shape|microtype" || true
