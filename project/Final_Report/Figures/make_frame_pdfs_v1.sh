#!/bin/bash
# make_frame_pdfs_v1.sh
# Purpose : wrap the last video frames (PNG) in single-page PDFs, so the report includes
#           every image as PDF. pdflatex embeds the PNG losslessly (Flate), at the PNG's
#           own pixel size; the report scales it with \includegraphics[width=...].
# Tool    : pdflatex (standalone class), run in a temporary folder.
# Inputs  : particle_v4_video_v3_last.png   (Example 2, copied from
#             ../../Example_1_2/Example_2_Coated_Particle/Video/)
#           tbc_animation_v4_last_frame.png (Example 3, copied from ../../Example_3/Final/)
#           t45s05_slip_v2_last.png         (Example 4, copy of
#             ../../Example_4/Video/Ex_4_A_natural_fracture_shale_under_triaxial_loading.png,
#             the last frame of t45s05_slip_v2.mp4)
# Outputs : <same name>.pdf next to each PNG.
# Changes : v1, first version.
set -euo pipefail
cd "$(dirname "$0")"
TMP=$(mktemp -d)
for png in particle_v4_video_v3_last tbc_animation_v4_last_frame t45s05_slip_v2_last; do
  cat > "$TMP/$png.tex" <<EOF
\documentclass{standalone}
\usepackage{graphicx}
\begin{document}
\includegraphics{$PWD/$png.png}
\end{document}
EOF
  (cd "$TMP" && pdflatex -interaction=nonstopmode -halt-on-error "$png.tex" > /dev/null)
  cp "$TMP/$png.pdf" "$png.pdf"
  echo "wrote $png.pdf"
done
rm -rf "$TMP"
