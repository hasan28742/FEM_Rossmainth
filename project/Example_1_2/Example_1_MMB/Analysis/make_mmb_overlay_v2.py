"""
make_mmb_overlay_v2.py
Purpose : load P vs end opening delta for the 2D MMB with Camanho's law, four interface strengths
          (N = S = 100, 50, 25, 10 MPa), against beam theory and LEFM, in the axes of Paulino's figure.
Tool    : Python + matplotlib (Academic_Style_Kit Core/academic_style.py, slide mode, "half" size).
Inputs  : ../Results/mmb2d_v5_N<N>.csv (MOOSE, mmb2d_v5.i, time step capped); mmb_lefm_v1.csv (make_mmb_lefm_v1.py).
Outputs : mmb_overlay_v2.pdf, mmb_overlay_v2.png (5.85 x 5.3 in).
Changes : v2 uses the step-capped runs (mmb2d_v5.i); v1 used mmb2d_v4.i, whose large adaptive
          steps overshot the peak (100 MPa: 134.6 N instead of 126.8 N).
"""
import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "/home/hasan/Academic_Style_Kit/Core")
import academic_style as style

style.use("slide")
fig, ax = plt.subplots(figsize=style.size("half"))

ref = {}
for r in csv.DictReader(open("mmb_lefm_v1.csv")):
    ref.setdefault(r["branch"], []).append((float(r["delta_mm"]), float(r["P_N"])))
ax.plot(*np.array(ref["beam_theory"]).T, **style.REFERENCE, label="Beam theory")
ax.plot(*np.array(ref["lefm_a_lt_L"]).T, color=style.PALETTE["black"], linewidth=1.6, label="LEFM, a < L")
ax.plot(*np.array(ref["lefm_a_gt_L"]).T, color=style.PALETTE["black"], linewidth=1.6, linestyle=":",
        label="LEFM, a > L")

for k, N in enumerate((100, 50, 25, 10)):
    run = list(csv.DictReader(open(f"../Results/mmb2d_v5_N{N}.csv")))
    d = np.array([float(r["delta"]) for r in run])
    P = np.array([float(r["P"]) for r in run])
    ax.plot(d, P, color=style.SERIES[k], label=f"N = S = {N} MPa")

ax.set_xlim(0, 7)
ax.set_ylim(0, 180)
ax.set_xlabel("End opening, δ (mm)")
ax.set_ylabel("Load, P (N)")
ax.legend(loc="upper right", frameon=False, fontsize=14)
style.save(fig, "mmb_overlay_v2")
