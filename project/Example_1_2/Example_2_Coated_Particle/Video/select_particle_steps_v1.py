"""
select_particle_steps_v1.py
Purpose : pick the output times for the particle video so the marker moves at an even pace along the
          force-displacement curve. The run uses 5e-5 time steps only in the debond window, so every
          n-th step would spend almost the whole video on the drop and skip the elastic rise.
Tool    : Python + numpy.
Run     : python select_particle_steps_v1.py <csv_3d> <n_frames> <out_txt>
Inputs  : particle_v4_out.csv (time, U_outer, F_radial).
Outputs : <out_txt>, one output time per line (read by make_particle_frames_v3.py).
Method  : arc length of the curve (U/Umax, F/Fmax), sampled at n_frames equal spacings; nearest row.
Changes : first version.
"""
import csv
import sys

import numpy as np

csv3, n, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
r = list(csv.DictReader(open(csv3)))
t = np.array([float(x["time"]) for x in r])
U = np.array([float(x["U_outer"]) for x in r])
F = np.array([float(x["F_radial"]) for x in r])
s = np.concatenate([[0], np.cumsum(np.hypot(np.diff(U / U.max()), np.diff(F / F.max())))])
idx = sorted(set(int(np.argmin(abs(s - q))) for q in np.linspace(0, s[-1], n)))
np.savetxt(out, t[idx], fmt="%.8g")
print(f"wrote {len(idx)} times to {out}")
