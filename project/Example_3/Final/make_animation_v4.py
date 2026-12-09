"""
make_animation_v4.py
Purpose : Example 3 animation frames + MP4: free-edge region of the coated
          blade during cooling. Top: deformed section (relative motion
          magnified) colored by top-coat stress, interface colored by damage d.
          Bottom: damage d along the interface.
Tool    : Python + matplotlib (Academic_Style_Kit Core/academic_style.py, slide
          mode, "half" box 5.85 x 5.3 in), ffmpeg for the MP4
Inputs  : Results/tbc_v4.e and Results/tbc_v4_d_line_XXXX.csv (from tbc_v4.i)
Outputs : Frames/frame_XXXX.png, tbc_animation_v4.mp4, tbc_animation_v4_last_frame.png
Run     : python3 make_animation_v4.py   (after: moose -i tbc_v4.i Outputs/file_base=Results/tbc_v4)
Change  : vs v3, fixed Final/ folder layout and 300 dpi frames (slide quality).
          v3 vs v2, the top coat moves only by the interface jump (MAG x [[u]] at its
          base, same x), not by its own thermal shrinkage; layer labels added.
          v2 vs v1, metal drawn undeformed; only the top coat moves, by its motion
          relative to the bond-coat face below it (magnified), so the debond
          shows without the global plate bending pushing it out of view.
"""
import csv
import glob
import os
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection, LineCollection
from matplotlib import colors

sys.path.insert(0, "/home/hasan/Academic_Style_Kit/Core")
import academic_style as style
from exo_read_v1 import Exodus

HERE = os.path.dirname(os.path.abspath(__file__))
RUN = "tbc_v4"
MAG = 200.0    # magnification of top-coat motion relative to the bond coat
X0 = 13.8                                                    # window start (mm), edge at 15
Y0, Y1 = 5.1, 5.85                                           # window in y (mm)
SMAX = 450.0                                                 # stress color range (MPa)

e = Exodus(os.path.join(HERE, "Results", f"{RUN}.e"))
blk = {n: i for i, n in enumerate(e.block_names)}
times = e.time

# damage line files, one per time step (index = step number)
dfiles = sorted(glob.glob(os.path.join(HERE, "Results", f"{RUN}_d_line_*.csv")))


def read_dline(step):
    if step >= len(dfiles):
        return None, None
    r = list(csv.DictReader(open(dfiles[step])))
    if not r:
        return None, None
    return np.array([float(a["x"]) for a in r]), np.array([float(a["damage"]) for a in r])


BOND_TOP = None


def deformed(step):
    """Metal undeformed; top-coat nodes moved by MAG x (u - u of the bond-coat face below)."""
    global BOND_TOP
    ux, uy = e.nodal("disp_x", step), e.nodal("disp_y", step)
    if BOND_TOP is None:
        conn = e.connect[blk["bond"]]
        top = np.unique(conn[np.isclose(e.y[conn], 5.45)])
        BOND_TOP = top[np.argsort(e.x[top])]
    tc = np.unique(e.connect[blk["topcoat"]])
    tc_bot = tc[np.isclose(e.y[tc], 5.45)]
    tc_bot = tc_bot[np.argsort(e.x[tc_bot])]
    # interface jump [[u]] = u(top coat base) - u(bond coat face) at the same x
    jx = ux[tc_bot] - np.interp(e.x[tc_bot], e.x[BOND_TOP], ux[BOND_TOP])
    jy = uy[tc_bot] - np.interp(e.x[tc_bot], e.x[BOND_TOP], uy[BOND_TOP])
    X, Y = e.x.copy(), e.y.copy()
    X[tc] += MAG * np.interp(e.x[tc], e.x[tc_bot], jx)
    Y[tc] += MAG * np.interp(e.x[tc], e.x[tc_bot], jy)
    return X, Y


style.use("slide")
outdir = os.path.join(HERE, "Frames")
os.makedirs(outdir, exist_ok=True)
norm = colors.Normalize(-SMAX, SMAX)
cmap = plt.get_cmap("RdBu_r")
dmap = plt.get_cmap("viridis")

for step, t in enumerate(times):
    fig = plt.figure(figsize=style.size("half"))
    fig.set_constrained_layout(False)
    ax1 = fig.add_axes([0.13, 0.47, 0.70, 0.48])
    ax2 = fig.add_axes([0.13, 0.12, 0.70, 0.24])
    cax = fig.add_axes([0.85, 0.47, 0.03, 0.48])
    X, Y = deformed(step)
    for name in ("substrate", "bond", "topcoat"):
        b = blk[name]
        conn = e.connect[b]
        cx = e.x[conn].mean(axis=1)
        keep = (cx > X0) & (e.y[conn].mean(axis=1) > Y0)
        polys = np.stack([X[conn[keep]], Y[conn[keep]]], axis=-1)
        if name == "topcoat":
            sxx = e.elemental("stress_xx", step, b)[keep]
            pc = PolyCollection(polys, array=sxx, cmap=cmap, norm=norm, edgecolors="none")
        else:
            pc = PolyCollection(polys, facecolors=style.TINTS["purple"] if name == "bond" else "#F5F5F5",
                                edgecolors="none")
        ax1.add_collection(pc)
    # interface colored by damage (bond-coat top face, deformed)
    xd, dd = read_dline(step)
    if xd is not None:
        conn = e.connect[blk["bond"]]
        top = np.unique(conn[np.isclose(e.y[conn], 5.45)])
        top = top[np.argsort(e.x[top])]
        top = top[e.x[top] >= X0]
        dn = np.interp(e.x[top], xd, dd)
        seg = np.stack([np.c_[X[top][:-1], Y[top][:-1]], np.c_[X[top][1:], Y[top][1:]]], axis=1)
        lc = LineCollection(seg, array=0.5 * (dn[:-1] + dn[1:]), cmap=dmap, norm=colors.Normalize(0, 1), linewidths=4)
        ax1.add_collection(lc)
    ax1.set_xlim(X0, 15.12)
    ax1.set_ylim(Y0, Y1 + 0.1)
    ax1.set_xticks([]); ax1.set_yticks([])
    ax1.text(13.85, 5.70, "top coat", fontsize=16, va="center")
    ax1.text(13.85, 5.375, "bond coat", fontsize=16, va="center")
    ax1.text(13.85, 5.17, "substrate", fontsize=16, va="center")
    ax1.text(15.10, 5.12, f"jump x{MAG:.0f}", fontsize=14, ha="right", va="bottom", color="#424242")
    T_top = max(25.0, 1250.0 - 10.0 * t)
    ax1.set_title(f"t = {t:5.1f} s,  surface {T_top:4.0f} °C", fontsize=16)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label(r"$\sigma_{xx}$ top coat (MPa)", fontsize=16)
    cb.ax.tick_params(labelsize=14)
    # damage along the interface
    if xd is not None:
        ax2.plot(xd, dd, color=style.SERIES[2])
    ax2.set_xlim(X0, 15.12)
    ax2.set_ylim(-0.05, 1.05)
    ax2.set_xlabel(r"$x$ (mm)")
    ax2.set_ylabel(r"$d$")
    fig.savefig(os.path.join(outdir, f"frame_{step:04d}.png"), dpi=300)
    plt.close(fig)

mp4 = os.path.join(HERE, "tbc_animation_v4.mp4")
if os.path.exists(mp4):
    raise SystemExit("tbc_animation_v4.mp4 exists; make a new version instead")
subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "8",
                "-i", os.path.join(outdir, "frame_%04d.png"),
                "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2", "-pix_fmt", "yuv420p", mp4], check=True)
import shutil
shutil.copy(os.path.join(outdir, f"frame_{len(times) - 1:04d}.png"), os.path.join(HERE, "tbc_animation_v4_last_frame.png"))
print("wrote", mp4, "frames:", len(times))
