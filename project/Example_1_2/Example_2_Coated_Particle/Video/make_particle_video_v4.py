"""
make_particle_video_v4.py
Purpose : assemble the coated-particle video: ParaView quarter cross-section (left, with layer legend and
          damage colorbar) and the radial force vs outer displacement curve (right): 3D octant (x 8 = full
          sphere), 1D spherical model, and the two elastic Lame lines (bonded; debonded shell with a free
          inner surface); marker on the 3D curve.
Tool    : Python + matplotlib (Academic_Style_Kit Core/academic_style.py, slide mode) + ffmpeg.
Run     : python make_particle_video_v4.py <tiles_dir> <csv_3d> <csv_1d> <scale> <out_stem>
Inputs  : tiles and tile_times.csv from make_particle_frames_v4.py (cross-section) or _v3.py (octant); particle_v4_out.csv (F_radial =
          octant reaction, U_outer, damage_avg, time); particle_1d_v4_out.csv (F_total = full sphere).
Outputs : <out_stem>.mp4 (1920 x 944 px, 15 fps, H.264, last frame held 1.5 s), <out_stem>_last.png,
          frames in <out_stem>_frames/.
Lame    : bonded slope 4.18e6 N/mm (closed form, three layers bonded). Debonded: matrix shell a = 1.2,
          b = 1.3572 mm, E = 1e5 MPa, nu = 0.25, sigma_rr(a) = 0, u(b) = U; F = sigma_rr(b) 4 pi b^2.
Changes : v4 puts the layer legend and the magnification label outside the picture, above the colorbar,
          so they fit any tile shape (in v3 they overlapped the octant tile).
          v3 uses the head-on cross-section tiles (v4 frames), a vertical colorbar that is not cut off,
          a layer legend, the debonded Lame line, and draws the 1D curve on top of the 3D curve.
          v2 matched tiles to CSV rows by time; v1 used a fixed step stride.
"""
import csv
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np

sys.path.insert(0, "/home/hasan/Academic_Style_Kit/Core")
import academic_style as style

tiles_dir, csv3, csv1, scale, out_stem = sys.argv[1:6]
style.use("slide")
matplotlib.rcParams["savefig.bbox"] = "standard"
matplotlib.rcParams["figure.constrained_layout.use"] = False

r3 = list(csv.DictReader(open(csv3)))
U3 = np.array([float(r["U_outer"]) for r in r3]) * 1e3            # micrometers
F3 = np.array([float(r["F_radial"]) for r in r3]) * 8.0             # full sphere
D3 = np.array([float(r["damage_avg"]) for r in r3])
T3 = np.array([float(r["time"]) for r in r3])
r1 = list(csv.DictReader(open(csv1)))
U1 = np.array([float(r["U_outer"]) for r in r1]) * 1e3
F1 = np.array([float(r["F_total"]) for r in r1])

# Lame references (N per micrometer)
BONDED = 4.18e6 * 1e-3
E, NU, A, B = 1.0e5, 0.25, 1.2, 1.3572
K, MU = E / (3 * (1 - 2 * NU)), E / (2 * (1 + NU))
c = 3 * K * A**3 / (4 * MU)                         # u = a1 (r + c / r^2) with sigma_rr(A) = 0
DEBONDED = (3 * K - 4 * MU * c / B**3) * 4 * np.pi * B**2 / (B + c / B**2) * 1e-3

tt = list(csv.DictReader(open(os.path.join(tiles_dir, "tile_times.csv"))))
tiles = [f"tile_{int(x['tile']):04d}.png" for x in tt]
idx = [int(np.argmin(abs(T3 - float(x["time"])))) for x in tt]
frames = f"{out_stem}_frames"
os.makedirs(frames, exist_ok=True)
W, H = style.SLIDE_BOXES["full"]
blue = style.PALETTE["blue"]
layers = [Patch(facecolor=(0.70, 0.70, 0.70), edgecolor="0.15", label="Particle"),
          Patch(facecolor=(0.80, 0.90, 0.98), edgecolor="0.15", label="Coating"),
          Patch(facecolor=(0.88, 0.88, 0.88), edgecolor="0.15", label="Matrix")]

for k, (tile, i) in enumerate(zip(tiles, idx)):
    fig = plt.figure(figsize=(W, H), dpi=160)
    ax_img = fig.add_axes([0.01, 0.02, 0.47, 0.96])
    ax_img.imshow(mpimg.imread(os.path.join(tiles_dir, tile)))
    ax_img.axis("off")
    fig.legend(handles=layers, loc="upper left", frameon=False, fontsize=15,
               bbox_to_anchor=(0.485, 0.97))
    fig.text(0.49, 0.75, f"displacement\n× {scale}", ha="left", va="top", fontsize=15,
             color=style.PALETTE["dark_gray"])
    cax = fig.add_axes([0.495, 0.12, 0.014, 0.50])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(cmap=style.CMAP_SEQUENTIAL,
                                                   norm=matplotlib.colors.Normalize(0, 1)), cax=cax)
    cb.set_label("Interface damage, d")
    cb.set_ticks([0, 0.5, 1])

    ax = fig.add_axes([0.66, 0.15, 0.32, 0.78])
    u = np.linspace(0, 0.08, 20)
    ax.plot(u, BONDED * u, **style.REFERENCE, label="Elastic, Lamé")
    u = np.linspace(0.06, U3.max(), 20)
    ax.plot(u, DEBONDED * u, **style.REFERENCE)
    ax.plot(U3, F3, color=style.PALETTE["light_gray"], linewidth=2.0)
    ax.plot(U3[:i + 1], F3[:i + 1], color=blue, label="3D octant (× 8)")
    ax.plot(U1, F1, color=style.PALETTE["black"], linewidth=1.6, linestyle=":", label="1D spherical",
            zorder=4)
    ax.plot([U3[i]], [F3[i]], "o", color=blue, markersize=9, zorder=5)
    ax.text(0.064, 252, "bonded", fontsize=13, color=style.PALETTE["dark_gray"], ha="left", va="center")
    ax.text(0.165, 72, "debonded", fontsize=13, color=style.PALETTE["dark_gray"], ha="left", va="top")
    ax.set_xlim(0, U3.max())
    ax.set_ylim(0, 1.15 * max(F3.max(), F1.max()))
    ax.set_xlabel("Outer displacement, U (µm)")
    ax.set_ylabel("Radial force, F (N)")
    ax.legend(loc="upper right", frameon=False, fontsize=13)
    ax.text(0.96, 0.05, f"U = {U3[i]:5.3f} µm\nmean d = {D3[i]:4.2f}", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=15)
    fig.savefig(os.path.join(frames, f"frame_{k:04d}.png"), dpi=160)
    if k == len(tiles) - 1:
        fig.savefig(f"{out_stem}_last.png", dpi=160)
    plt.close(fig)

subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "15",
                "-i", os.path.join(frames, "frame_%04d.png"),
                "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2,tpad=stop_mode=clone:stop_duration=1.5",
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", f"{out_stem}.mp4"], check=True)
print(f"wrote {out_stem}.mp4 ({len(tiles)} frames); debonded Lame slope {DEBONDED:.1f} N/um")
