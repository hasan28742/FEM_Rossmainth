"""
make_mmb2d_video_v4.py
Purpose : assemble the MMB video: ParaView tile (left, with a damage colorbar) and the P-delta curve
          (right) with a marker moving along the MOOSE result; reference curves as in Paulino's figure.
Tool    : Python + matplotlib (Academic_Style_Kit Core/academic_style.py, slide mode) + ffmpeg.
Run     : python make_mmb2d_video_v4.py <tiles_dir> <run_csv> <lefm_csv> <label> <out_stem>
Inputs  : tiles and tile_times.csv from make_mmb2d_frames_v6.py; run CSV (time, P, delta); mmb_lefm_v1.csv.
Outputs : <out_stem>.mp4 (1920 x 944 px, 15 fps, H.264, last frame held 1.5 s), <out_stem>_last.png (last frame),
          frames in <out_stem>_frames/ (kept for inspection).
Note    : frames are saved at the full slide size (12.0 x 5.9 in, style.SLIDE_BOXES["full"]) with
          fig.savefig and no cropping, so every frame has the same size (style.save crops, which a
          video cannot use).
Changes : v4 holds the last frame for 1.5 s, so a looping video (PowerPoint "Loop until Stopped")
          rests on the opened crack before it restarts.
          v3 pairs each tile with the CSV row nearest in time (tile_times.csv), so the Exodus can
          hold every n-th step only; frame rate 15 fps.
          v2 saves frames at the fixed slide size (savefig.bbox = standard; the slide style crops,
          which gave 1890 x 847 px and an odd height that H.264 rejects) and pads to even size.
"""
import csv
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, "/home/hasan/Academic_Style_Kit/Core")
import academic_style as style

tiles_dir, run_csv, lefm_csv, label, out_stem = sys.argv[1:6]
style.use("slide")
matplotlib.rcParams["savefig.bbox"] = "standard"   # video frames must keep one fixed size

run = list(csv.DictReader(open(run_csv)))
P = np.array([float(r["P"]) for r in run])
D = np.array([float(r["delta"]) for r in run])
ref = {}
for r in csv.DictReader(open(lefm_csv)):
    ref.setdefault(r["branch"], []).append((float(r["delta_mm"]), float(r["P_N"])))
ref = {k: np.array(v) for k, v in ref.items()}

tiles = sorted(f for f in os.listdir(tiles_dir) if f.endswith(".png"))
T = np.array([float(r["time"]) for r in run])
tile_t = [float(r["time"]) for r in csv.DictReader(open(os.path.join(tiles_dir, "tile_times.csv")))]
rowof = [int(np.argmin(abs(T - t))) for t in tile_t]

frames = f"{out_stem}_frames"
os.makedirs(frames, exist_ok=True)
W, H = style.SLIDE_BOXES["full"]
blue, gray, black = style.PALETTE["blue"], style.PALETTE["gray"], style.PALETTE["black"]

for k, tile in enumerate(tiles):
    i = rowof[k]
    fig = plt.figure(figsize=(W, H), dpi=160)
    ax_img = fig.add_axes([0.0, 0.30, 0.64, 0.62])
    ax_img.imshow(mpimg.imread(os.path.join(tiles_dir, tile)))
    ax_img.axis("off")
    cax = fig.add_axes([0.14, 0.20, 0.36, 0.035])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(cmap=style.CMAP_SEQUENTIAL,
                                                   norm=matplotlib.colors.Normalize(0, 1)),
                      cax=cax, orientation="horizontal")
    cb.set_label("Interface damage d")
    cb.set_ticks([0, 0.5, 1])
    fig.text(0.02, 0.92, label, ha="left", va="top")

    ax = fig.add_axes([0.72, 0.15, 0.26, 0.78])
    ax.plot(*ref["beam_theory"].T, **style.REFERENCE, label="Beam theory")
    ax.plot(*ref["lefm_a_lt_L"].T, color=black, linewidth=1.4, label="LEFM, a < L")
    ax.plot(*ref["lefm_a_gt_L"].T, color=black, linewidth=1.4, linestyle=":", label="LEFM, a > L")
    ax.plot(D, P, color=style.PALETTE["light_gray"], linewidth=2.0)
    ax.plot(D[:i + 1], P[:i + 1], color=blue, label="MOOSE")
    ax.plot([D[i]], [P[i]], "o", color=blue, markersize=9)
    ax.set_xlim(0, 7)
    ax.set_ylim(0, 180)
    ax.set_xlabel("Opening, δ (mm)")
    ax.set_ylabel("Load, P (N)")
    ax.legend(loc="upper right", frameon=False, fontsize=13)
    ax.text(0.96, 0.04, f"δ = {D[i]:4.2f} mm\nP = {P[i]:5.1f} N", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=15)
    fig.savefig(os.path.join(frames, f"frame_{k:04d}.png"), dpi=160)
    if k == len(tiles) - 1:
        fig.savefig(f"{out_stem}_last.png", dpi=160)
    plt.close(fig)

subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-framerate", "15",
                "-i", os.path.join(frames, "frame_%04d.png"),
                "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2,tpad=stop_mode=clone:stop_duration=1.5", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", f"{out_stem}.mp4"], check=True)
print(f"wrote {out_stem}.mp4 ({len(tiles)} frames)")
