"""
compose_video_v2.py
Purpose : Example 4 video. Joins each ParaView frame (left, from render_frames_v1.py) with
          a curve panel (right): deviatoric stress vs. axial strain of this run, the
          published thesis curve for comparison, and a marker at the current time.
          Writes the MP4 for the slides.
Tool    : Python + matplotlib (Academic_Style_Kit, slide mode) + Pillow + ffmpeg (H.264)
Inputs  : argv[1] = this run's step2_deviatoric.csv,
          argv[2] = published thesis CSV (mowry-cdm-czm/data/sweep_study/theta45/ss5),
          argv[3] = frame folder with render_####.png
Outputs : t45s05_slip_v2.mp4 (1920 x 944 px = slide box "full" 12.0 x 5.9 in at 160 px/in,
          10 frames/s); frames joined_####.png in the frame folder
Change  : thesis curve drawn on top as a dark dashed line (in v1 it hid under this run,
          the two coincide); y ticks start at 10 so the origin labels do not overlap
"""
import csv
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from PIL import Image  # noqa: E402

sys.path.insert(0, "/home/hasan/Academic_Style_Kit/Core")
import academic_style as style  # noqa: E402

RUN_CSV, THESIS_CSV, FRAMES = sys.argv[1], sys.argv[2], sys.argv[3]
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "t45s05_slip_v2.mp4")
if os.path.exists(OUT):
    raise SystemExit("t45s05_slip_v2.mp4 exists; make a new version instead")

PX_PER_IN = 160
LEFT_W, RIGHT_W, FRAME_H = 1000, 920, 944


def read(path):
    rows = list(csv.DictReader(open(path)))
    seen, out = set(), []
    for r in rows:                      # drop the duplicate 'final' row
        t = round(float(r["time"]), 9)
        if t in seen:
            continue
        seen.add(t)
        out.append((t, -100.0 * float(r["incremental_axial_strain"]), float(r["deviatoric_stress_mpa"])))
    return out


run = read(RUN_CSV)
thesis = read(THESIS_CSV)
renders = sorted(f for f in os.listdir(FRAMES) if f.startswith("render_"))
n = min(len(renders), len(run))
print(f"{len(renders)} renders, {len(run)} run rows, {len(thesis)} thesis rows -> {n} frames")

style.use("slide")
for i in range(n):
    fig, ax = plt.subplots(figsize=(RIGHT_W / PX_PER_IN, FRAME_H / PX_PER_IN))
    ax.plot([e for _, e, _ in run], [q for _, _, q in run], color=style.SERIES[0],
            label="this run", zorder=2)
    ax.plot([e for _, e, _ in thesis], [q for _, _, q in thesis], linestyle="--",
            color=style.PALETTE["dark_gray"], linewidth=1.6, label="thesis (published)", zorder=3)
    _, e_i, q_i = run[i]
    ax.plot([e_i], [q_i], marker="o", markersize=12, color=style.PALETTE["red"], linestyle="none")
    ax.set_xlim(0, 1.5)
    ax.set_ylim(0, 60)
    ax.set_yticks([10, 20, 30, 40, 50, 60])
    ax.set_xlabel("axial strain (%)")
    ax.set_ylabel(r"$\sigma_1-\sigma_3$ (MPa)")
    ax.legend(loc="upper right", frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(FRAMES, "_plot.png"), dpi=PX_PER_IN)
    plt.close(fig)

    left = Image.open(os.path.join(FRAMES, renders[i])).convert("RGB").resize((LEFT_W, FRAME_H))
    right = Image.open(os.path.join(FRAMES, "_plot.png")).convert("RGB").resize((RIGHT_W, FRAME_H))
    frame = Image.new("RGB", (LEFT_W + RIGHT_W, FRAME_H), "white")
    frame.paste(left, (0, 0))
    frame.paste(right, (LEFT_W, 0))
    frame.save(os.path.join(FRAMES, f"joined_{i:04d}.png"))

subprocess.run(["ffmpeg", "-hide_banner", "-loglevel", "error", "-framerate", "10",
                "-i", os.path.join(FRAMES, "joined_%04d.png"), "-c:v", "libx264",
                "-pix_fmt", "yuv420p", "-crf", "18", OUT], check=True)
print("wrote", OUT)
