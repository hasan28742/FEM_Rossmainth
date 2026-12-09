# Example 3 (final): thermal-shock debonding of a turbine-blade coating

One cooling stage of the burner-rig thermal-shock test (Kahraman & Taymaz 2012):
dwell 1250 / 800 C (stress-free), then both faces cool at 10 C/s to 25 C.
2D plane-strain half section, 5880 elements, about 2 min on 1 core.

## Files

| File | What |
|---|---|
| `tbc_v4.i` | MOOSE input (same as `../Trial/tbc_v4.i`) |
| `make_animation_v4.py` | frames + MP4 from the results (matplotlib, style kit, slide "half" box) |
| `exo_read_v1.py` | small Exodus reader used by the animation script |
| `tbc_animation_v4.mp4` | the animation for the slide (5.85 x 5.3 in) |
| `tbc_animation_v4_last_frame.png` | last frame, static fallback for the slide |
| `Results/` | MOOSE output: `tbc_v4.e`, `tbc_v4.csv`, damage-line CSVs, log |
| `Frames/` | the PNG frames (300 dpi) |

## Rebuild

```bash
conda activate moose
moose -i tbc_v4.i Outputs/file_base=Results/tbc_v4
python3 make_animation_v4.py
```

## Model in one paragraph

Heat conduction in each layer; quasi-static plane-strain mechanics with thermal
strain alpha (T - T_ref), T_ref = dwell field; Camanho bilinear mixed-mode law
(`BiLinearMixedModeTraction`) on the bond coat / top coat interface; heat across
the interface with conductance (1 - d) h0 + d h_gap. Interface: aged strength
N = S = 196.5 MPa (Kyaw et al. 2016), G_Ic = 60, G_IIc = 240 J/m^2
(Krishnasamy et al. 2019), penalty 1.2e7 N/mm^3 (Turon et al. 2007 rule).

## Result

- Damage starts at the free edge at t = 38.6 s (surface 864 C).
- At 25 C: d > 0.5 over the last 0.20 mm of the interface, d = 0.98 at the edge;
  the coating edge slides 0.62 um outward over the bond coat and stays pressed
  closed (shear-driven, mode II under compression).
- Top coat ends at -423 MPa (compression), relaxed near the free edge.
- Test for comparison: edge crack of 1 mm after 1500 cycles. One cycle with
  Camanho's law (no fatigue) gives the onset zone only.

## Caveats

- `GII_c = 0.1697` in the input = 0.24 / sqrt(2): this MOOSE build (2025)
  predates the fix of MOOSE issue #33901 and uses sqrt(2) 2 G_IIc / S on the
  closed branch, where all damage in this run sits.
- With the original strong interface (N = 380, S = 1520 MPa) nothing initiates
  in one cycle (onset index 0.08); see `../Trial/tbc_v2.i`.
- d near 1 is not full separation in a bilinear law: at the edge (d = 0.98) the
  interface still carries 147 MPa shear; its slip is 25% of the way to failure.
- Interface conductances h0 = 1e7 and h_gap = 1e4 W/(m^2 K) are assumed; the
  temperature jump they produce is below 1 C, so the heat coupling is weak here.
