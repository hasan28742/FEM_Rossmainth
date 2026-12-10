"""
make_jaeger_u_curve_v2.py
Purpose : Example 4 slide figure 5. The analytical target the finite element
          sweep should reproduce: Jaeger's single-plane-of-weakness criterion,
          deviatoric stress at slip vs. interface angle, for the three interface
          strengths of the thesis. Open circles mark the planned FE angles.
Tool    : Python + matplotlib, Academic_Style_Kit (style.use("slide"), box "left")
Inputs  : sigma_s = 5, 25, 50 MPa; mu = 0.15; sigma_3 = P_c = 23.4 MPa
          (Mollah 2026, thesis Ch. 4, eq. for the friction-corrected weak-plane onset;
          Jaeger and Cook 1979)
            dsigma = 2 (sigma_s + sigma_3 mu) / ( sin(2 theta) (1 - mu / tan(theta)) ),
          valid for theta > phi_w = atan(mu) = 8.53 deg.
Outputs : jaeger_u_curve_v2.pdf, jaeger_u_curve_v2.png (7.2 x 5.9 in, 300 dpi)
Change  : phi_w label moved to the bottom (the blue curve hid it in v1)
"""
import sys

import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, "/home/hasan/Academic_Style_Kit/Core")
import academic_style as style  # noqa: E402

MU = 0.15
SIGMA3 = 23.4                       # MPa, confining pressure P_c
STRENGTHS = [5.0, 25.0, 50.0]       # MPa, sigma_s = N = T
FE_ANGLES = [15, 30, 45, 60, 75]    # deg, planned finite element runs
PHI_W = np.degrees(np.arctan(MU))   # 8.53 deg


def slip_stress(theta_deg, sigma_s):
    """Deviatoric stress (sigma_1 - sigma_3) at slip on a plane at theta."""
    t = np.radians(theta_deg)
    return 2.0 * (sigma_s + SIGMA3 * MU) / (np.sin(2.0 * t) * (1.0 - MU / np.tan(t)))


style.use("slide")
fig, ax = plt.subplots(figsize=style.size("left"))

theta = np.linspace(PHI_W + 0.3, 89.7, 800)
for color, ss in zip(style.SERIES, STRENGTHS):
    ax.plot(theta, slip_stress(theta, ss), color=color, label=rf"$\sigma_s$ = {ss:.0f} MPa")
    fe = np.array(FE_ANGLES, dtype=float)
    ax.plot(fe, slip_stress(fe, ss), linestyle="none", marker="o",
            markerfacecolor="white", markeredgecolor=color)

ax.axvline(PHI_W, **style.REFERENCE)
ax.text(PHI_W + 1.2, 6, r"$\phi_w$", color=style.PALETTE["gray"], va="bottom")

ax.set_xlim(0, 90)
ax.set_ylim(0, 200)
ax.set_xticks([0, 15, 30, 45, 60, 75, 90])
ax.set_xlabel(r"interface angle $\theta$ ($^\circ$)")
ax.set_ylabel(r"$\sigma_1-\sigma_3$ at slip (MPa)")
ax.legend(loc="upper center", frameon=False)

print("theta=45 deg:", {ss: round(float(slip_stress(45.0, ss)), 1) for ss in STRENGTHS})
print("minimum at theta =", round(45.0 + PHI_W / 2.0, 2), "deg")
style.save(fig, "jaeger_u_curve_v2", box="left")
