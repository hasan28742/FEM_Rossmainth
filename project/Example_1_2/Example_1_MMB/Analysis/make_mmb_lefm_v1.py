"""
make_mmb_lefm_v1.py
Purpose : analytical reference curves for Paulino's MMB example, P (N) vs end opening delta (mm):
          (1) beam theory, linear stage at a = a0;
          (2) LEFM with the crack tip between the mid load and the end (a < L);
          (3) LEFM with the crack tip past the mid load (a > L).
Tool    : Python + numpy (simple Euler-Bernoulli beam theory, no root-rotation correction).
Inputs  : none (E = 122 GPa plane stress, Gc = 0.5 N/mm for every mode mix, c = 60, L = 51,
          h = 1.56, b = 25.4, a0 = 33.7 mm).
Outputs : mmb_lefm_v1.csv (columns: branch, a, P, delta).
Theory  : lever loads P(c+L)/L down at mid span and Pc/L up at the upper-arm end;
          right support reaction R = P(L-c)/(2L). Arm moments at the crack tip:
            a < L : M_u = P a c / L,      M_l = R a
            a > L : M_u = P (c + L - a), M_l = R a
          Split-beam energy release rate (each arm I = b h^3 / 12, bonded part 8 I):
            G = [M_u^2 + M_l^2 - (M_u + M_l)^2 / 8] / (2 b E I)
          (pure mode I gives 12 M^2/(b^2 E h^3), pure mode II 9 M^2/(b^2 E h^3), as in DCB and ENF).
          End opening = difference of the two arm cantilever deflections (clamped at the tip).
Changes : first version.
"""
import numpy as np

E, Gc = 122000.0, 0.5
c, L, h, b, a0 = 60.0, 51.0, 1.56, 25.4, 33.7
I = b * h**3 / 12.0


def moments(a, P):
    R = P * (L - c) / (2 * L)
    Mu = P * a * c / L if a <= L else P * (c + L - a)
    return Mu, R * a


def G(a, P):
    Mu, Ml = moments(a, P)
    return (Mu**2 + Ml**2 - (Mu + Ml)**2 / 8.0) / (2 * b * E * I)


def opening(a, P):
    """Upper-arm end deflection minus lower-arm end deflection (upward positive)."""
    Pe, Pm, R = P * c / L, P * (c + L) / L, P * (L - c) / (2 * L)
    wu = Pe * a**3 / (3 * E * I)
    if a > L:                      # mid load acts on the cracked upper arm at s0 = a - L from the tip
        s0 = a - L
        wu -= Pm * s0**2 * (3 * a - s0) / (6 * E * I)
    wl = R * a**3 / (3 * E * I)
    return wu - wl


rows = []
# (1) linear stage at a0
C0 = opening(a0, 1.0)
Pc0 = np.sqrt(Gc / G(a0, 1.0))                     # load at which G = Gc for a = a0
for d in np.linspace(0.0, 1.6 * opening(a0, Pc0), 60):
    rows.append(("beam_theory", a0, d / C0, d))
# (2) a < L and (3) a > L: G(a, P) = Gc, G is quadratic in P
for branch, aa in (("lefm_a_lt_L", np.linspace(a0, L, 200)),
                   ("lefm_a_gt_L", np.linspace(L, 0.95 * 2 * L, 200))):
    for a in aa:
        P = np.sqrt(Gc / G(a, 1.0))
        rows.append((branch, a, P, opening(a, P)))

with open("mmb_lefm_v1.csv", "w") as f:
    f.write("branch,a_mm,P_N,delta_mm\n")
    for r in rows:
        f.write(f"{r[0]},{r[1]:.6g},{r[2]:.6g},{r[3]:.6g}\n")

print(f"initial stiffness P/delta = {1/C0:.2f} N/mm; LEFM onset at a0: P = {Pc0:.1f} N, delta = {opening(a0, Pc0):.3f} mm")
for a in (a0, 45.0, L, 60.0, 75.0, 90.0):
    P = np.sqrt(Gc / G(a, 1.0))
    print(f"  a = {a:5.1f} mm: P = {P:7.2f} N, delta = {opening(a, P):6.3f} mm")
