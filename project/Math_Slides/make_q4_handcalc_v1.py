"""
make_q4_handcalc_v1.py

Purpose : every number of the hand calculation in strong_to_weak_v4, Sec. 11:
          Poisson weak form (29) on two stacked unit-square Q4 elements with a
          cohesive interface between them (8 nodes: the 2 interface nodes are
          duplicated). Bulk term and interface term by Gauss quadrature
          (2 x 2 in each square, 2 points on the interface), assembly into the
          8 x 8 system, Dirichlet rows removed, solution, checks.
Tool    : Python 3 + numpy + fractions (no FEM library)
Data    : k = 1, kappa = 2, f = 0, g = 1 on the top edge, u = 0 on the bottom edge
Inputs  : none
Outputs : q4_handcalc_v1.csv          all Gauss-point values (raw numbers)
          q4_grad_table_v1.tex        gradients of phi_1..phi_4 at the 4 Gauss points
          q4_ke_table_v1.tex          the 10 entries of k^e, point by point
          q4_mats_v1.tex              \newcommand's holding every matrix/vector body
          q4_A_table_v1.tex           6A cell by cell, colored by who contributes
Change  : first version
"""
import csv
import os
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
K_BULK, KAPPA, G_TOP = 1.0, 2.0, 1.0

p = (3 - np.sqrt(3)) / 6          # Gauss points on [0, 1]
q = (3 + np.sqrt(3)) / 6
W1 = 0.5                          # 1D weight on [0, 1]
GP2 = [(p, p), (q, p), (p, q), (q, q)]   # G1..G4 in the unit square
W2 = 0.25

# phi_1..phi_4 on Omega^- = [0,1]^2 (phi_5..phi_8 are the same, shifted up by 1)
def grads(x, y):
    return np.array([[-(1 - y), -(1 - x)],
                     [(1 - y), -x],
                     [-y, (1 - x)],
                     [y, x]])

def f4(v):
    s = f"{v:.4f}"
    return "0.0000" if s == "-0.0000" else s

def tex_num(v):
    s = f4(v)
    return s.replace("-", "-") if not s.startswith("-") else "-" + s[1:]

def frac_tex(fr):
    fr = Fr(fr).limit_denominator(100)
    if fr.denominator == 1:
        return f"{fr.numerator}"
    sign = "-" if fr < 0 else ""
    return f"{sign}\\tfrac{{{abs(fr.numerator)}}}{{{fr.denominator}}}"

rows_csv = []

# ------------------------------------------------------------ gradient table
G = [grads(x, y) for (x, y) in GP2]
lines = [r"\begin{tabular}{lcccc}", r"\toprule",
         r" & $G_1=(p,p)$ & $G_2=(q,p)$ & $G_3=(p,q)$ & $G_4=(q,q)$ \\", r"\midrule"]
for i in range(4):
    cells = []
    for g in range(4):
        gx, gy = G[g][i]
        cells.append(f"$({f4(gx)},\\ {f4(gy)})$")
        rows_csv.append(["grad", i + 1, "", f"G{g+1}", gx, gy])
    lines.append(f"$\\nabla\\varphi_{i+1}$ & " + " & ".join(cells) + r" \\")
lines += [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(HERE, "q4_grad_table_v1.tex"), "w").write("\n".join(lines) + "\n")

# ------------------------------------------------------------ k^e entries
ke = np.zeros((4, 4))
lines = [r"\begin{tabular}{lccccccc}", r"\toprule",
         r"Entry & $G_1$ & $G_2$ & $G_3$ & $G_4$ & Sum & $\times\tfrac14$ & Exact \\", r"\midrule"]
for i in range(4):
    for j in range(i, 4):
        vals = [float(G[g][i] @ G[g][j]) for g in range(4)]
        tot = sum(vals)
        kij = K_BULK * W2 * tot
        ke[i, j] = ke[j, i] = kij
        # the rounded terms must add up to the rounded sum shown
        shown = sum(float(f4(v)) for v in vals)
        assert abs(shown - float(f4(tot))) < 1.5e-4, (i, j, shown, tot)
        for g in range(4):
            rows_csv.append(["ke_point", i + 1, j + 1, f"G{g+1}", vals[g], ""])
        lines.append(f"$k^e_{{{i+1}{j+1}}}$ & " + " & ".join(f"${f4(v)}$" for v in vals)
                     + f" & ${f4(tot)}$ & ${f4(kij)}$ & ${frac_tex(kij)}$ \\\\")
lines += [r"\bottomrule", r"\end{tabular}"]
open(os.path.join(HERE, "q4_ke_table_v1.tex"), "w").write("\n".join(lines) + "\n")
assert np.allclose(ke * 6, [[4, -1, -1, -2], [-1, 4, -2, -1], [-1, -2, 4, -1], [-2, -1, -1, 4]])

# ------------------------------------------------------------ interface term
def jump(x):           # [phi_3], [phi_4], [phi_5], [phi_6] on Gamma_c
    return np.array([-(1 - x), -x, (1 - x), x])

jp, jq = jump(p), jump(q)
Op, Oq = np.outer(jp, jp), np.outer(jq, jq)
kc = KAPPA * W1 * (Op + Oq)
assert np.allclose(kc * 3, [[2, 1, -2, -1], [1, 2, -1, -2], [-2, -1, 2, 1], [-1, -2, 1, 2]])
for name, x, jv in (("p", p, jp), ("q", q, jq)):
    for a in range(4):
        rows_csv.append(["jump", a + 3, "", name, jv[a], ""])

# ------------------------------------------------------------ load
b7 = W1 * (G_TOP * (1 - p) + G_TOP * (1 - q))
b8 = W1 * (G_TOP * p + G_TOP * q)
assert np.isclose(b7, 0.5) and np.isclose(b8, 0.5)

# ------------------------------------------------------------ assembly
A = np.zeros((8, 8))
for dofs in ([0, 1, 2, 3], [4, 5, 6, 7]):
    A[np.ix_(dofs, dofs)] += ke
Abulk = A.copy()
cd = [2, 3, 4, 5]
Ac = np.zeros((8, 8)); Ac[np.ix_(cd, cd)] = kc
A = Abulk + Ac
b = np.zeros(8); b[6], b[7] = b7, b8
assert np.allclose(A.sum(axis=1), 0)            # pure Neumann rows sum to zero
free = [2, 3, 4, 5, 6, 7]
Ar, br = A[np.ix_(free, free)], b[free]
xi = np.linalg.solve(Ar, br)
assert np.allclose(xi, [1, 1, 1.5, 1.5, 2.5, 2.5]), xi
# bonded 6-node mesh for the comparison
A6 = np.zeros((6, 6))
for dofs in ([0, 1, 2, 3], [2, 3, 4, 5]):
    A6[np.ix_(dofs, dofs)] += ke
# rows 3+5 and 4+6 of the 8-node system with xi_5 = xi_3, xi_6 = xi_4
merge = np.zeros((8, 6)); m = {0: 0, 1: 1, 2: 2, 3: 3, 4: 2, 5: 3, 6: 4, 7: 5}
for r, c in m.items():
    merge[r, c] = 1
assert np.allclose((A[2] + A[4]) @ merge, A6[2]) and np.allclose((A[3] + A[5]) @ merge, A6[3])

# ------------------------------------------------------------ matrix macros
def body(Mx, scale=1.0, fmt="int"):
    out = []
    for r in Mx:
        cells = []
        for v in r:
            v = v * scale
            if fmt == "int":
                iv = int(round(v)); assert abs(v - iv) < 1e-9
                cells.append(str(iv))
            else:
                cells.append(f4(v))
        out.append(" & ".join(cells))
    return r" \\ ".join(out)

# ------------------------------------------------------------ colored table of 6A
# each cell: who contributes (Omega^- bulk, Omega^+ bulk, interface), split shown
lines = [r"\begin{tabular}{c|*{8}{>{\centering\arraybackslash}p{2.5em}}}",
         r" & 1 & 2 & 3 & 4 & 5 & 6 & 7 & 8 \\ \hline"]
for r in range(8):
    cells = []
    for c in range(8):
        lo = 6 * Abulk[r, c] if (r < 4 and c < 4) else 0.0
        up = 6 * Abulk[r, c] if (r >= 4 and c >= 4) else 0.0
        it = 6 * Ac[r, c]
        lo, up, it = (int(round(v)) for v in (lo, up, it))
        bulk = lo + up
        if bulk and it:
            col, txt = "StyleTintPurple", f"${bulk}{{+}}{it}$".replace("+-", "-")
        elif lo:
            col, txt = "StyleTintBlue", f"${lo}$"
        elif up:
            col, txt = "StyleTintOrange", f"${up}$"
        elif it:
            col, txt = "StyleTintRed", f"${it}$"
        else:
            col, txt = None, r"$\color{StyleGray}0$"
        cells.append((f"\\cellcolor{{{col}}}" if col else "") + txt)
    lines.append(f"{r+1} & " + " & ".join(cells) + r" \\")
lines.append(r"\end{tabular}")
open(os.path.join(HERE, "q4_A_table_v1.tex"), "w").write("\n".join(lines) + "\n")

macros = {
    "MatOuterP": body(Op, fmt="dec"),
    "MatOuterQ": body(Oq, fmt="dec"),
    "MatOuterSum": body(Op + Oq, fmt="dec"),
    "MatKcThree": body(kc, 3),
    "MatKeSix": body(ke, 6),
    "MatAbulkSix": body(Abulk, 6),
    "MatAcSix": body(Ac, 6),
    "MatASix": body(A, 6),
    "MatAredSix": body(Ar, 6),
    "VecJp": body(jp[:, None], fmt="dec"),
    "VecJq": body(jq[:, None], fmt="dec"),
    "MatSixNode": body(A6, 6),
}
with open(os.path.join(HERE, "q4_mats_v1.tex"), "w") as fh:
    fh.write("% written by make_q4_handcalc_v1.py; do not edit by hand\n")
    for k, v in macros.items():
        fh.write(f"\\newcommand{{\\{k}}}{{{v}}}\n")

with open(os.path.join(HERE, "q4_handcalc_v1.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["quantity", "i", "j", "point", "value_or_x", "y_component"])
    w.writerows(rows_csv)

print(f"p = {p:.6f}, q = {q:.6f}, p^2 = {p*p:.6f}, q^2 = {q*q:.6f}, pq = {p*q:.6f}")
print("k^e x 6 =\n", np.round(ke * 6, 9))
print("k^c x 3 =\n", np.round(kc * 3, 9))
print("A x 6 =\n", np.round(A * 6, 9))
print("solution xi_3..xi_8 =", xi)
print("interface nodal fluxes rows 3..6:", np.round((Ac @ np.r_[0, 0, xi])[2:6], 6))
