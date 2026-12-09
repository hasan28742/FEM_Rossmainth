"""
make_q4_handcalc_v2.py

Purpose : every number of the hand calculation in strong_to_weak_v6, Sec. 11,
          in Hasan's FEM house style (warmup docs 01, 10, 11): Poisson weak
          form (29) on two stacked unit-square Q4 elements (e = 1, 2) and one
          zero-thickness interface element (e = 3) on Gamma_c. Parent element,
          isoparametric map, G, B = J^-1 G, 2 x 2 Gauss, gather matrices L^e,
          K = sum L^eT K^e L^e, free/essential split, solve, checks.
Tool    : Python 3 + numpy (no FEM library)
Data    : k = 1 (D = [1]), kappa = 2, f = 0, g = 1 on the top edge, u = 0 on the bottom edge
Nodes   : CCW in each Q4. e=1: 1 (0,0), 2 (1,0), 3 (1,1), 4 (0,1);
          e=2: 5 (0,1), 6 (1,1), 7 (1,2), 8 (0,2). Pairs: 4-5 at (0,1), 3-6 at (1,1).
          e=3 (interface): [4, 3, 5, 6] = lower face left, right, upper face left, right.
Inputs  : none
Outputs : q4_handcalc_v2.csv     raw Gauss-point values
          q4_K_table_v2.tex      6K cell by cell, colored by source element
          q4_mats_v2.tex         \newcommand's holding every matrix / vector body
Change  : vs v1, isoparametric Q4 on the parent square [-1,1]^2 (G, J, B = J^-1 G),
          Gauss points +-1/sqrt(3) with W = 1, interface element N^c, Boolean
          gather matrices L^e, K d = F; nodes CCW per element.
"""
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D_K, KAPPA, G_TOP = 1.0, 2.0, 1.0
a = 1 / np.sqrt(3)
GP = [(-a, -a), (a, -a), (a, a), (-a, a)]           # g = 1..4, CCW like the nodes
XI_A = np.array([-1, 1, 1, -1]); ETA_A = np.array([-1, -1, 1, 1])
X1 = np.array([[0, 0], [1, 0], [1, 1], [0, 1]], float)       # [x^e y^e], e = 1
X2 = X1 + np.array([0, 1.0])                                   # e = 2

def f4(v):
    s = f"{v:.4f}"
    return "0.0000" if s == "-0.0000" else s

def G_of(xi, eta):
    """2 x 4: rows d/dxi, d/deta of N_1..N_4"""
    return np.array([0.25 * XI_A * (1 + ETA_A * eta), 0.25 * ETA_A * (1 + XI_A * xi)])

def body(M, scale=1.0, fmt="int"):
    out = []
    for r in np.atleast_2d(M):
        cells = []
        for v in r:
            v = v * scale
            if fmt == "int":
                iv = int(round(v)); assert abs(v - iv) < 1e-9, v
                cells.append(str(iv))
            else:
                cells.append(f4(v))
        out.append(" & ".join(cells))
    return r" \\ ".join(out)

rows_csv, macros = [], {}

# ---------------------------------------------------------------- Q4: J, B, K^e
Ke = np.zeros((4, 4))
BtB_sum = np.zeros((4, 4))
for g, (xi, eta) in enumerate(GP, start=1):
    G = G_of(xi, eta)
    J1, J2 = G @ X1, G @ X2
    assert np.allclose(J1, 0.5 * np.eye(2)) and np.allclose(J2, J1)
    detJ = np.linalg.det(J1)
    B = np.linalg.solve(J1, G)
    BtB = B.T @ (D_K * B)
    BtB_sum += BtB
    Ke += 1.0 * detJ * BtB                         # W_g = 1
    macros[f"MatG{'ABCD'[g-1]}"] = body(G, fmt="dec")
    macros[f"MatB{'ABCD'[g-1]}"] = body(B, fmt="dec")
    macros[f"MatBtB{'ABCD'[g-1]}"] = body(BtB, fmt="dec")
    for i in range(4):
        rows_csv.append(["G", i + 1, "", f"g{g}", G[0, i], G[1, i]])
        rows_csv.append(["B", i + 1, "", f"g{g}", B[0, i], B[1, i]])
macros["MatBtBSum"] = body(BtB_sum, fmt="dec")
assert np.allclose(Ke * 6, [[4, -1, -2, -1], [-1, 4, -1, -2], [-2, -1, 4, -1], [-1, -2, -1, 4]])
macros["MatKeSix"] = body(Ke, 6)

# ---------------------------------------------------------------- interface element e = 3
J3 = 0.5                                          # dx/dxi along Gamma_c (L = 1)
def Nc(xi):
    n1, n2 = (1 - xi) / 2, (1 + xi) / 2
    return np.array([[-n1, -n2, n1, n2]])
Kc = np.zeros((4, 4)); outs = []
for xi in (-a, a):
    O = Nc(xi).T @ Nc(xi)
    outs.append(O)
    Kc += 1.0 * J3 * KAPPA * O                     # W_g = 1
assert np.allclose(Kc * 3, [[2, 1, -2, -1], [1, 2, -1, -2], [-2, -1, 2, 1], [-1, -2, 1, 2]])
macros.update({"RowNcM": body(Nc(-a), fmt="dec"), "RowNcP": body(Nc(a), fmt="dec"),
               "MatOuterM": body(outs[0], fmt="dec"), "MatOuterP": body(outs[1], fmt="dec"),
               "MatOuterSum": body(outs[0] + outs[1], fmt="dec"), "MatKcThree": body(Kc, 3)})
for name, xi in (("-a", -a), ("+a", a)):
    for k_ in range(4):
        rows_csv.append(["Nc", k_ + 1, "", name, Nc(xi)[0, k_], ""])

# ---------------------------------------------------------------- load on the top edge of e = 2
# top edge eta = +1: N_3 = (1+xi)/2 (node 7), N_4 = (1-xi)/2 (node 8); dGamma = (1/2) dxi
f2 = np.zeros(4)
for xi in (-a, a):
    f2 += 1.0 * 0.5 * G_TOP * np.array([0, 0, (1 + xi) / 2, (1 - xi) / 2])
assert np.allclose(f2, [0, 0, 0.5, 0.5])

# ---------------------------------------------------------------- gather matrices, assembly
conn = {1: [1, 2, 3, 4], 2: [5, 6, 7, 8], 3: [4, 3, 5, 6]}
L = {}
for e, nodes in conn.items():
    Le = np.zeros((4, 8))
    for r, n in enumerate(nodes):
        Le[r, n - 1] = 1
    L[e] = Le
    macros[f"MatL{'ABC'[e-1]}"] = body(Le)
Kel = {1: Ke, 2: Ke, 3: Kc}
contrib = {e: L[e].T @ Kel[e] @ L[e] for e in conn}
for e in conn:
    macros[f"MatC{'ABC'[e-1]}Six"] = body(contrib[e], 6)
K = sum(contrib.values())
F = L[2].T @ f2
assert np.allclose(K.sum(axis=1), 0)
macros["MatKSix"] = body(K, 6)
free, ess = [2, 3, 4, 5, 6, 7], [0, 1]
KFF, FF = K[np.ix_(free, free)], F[free]
macros["MatKFFSix"] = body(KFF, 6)
d = np.linalg.solve(KFF, FF)
assert np.allclose(d, [1, 1, 1.5, 1.5, 2.5, 2.5]), d
# sums / differences of the mirror pairs (3,4), (5,6), (7,8)
S = np.array([[1, 1, 0, 0, 0, 0], [0, 0, 1, 1, 0, 0], [0, 0, 0, 0, 1, 1]], float)
T = np.array([[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0], [0, 0, 0, 0, 1, -1]], float)
assert np.allclose((S @ (6 * KFF)) @ np.linalg.pinv(S), [[9, -6, 0], [-6, 9, -3], [0, -3, 3]])
assert np.allclose((T @ (6 * KFF)) @ np.linalg.pinv(T), [[7, 2, 0], [2, 7, -1], [0, -1, 5]])
# bonded 6-node mesh: nodes 1, 2, (1,1), (0,1), 7, 8
K6 = np.zeros((6, 6))
for c in ([0, 1, 2, 3], [3, 2, 4, 5]):
    K6[np.ix_(c, c)] += Ke
merge = np.zeros((8, 6))
for r, c in {0: 0, 1: 1, 2: 2, 3: 3, 4: 3, 5: 2, 6: 4, 7: 5}.items():
    merge[r, c] = 1
assert np.allclose((K[3] + K[4]) @ merge, K6[3]) and np.allclose((K[2] + K[5]) @ merge, K6[2])
macros["MatSixNode"] = body(K6, 6)
# recovery: gradient in each Q4 at every Gauss point, interface flux
dfull = np.r_[0, 0, d]
grads = {e: [np.linalg.solve(G_of(*p) @ X1, G_of(*p)) @ (L[e] @ dfull) for p in GP] for e in (1, 2)}
assert all(np.allclose(gv, [0, 1]) for e in grads for gv in grads[e])
jump = (Nc(-a) @ (L[3] @ dfull))[0]
assert np.isclose(jump, 0.5)

# ---------------------------------------------------------------- colored table of 6K
lines = [r"\begin{tabular}{c|*{8}{>{\centering\arraybackslash}p{2.5em}}}",
         r" & 1 & 2 & 3 & 4 & 5 & 6 & 7 & 8 \\ \hline"]
for r in range(8):
    cells = []
    for c in range(8):
        e1, e2, e3 = (int(round(6 * contrib[e][r, c])) for e in (1, 2, 3))
        bulk = e1 + e2
        if bulk and e3:
            col, txt = "StyleTintPurple", f"${bulk}{{+}}{e3}$".replace("+-", "-")
        elif e1:
            col, txt = "StyleTintBlue", f"${e1}$"
        elif e2:
            col, txt = "StyleTintOrange", f"${e2}$"
        elif e3:
            col, txt = "StyleTintRed", f"${e3}$"
        else:
            col, txt = None, r"$\color{StyleGray}0$"
        cells.append((f"\\cellcolor{{{col}}}" if col else "") + txt)
    lines.append(f"{r+1} & " + " & ".join(cells) + r" \\")
lines.append(r"\end{tabular}")
open(os.path.join(HERE, "q4_K_table_v2.tex"), "w").write("\n".join(lines) + "\n")

with open(os.path.join(HERE, "q4_mats_v2.tex"), "w") as fh:
    fh.write("% written by make_q4_handcalc_v2.py; do not edit by hand\n")
    for k_, v in macros.items():
        fh.write(f"\\newcommand{{\\{k_}}}{{{v}}}\n")
with open(os.path.join(HERE, "q4_handcalc_v2.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["quantity", "i", "j", "point", "value_or_x", "y_component"])
    w.writerows(rows_csv)

print("K^e x 6 =\n", np.round(Ke * 6, 9))
print("K^3 x 3 (interface, on d4 d3 d5 d6) =\n", np.round(Kc * 3, 9))
print("K x 6 =\n", np.round(K * 6, 9))
print("F =", F)
print("d_F (d3..d8) =", d)
for k_ in ("MatBtBA", "MatBtBSum"):
    print(k_, macros[k_])
