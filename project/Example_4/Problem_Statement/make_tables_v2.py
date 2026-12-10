"""
make_tables_v2.py
Purpose : Example 4 tables for the problem statement, generated from the CSV
          (never typed by hand, Academic_Style_Kit Writing.md Section 3).
            table_inputs_v2.tex  : all inputs, grouped (geometry and loading, rock,
                                   fracture), with sources
            table_derived_v2.tex : quantities derived from the inputs for each
                                   interface strength: onset jump delta^0 = sigma_s/K,
                                   failure jump delta^f = 2 G_c/sigma_s, cohesive zone
                                   length l_cz = E G_c / sigma_s^2 (Turon et al. 2007)
Tool    : Python (csv, math), LaTeX booktabs output
Inputs  : inputs_v2.csv
Outputs : table_inputs_v2.tex, table_derived_v2.tex
Change  : reads inputs_v2.csv (block-height label quoted; v1 split it at the commas)
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def tex_number(text):
    """1e13 -> $10^{13}$, 2e12 -> $2\\times10^{12}$; other text unchanged."""
    try:
        x = float(text)
    except ValueError:
        return text
    if "e" not in text.lower():
        return text
    exp = int(math.floor(math.log10(abs(x))))
    mant = x / 10 ** exp
    if abs(mant - 1.0) < 1e-12:
        return rf"$10^{{{exp}}}$"
    return rf"${mant:g}\times10^{{{exp}}}$"


def write_if_new(path, text):
    if os.path.exists(path):
        raise SystemExit(f"{os.path.basename(path)} exists; make a new version instead")
    with open(path, "w") as f:
        f.write(text)
    print("wrote", os.path.basename(path))


rows = list(csv.DictReader(open(os.path.join(HERE, "inputs_v2.csv"))))

# ---------------------------------------------------------------- inputs table
lines = [r"\begin{tabular}{@{}llrll@{}}", r"\toprule",
         r"\textbf{Quantity} & \textbf{Symbol} & \textbf{Value} & \textbf{Unit} & \textbf{Source} \\",
         r"\midrule"]
group = None
for r in rows:
    if r["group"] != group:
        if group is not None:
            lines.append(r"\midrule")
        group = r["group"]
        lines.append(rf"\multicolumn{{5}}{{@{{}}l}}{{\textbf{{{group}}}}} \\")
    lines.append(f"{r['parameter']} & {r['symbol']} & {tex_number(r['value'])} & "
                 f"{r['unit']} & {r['source']} \\\\")
lines += [r"\bottomrule", r"\end{tabular}", ""]
write_if_new(os.path.join(HERE, "table_inputs_v2.tex"), "\n".join(lines))

# ---------------------------------------------------------------- derived table
val = {r["symbol"]: r["value"] for r in rows}
E = float(val["$E$"]) * 1e9                  # Pa
K = float(val["$K$"])                        # Pa/m
Gc = float(val["$G_c$"])                     # J/m^2
strengths = [float(s) for s in val[r"$\sigma_s=N=T$"].split(",")]   # MPa

lines = [r"\begin{tabular}{@{}rrrrl@{}}", r"\toprule",
         r"$\sigma_s$ (MPa) & $\delta^0$ ($\mu$m) & $\delta^f$ ($\mu$m) & $\ell_{cz}$ (mm) & bilinear law \\",
         r"\midrule"]
for s in strengths:
    s_pa = s * 1e6
    d0 = s_pa / K * 1e6                      # um
    df = 2.0 * Gc / s_pa * 1e6               # um
    lcz = E * Gc / s_pa ** 2 * 1e3           # mm
    ok = "well posed" if df > d0 else r"$\delta^f<\delta^0$: brittle limit"
    lines.append(f"{s:.0f} & {d0:.1f} & {df:.1f} & {lcz:.1f} & {ok} \\\\")
lines += [r"\bottomrule", r"\end{tabular}", ""]
write_if_new(os.path.join(HERE, "table_derived_v2.tex"), "\n".join(lines))
