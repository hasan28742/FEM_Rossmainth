"""
make_tables_v2.py
Purpose : LaTeX tables for the Example 3 problem statement (TBC thermal shock).
Tool    : Python (csv to booktabs .tex), per Academic_Style_Kit Writing.md, Section 3
Inputs  : layers_v1.csv, interface_v1.csv (this folder)
Outputs : layers_table_v2.tex, interface_table_v2.tex (this folder)
Change vs v1: numbers written as 1.0e4 in the CSV are typeset as powers of ten
Notes   : the layer E and nu come from Krishnasamy et al. (2019); thickness, alpha,
          k, rho, c from Kahraman and Taymaz (2012), whose own E column has unit
          errors (18 GPa for a Ni alloy) and is not used.
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent


def refuse_overwrite(path):
    if path.exists():
        raise SystemExit(f"{path.name} exists; make a new version instead")


def fmt(x):
    v = float(x)
    if "e" in x.lower() or abs(v) >= 1e5:
        m, e = f"{v:.1e}".split("e")
        return rf"${m}\times10^{{{int(e)}}}$"
    return x


def layers():
    rows = list(csv.DictReader(open(HERE / "layers_v1.csv")))
    out = HERE / "layers_table_v2.tex"
    refuse_overwrite(out)
    head = (r"\textbf{Layer} & $\bm{H}$ ($\mu$m) & $\bm{E}$ (GPa) & $\bm{\nu}$ & "
            r"$\bm{\alpha}$ ($10^{-6}$/K) & $\bm{k}$ (W/mK) & $\bm{\rho}$ (kg/m$^3$) & "
            r"$\bm{c}$ (J/kgK)\\")
    lines = [r"\begin{tabular}{lrrrrrrr}", r"\toprule", head, r"\midrule"]
    for r in rows:
        lines.append(" & ".join([r["layer"], r["H_um"], r["E_GPa"], r["nu"],
                                 r["alpha_1e-6_per_K"], r["k_W_per_mK"],
                                 r["rho_kg_per_m3"], r["c_J_per_kgK"]]) + r"\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    out.write_text("\n".join(lines) + "\n")


def interface():
    rows = list(csv.DictReader(open(HERE / "interface_v1.csv")))
    out = HERE / "interface_table_v2.tex"
    refuse_overwrite(out)
    lines = [r"\begin{tabular}{llrll}", r"\toprule",
             r"\textbf{Parameter} & \textbf{Symbol} & \textbf{Value} & \textbf{Unit} & \textbf{Source}\\",
             r"\midrule"]
    for r in rows:
        src = r"\textit{assumed}" if r["source"] == "assumed" else rf"\citet{{{r['source']}}}"
        name = r["parameter"].replace("gamma = 4", r"$\gamma=4$")
        lines.append(f"{name} & ${r['symbol_tex']}$ & {fmt(r['value'])} & {r['unit_tex']} & {src}" + r"\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    out.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    layers()
    interface()
    print("wrote layers_table_v2.tex, interface_table_v2.tex")
