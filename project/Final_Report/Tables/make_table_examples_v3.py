"""make_table_examples_v3.py

Purpose : write Table 1 of the report (the four MOOSE examples: interface data, mesh, and the
          check against a reference) from examples_v3.csv.
Tool    : Python 3, csv module (no other dependencies).
Inputs  : examples_v3.csv (examples_v2.csv without the "problem" column; values from the
          example INDEX.md files: ../../Example_1_2/Example_1_MMB,
          ../../Example_1_2/Example_2_Coated_Particle, ../../Example_3/Final/README.md,
          ../../Example_4/INDEX.md).
Outputs : table_examples_v3.tex (booktabs tabularx body, \\input by the report).
Changes : v3 drops the "Problem and loading" column (the report text describes each problem),
          so every row fits on one or two lines. v2 narrowed the fixed columns.
"""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(HERE / "examples_v3.csv", newline="")))

lines = [
    r"\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}p{0.17\textwidth}"
    r">{\raggedright\arraybackslash}X"
    r">{\raggedright\arraybackslash}p{0.15\textwidth}>{\raggedright\arraybackslash}p{0.23\textwidth}@{}}",
    r"\toprule",
    r"\textbf{Example} & \textbf{Interface} $\Gc$ & \textbf{Mesh} & \textbf{Check} \\",
    r"\midrule",
]
for r in rows:
    lines.append(" & ".join(r[k] for k in ("example", "interface", "mesh", "check")) + r" \\")
lines += [r"\bottomrule", r"\end{tabularx}"]
(HERE / "table_examples_v3.tex").write_text("\n".join(lines) + "\n")
print("wrote table_examples_v3.tex")
