#!/usr/bin/env python3
"""Format the cantilever runs (results.csv) as a LaTeX tabular: one row per
stress space, exact auxiliary solves on the unrefined mesh.

Usage: cantilever_table.py results.csv > cantilever_table.tex

Edit the lists below to change labels, order, or formatting. The output needs
booktabs and siunitx.
"""
import sys
from table_common import SIGMA_COLSPEC, SIGMA_HEADER, iterations, kappa, load_runs

# Rows, top to bottom: (element key in the CSV, row label).
ROWS = [
    ("jm", r"Johnson--Mercier"),
    ("aw", r"Arnold--Winther"),
    ("hz", r"Hu--Zhang"),
]
# Header of the row-label column.
ROW_HEADER = r"\multicolumn{1}{c}{$\Sigma_h$}"
# Compliance A = TAU I and refinement level used for every run in this table.
TAU = 1.0
REFINEMENTS = 0

# Columns, left to right: (header, alignment, cell from a CSV row).
COLUMNS = [
    (r"iters", "c", iterations),
    (r"$\kappa$", "c", kappa),
    (SIGMA_HEADER, SIGMA_COLSPEC, lambda row: row["n_sigma"]),
]


def main(path):
    runs = load_runs(path)
    lines = [r"\begin{tabular}{l" + "".join(c[1] for c in COLUMNS) + "}",
             r"\toprule",
             ROW_HEADER + " & " + " & ".join(c[0] for c in COLUMNS) + r" \\",
             r"\midrule"]
    for element, label in ROWS:
        row = runs[(element, "exact", REFINEMENTS, TAU)]
        lines.append(label + " & " + " & ".join(cell(row) for _, _, cell in COLUMNS)
                     + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    print("\n".join(lines))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
