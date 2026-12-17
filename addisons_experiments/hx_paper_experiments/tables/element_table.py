#!/usr/bin/env python3
"""Format the element comparison runs (results.csv) as a LaTeX tabular.

Usage: element_table.py results.csv > element_table.tex

Edit SUBTABLES, GROUP_HEADER and COLUMNS to change labels, order, or formatting.
The output needs booktabs, siunitx, multirow, and (for rotated labels) graphicx.
"""
import sys
from table_common import (SIGMA_COLSPEC, SIGMA_HEADER, iterations, kappa, levels,
                          load_runs, nx, ratio, stacked_tabular)

# Sub-tables, top to bottom: (element key in the CSV, label to the left).
SUBTABLES = [
    ("jm", r"Johnson--Mercier"),
    ("aw", r"Arnold--Winther"),
    ("hz", r"Hu--Zhang"),
]
# Rotate the sub-table labels by 90 degrees (False: horizontal labels).
ROTATE_SUBTABLE_LABELS = True
# Compliance A = TAU I used for every run in this table.
TAU = 1.0

GROUP_HEADER = (r"& & \multicolumn{2}{c|}{exact inverse} & "
                r"\multicolumn{2}{c|}{multigrid}\\")
# Columns, left to right: (header, alignment, cell). Each cell function gets
# the exact-solve and multigrid CSV rows (dicts of strings) for one level.
COLUMNS = [
    (r"$n_x$", "r|", lambda exact, gmg: nx(exact)),
    (r"$\kappa$", "c", lambda exact, gmg: kappa(exact)),
    (r"iters", "c|", lambda exact, gmg: iterations(exact)),
    (r"$\kappa$", "c", lambda exact, gmg: kappa(gmg)),
    (r"iters", "c|", lambda exact, gmg: iterations(gmg)),
    (SIGMA_HEADER, SIGMA_COLSPEC, lambda exact, gmg: exact["n_sigma"]),
    (r"$\dim S_h/\dim\Sigma_h$", "c", lambda exact, gmg: ratio(exact, "n_s")),
    (r"$\dim Q_h/\dim\Sigma_h$", "c", lambda exact, gmg: ratio(exact, "n_q")),
]


def main(path):
    runs = load_runs(path)
    subtables = []
    for element, label in SUBTABLES:
        rows = []
        for level in levels(runs, element, "exact"):
            exact = runs[(element, "exact", level, TAU)]
            gmg = runs[(element, "gmg", level, TAU)]
            for key in ("n_sigma", "n_s", "n_q"):
                if exact[key] != gmg[key]:
                    sys.exit(f"{element} level {level}: {key} differs between runs")
            rows.append([cell(exact, gmg) for _, _, cell in COLUMNS])
        subtables.append((label, rows))
    header = [GROUP_HEADER, " & " + " & ".join(c[0] for c in COLUMNS) + r" \\"]
    print(stacked_tabular("".join(c[1] for c in COLUMNS), header, subtables,
                          ROTATE_SUBTABLE_LABELS, padding=r"\addlinespace[3pt]"))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
