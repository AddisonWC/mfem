#!/usr/bin/env python3
"""Format the tau -> 0 runs (results.csv) as a LaTeX tabular: compliance
A = tau I, exact auxiliary solves, condition number and PCG iterations for
each tau.

Usage: tau_table.py results.csv > tau_table.tex

Edit the lists below to change labels, order, or formatting. The output needs
booktabs, multirow, and (for rotated labels) graphicx.
"""
import sys
from table_common import iterations, kappa, levels, load_runs, nx, \
    stacked_tabular

# Sub-tables, top to bottom: (element key in the CSV, label to the left).
SUBTABLES = [
    ("jm", r"Johnson--Mercier"),
    ("aw", r"Arnold--Winther"),
    ("hz", r"Hu--Zhang"),
]
# Rotate the sub-table labels by 90 degrees (False: horizontal labels).
ROTATE_SUBTABLE_LABELS = True

# Leading column: (header, alignment).
NX_COLUMN = (r"$n_x$", "r")
# Column groups, left to right: (tau, group header).
TAUS = [
    (1.0, r"$\tau = 1$"),
    (1e-1, r"$\tau = 10^{-1}$"),
    (1e-2, r"$\tau = 10^{-2}$"),
    (1e-3, r"$\tau = 10^{-3}$"),
    (1e-4, r"$\tau = 10^{-4}$"),
]
# Sub-columns within each group: (header, alignment, cell from a CSV row).
SUBCOLUMNS = [
    (r"$\kappa$", "c", kappa),
    (r"iters", "c", iterations),
]


def main(path):
    runs = load_runs(path)
    subtables = []
    for element, label in SUBTABLES:
        rows = []
        for level in levels(runs, element, "exact"):
            group = [runs[(element, "exact", level, tau)] for tau, _ in TAUS]
            rows.append([nx(group[0])] +
                        [cell(row) for row in group for _, _, cell in SUBCOLUMNS])
        subtables.append((label, rows))

    width = len(SUBCOLUMNS)
    groups = []
    for i, (_, header) in enumerate(TAUS):
        align = "c|" if i + 1 < len(TAUS) else "c"
        groups.append(rf"\multicolumn{{{width}}}{{{align}}}{{{header}}}")
    header = [" & & " + " & ".join(groups) + r" \\",
              " & " + NX_COLUMN[0] + " & " +
              " & ".join(c[0] for _ in TAUS for c in SUBCOLUMNS) + r" \\"]
    group_spec = "".join(c[1] for c in SUBCOLUMNS)
    colspec = NX_COLUMN[1] + ("|" + group_spec) * len(TAUS)
    print(stacked_tabular(colspec, header, subtables, ROTATE_SUBTABLE_LABELS))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
