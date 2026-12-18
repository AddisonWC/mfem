#!/usr/bin/env python3
"""Format the two-material stress study with tau_1 = 1.

Usage: inclusion_table.py results.csv [exact|gmg] > table.tex
Requires booktabs, multirow and siunitx.
"""
import sys
from table_common import (ELEMENTS, iterations, kappa, material_runs, parameter,
                          stacked_tabular)


def main(path, aux="exact"):
    runs, grid = material_runs(path, "tau_inclusions")
    header = [r"\multicolumn{1}{c}{$\Sigma_h$} & $\dim\Sigma_h$ & "
              r"$\tau_2$ & $\kappa$ & PCG iters \\"]
    groups = []
    for element, label in ELEMENTS.items():
        rows = []
        sizes = {runs[element, t]["n_sigma"] for (t,) in grid}
        if len(sizes) != 1:
            sys.exit(f"stress dimension changed during the {element} sweep")
        dimension = rf"\num[group-separator={{,}}]{{{sizes.pop()}}}"
        for (tau,) in grid:
            row = runs[element, tau]
            base = [float(x) for x in row["compliance"].split()]
            if base != [1, 0, 0, 0, 1, 0, 0, 0, 1] or row["aux"] != aux:
                sys.exit(f"inconsistent stress run for {element}, tau_2 = {tau}")
            cond = kappa(row)
            # Extreme GMG estimates vary slightly with the Lanczos start.
            if float(row["kappa"]) >= 1000:
                cond = rf"\num{{{float(row['kappa']):.2e}}}"
            rows.append(["", parameter(tau), cond, iterations(row)])
        rows[0][0] = rf"\multirow{{{len(rows)}}}{{*}}{{{dimension}}}"
        groups.append((label, rows))
    print(stacked_tabular("c|ccc", header, groups, rotate_labels=False))


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(*sys.argv[1:])
