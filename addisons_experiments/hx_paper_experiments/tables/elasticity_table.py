#!/usr/bin/env python3
"""Format MINRES iterations for the two-material beam.

Usage: elasticity_table.py results.csv [exact|gmg] > elasticity_table.tex
Requires booktabs.
"""
import sys
from table_common import ELEMENTS, material_runs, parameter


def main(path, aux="exact"):
    runs, grid = material_runs(path, "lambda", "lambda_inclusions")
    lines = [r"\begin{tabular}{cc|ccc}", r"\toprule",
             r" & & \multicolumn{3}{c}{MINRES iterations} \\",
             r"$\lambda_1$ & $\lambda_2$ & " + " & ".join(ELEMENTS.values()) + r" \\",
             r"\midrule"]
    previous = None
    for a, b in grid:
        if previous is not None and a != previous:
            lines.append(r"\midrule")
        cells = [parameter(a), parameter(b)]
        for element in ELEMENTS:
            row = runs[element, a, b]
            if (row["converged"] != "1" or float(row["mu"]) != 1
                    or row["aux"] != aux):
                sys.exit(f"unexpected elasticity result for {element}, lambda = {a}, {b}")
            cells.append(row["iterations"])
        lines.append(" & ".join(cells) + r" \\")
        previous = a
    lines.extend([r"\bottomrule", r"\end{tabular}"])
    print("\n".join(lines))


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(*sys.argv[1:])
