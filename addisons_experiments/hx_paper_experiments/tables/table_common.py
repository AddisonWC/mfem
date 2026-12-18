"""Shared reading and formatting for the hx_paper LaTeX tables."""
import csv
from itertools import product
import math
import sys


SIGMA_HEADER = r"{$\dim\Sigma_h$}"
SIGMA_COLSPEC = "S[table-format=6.0, group-separator={,}, group-minimum-digits=4]"
ELEMENTS = {"jm": "Johnson--Mercier", "aw": "Arnold--Winther", "hz": "Hu--Zhang"}


def material_runs(path, *parameters):
    """Read a complete grid of material parameters for each stress element."""
    runs = {}
    axes = [set() for _ in parameters]
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            values = tuple(float(row[p]) for p in parameters)
            key = (row["element"], *values)
            if key in runs or key[0] not in ELEMENTS:
                sys.exit(f"duplicate or unexpected run: {key}")
            runs[key] = row
            for axis, value in zip(axes, values):
                axis.add(value)
    grid = list(product(*(sorted(axis) for axis in axes)))
    if not runs or len(runs) != len(ELEMENTS)*len(grid):
        sys.exit("incomplete material study")
    return runs, grid


def parameter(x):
    """Typeset powers of ten in the material tables."""
    if x > 0 and x not in (1, 10):
        n = round(math.log10(x))
        if x == 10.0**n:
            return rf"$10^{{{n}}}$"
    return "$" + f"{x:g}" + "$"


def load_runs(path):
    """Rows of results.csv keyed by (element, aux, refinements, tau)."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    runs = {}
    for r in rows:
        A = [float(c) for c in r["compliance"].split()]
        if any(A[i] != (A[0] if i in (0, 4, 8) else 0.0) for i in range(9)):
            sys.exit(f"compliance {r['compliance']} is not a multiple of I")
        runs[(r["element"], r["aux"], int(r["refinements"]), A[0])] = r
    return runs


def nx(row):
    # The meshes are nx x nx squares, two triangles each.
    return str(round(math.sqrt(int(row["ne"]) / 2)))


def kappa(row):
    return f"{float(row['kappa']):.2f}"


def iterations(row):
    # Mark runs where PCG hit its iteration limit.
    return row["pcg_its"] + ("" if row["pcg_converged"] == "1" else r"$^\dagger$")


def ratio(row, numerator):
    return f"{int(row[numerator]) / int(row['n_sigma']):.2f}"


def stacked_tabular(colspec, header_lines, subtables, rotate_labels, padding=""):
    """A tabular of vertically stacked sub-tables, each labeled on the left.

    subtables: list of (label, rows), rows being lists of cell strings.
    padding: optional LaTeX spacing above and below each block of rows."""
    lines = [r"\begin{tabular}{l" + colspec + "}", r"\toprule"] + header_lines
    for index, (label, rows) in enumerate(subtables):
        lines.append((padding if index else "") + r"\midrule" + padding)
        if rotate_labels:
            label = r"\rotatebox[origin=c]{90}{" + label + "}"
        for i, cells in enumerate(rows):
            first = rf"\multirow{{{len(rows)}}}{{*}}{{{label}}}" if i == 0 else ""
            lines.append(first + " & " + " & ".join(cells) + r" \\")
    lines += [padding + r"\bottomrule", r"\end{tabular}"]
    return "\n".join(lines)


def levels(runs, element, aux):
    found = sorted({k[2] for k in runs if k[0] == element and k[1] == aux})
    if not found:
        sys.exit(f"no {aux} runs for element {element}")
    return found
