"""Convert a merged paper CSV to the corresponding LaTeX tabular."""

import csv
import math
import sys

ELEMENTS = {"jm": "Johnson--Mercier", "aw": "Arnold--Winther", "hz": "Hu--Zhang"}


def index(rows, *fields):
    """Index a complete parameter grid in element order, then numeric order."""
    data = {}
    axes = [set() for _ in fields]
    for row in rows:
        params = tuple(row[f] if f == "aux" else float(row[f]) for f in fields)
        key = (row["element"], *params)
        if key[0] not in ELEMENTS or key in data:
            sys.exit(f"Unexpected or duplicate run {key}")
        data[key] = row
        for axis, x in zip(axes, params):
            axis.add(x)
    size = len(ELEMENTS)
    for axis in axes:
        size *= len(axis)
    if not data or len(data) != size:
        sys.exit("Incomplete parameter grid")
    return (data, *(sorted(axis) for axis in axes))


def parameter(x):
    if x > 0 and x != 1:
        n = round(math.log10(x))
        if x == 10**n:
            return rf"10^{{{n}}}"
    return f"{x:g}"


def line(*cells):
    print(" & ".join(map(str, cells)) + r" \\")


def start(columns):
    print(r"\begin{tabular}{" + columns + "}")
    print(r"\toprule")


def group(label, rows, rotate=True, pad=""):
    print(r"\midrule" + pad)
    if rotate:
        label = rf"\rotatebox[origin=c]{{90}}{{{label}}}"
    for i, row in enumerate(rows):
        line(rf"\multirow{{{len(rows)}}}{{*}}{{{label}}}" if i == 0 else "", *row)
    print(pad, end="")


def pcg(row):
    return f"{float(row['kappa']):.2f}", row["pcg_its"]


def square(rows, compare):
    data, solvers, sizes, taus = index(rows, "aux", "ne", "tau")
    if compare:
        if solvers != ["exact", "gmg"] or taus != [1]:
            sys.exit("Expected both auxiliary solvers at tau = 1")
        start("lr|cc|cc|S[table-format=6.0, group-separator={,}, group-minimum-digits=4]cc")
        print(r"& & \multicolumn{2}{c|}{exact inverse} & \multicolumn{2}{c|}{multigrid}\\")
        line("", "$n_x$", *([r"$\kappa$", "iters"] * 2), r"{$\dim\Sigma_h$}",
             r"$\dim S_h/\dim\Sigma_h$", r"$\dim Q_h/\dim\Sigma_h$")
    else:
        start("lr" + "|cc" * len(taus))
        line(" &", *(rf"\multicolumn{{2}}{{{align}}}{{$\tau = {parameter(t)}$}}"
                       for t, align in zip(taus, ["c|"] * (len(taus)-1) + ["c"])))
        line("", "$n_x$", *([r"$\kappa$", "iters"] * len(taus)))
    for e, label in ELEMENTS.items():
        block = []
        for ne in sizes:
            cells = [round(math.sqrt(ne / 2))]
            for solver in solvers:
                for tau in taus:
                    cells.extend(pcg(data[e, solver, ne, tau]))
            if compare:
                r = data[e, "exact", ne, 1]
                n = int(r["n_sigma"])
                cells.extend([n, f"{int(r['n_s'])/n:.2f}", f"{int(r['n_q'])/n:.2f}"])
            block.append(cells)
        group(label, block, pad=r"\addlinespace[3pt]" if compare else "")


def disc(rows):
    data, taus = index(rows, "tau_inclusions")
    start("lc|ccc")
    line(r"\multicolumn{1}{c}{$\Sigma_h$}", r"$\dim\Sigma_h$", r"$\tau_2$",
         r"$\kappa$", "PCG iters")
    for e, label in ELEMENTS.items():
        block = [["", f"${parameter(t)}$", *pcg(data[e, t])] for t in taus]
        n = data[e, taus[0]]["n_sigma"]
        block[0][0] = rf"\multirow{{{len(taus)}}}{{*}}{{\num[group-separator={{,}}]{{{n}}}}}"
        group(label, block, rotate=False)


def elasticity(rows):
    data, first, second = index(rows, "lambda", "lambda_inclusions")
    start("cc|ccc")
    line(" &", r"\multicolumn{3}{c}{MINRES iterations}")
    line(r"$\lambda_1$", r"$\lambda_2$", *ELEMENTS.values())
    for a in first:
        print(r"\midrule")
        for b in second:
            line(f"${parameter(a)}$", f"${parameter(b)}$",
                 *(data[e, a, b]["iterations"] for e in ELEMENTS))


if __name__ == "__main__":
    name, path = sys.argv[1:]
    with open(path) as source:
        rows = list(csv.DictReader(source))
    if name != "multigrid_table" and any(r["aux"] != "gmg" for r in rows):
        sys.exit("Expected multigrid auxiliary solvers")
    if name in ("multigrid_table", "tau_table"):
        square(rows, name == "multigrid_table")
    elif name == "disc_table":
        disc(rows)
    elif name == "elasticity_table":
        elasticity(rows)
    else:
        sys.exit(f"Unknown table {name}")
    print(r"\bottomrule")
    print(r"\end{tabular}")
