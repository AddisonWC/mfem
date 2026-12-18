"""Draw the fitted cantilever mesh and its two materials as a vector PDF."""

import argparse
from pathlib import Path

import cairo

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("-o", "--output", required=True)
parser.add_argument("-m", "--mesh", type=Path,
                    default=Path(__file__).with_name("cantilever-coarse.mesh"))
args = parser.parse_args()

mesh = args.mesh.read_text().splitlines()
vertices = mesh[mesh.index("vertices") + 3:]
points = [(3 + 360*x, 363 - 360*y) for x, y in
          (map(float, line.split()) for line in vertices if line.strip())]
surface = cairo.PDFSurface(args.output, 1086, 366)
ctx = cairo.Context(surface)
colors = {1: (0.54, 0.7, 0.88), 2: (1, 0.82, 0.62)}
edges = {}
start = mesh.index("elements") + 2
for line in mesh[start:start + int(mesh[start-1])]:
    attr, _, a, b, c = map(int, line.split())
    ctx.move_to(*points[a])
    ctx.line_to(*points[b])
    ctx.line_to(*points[c])
    ctx.close_path()
    ctx.set_source_rgb(*colors[attr])
    ctx.fill()
    for edge in [(a, b), (a, c), (b, c)]:
        edges.setdefault(tuple(sorted(edge)), []).append(attr)

# Draw the exterior and the material interface over the interior edges.
ctx.set_source_rgb(0.1, 0.19, 0.29)
for boundary, width in [(False, 0.27), (True, 1.1)]:
    ctx.set_line_width(width)
    for (a, b), attrs in edges.items():
        if (len(attrs) == 1 or attrs[0] != attrs[1]) == boundary:
            ctx.move_to(*points[a])
            ctx.line_to(*points[b])
    ctx.stroke()
surface.finish()
