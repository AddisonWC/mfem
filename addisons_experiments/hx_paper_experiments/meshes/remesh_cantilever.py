"""Remesh the cantilever interior, preserving the fitted interface and boundary."""

import argparse
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay, cKDTree


def outline(triangles):
    edges = triangles[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
    edges, count = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    return edges[count == 1]


def inside(points, segments):
    """Odd crossing rule for a horizontal ray from each point."""
    mask = np.zeros(len(points), dtype=bool)
    x, y = points.T
    for (x1, y1), (x2, y2) in segments:
        if y1 != y2:
            mask ^= ((y1 > y) != (y2 > y)) & (x < x1 + (y-y1)*(x2-x1)/(y2-y1))
    return mask


def remesh(h, output):
    lines = Path(__file__).with_name("cantilever-coarse.mesh").read_text().splitlines()

    def section(name, dtype, skip=2):
        start = lines.index(name)
        end = start + skip + int(lines[start + 1])
        return np.array([row.split() for row in lines[start + skip:end]], dtype=dtype)

    xy = section("vertices", float, 3)
    cells = section("elements", int)
    boundary = section("boundary", int)
    exterior = outline(cells[:, 2:])
    interface = outline(cells[cells[:, 0] == 2, 2:])
    fixed = np.unique(np.vstack((exterior, interface)))
    points = xy[fixed]

    # Offset the triangular lattice to avoid short edges near the fixed vertices.
    grid = np.array([[(i + 0.5*(j % 2) + 0.22)*h, (j + 0.31)*h*np.sqrt(0.75)]
                     for j in range(int(1.2/h)+1) for i in range(int(3/h)+1)])
    far = cKDTree(points).query(grid)[0] > 0.58*h
    points = np.vstack((points, grid[inside(grid, xy[exterior]) & far]))

    for _ in range(30):
        triangles = Delaunay(points).simplices
        centers = points[triangles].mean(axis=1)
        triangles = triangles[inside(centers, xy[exterior])]
        material = inside(points[triangles].mean(axis=1), xy[interface]).astype(int) + 1
        for region, edges in [(triangles, exterior), (triangles[material == 2], interface)]:
            actual = outline(region)
            if actual.max() >= len(fixed) or not np.array_equal(fixed[actual], edges):
                raise ValueError("The chosen size changes a protected edge")

        # Add well-separated circumcenters for triangles with angles below 24 degrees.
        vertices = points[triangles]
        lengths = np.linalg.norm(vertices - np.roll(vertices, 1, axis=1), axis=2)
        a, b, c = np.sort(lengths, axis=1).T
        bad = (b*b + c*c - a*a)/(2*b*c) > np.cos(np.deg2rad(24))
        if not bad.any():
            break
        p, q, r = vertices[bad].transpose(1, 0, 2)
        d = np.stack((q-p, r-p), axis=1)
        candidates = p + np.linalg.solve(2*d, (d**2).sum(axis=2)[..., None])[:, :, 0]
        ok = inside(candidates, xy[exterior]) & (cKDTree(points).query(candidates)[0] > 0.012)
        keep = np.ones(len(candidates), dtype=bool)
        for i, j in sorted(cKDTree(candidates).query_pairs(0.017)):
            if keep[i]:
                keep[j] = False
        if not (ok & keep).any():
            break
        points = np.vstack((points, candidates[ok & keep]))
    else:
        raise RuntimeError("Mesh refinement did not settle")

    ids = {v: i for i, v in enumerate(fixed)}
    with output.open("w") as f:
        print("MFEM mesh v1.0\n\ndimension\n2\n\nelements", len(triangles), sep="\n", file=f)
        for attr, cell in zip(material, triangles):
            print(attr, 2, *cell, file=f)
        print("\nboundary", len(boundary), sep="\n", file=f)
        for attr, kind, u, v in boundary:
            print(attr, kind, ids[u], ids[v], file=f)
        print("\nvertices", len(points), 2, sep="\n", file=f)
        for x, y in points:
            print(x, y, file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-o", "--output", type=Path, required=True)
    parser.add_argument("--size", type=float, default=0.05)
    args = parser.parse_args()
    if not 0 < args.size < np.inf:
        parser.error("Expected a positive finite mesh size")
    remesh(args.size, args.output)
