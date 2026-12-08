#!/usr/bin/env python3
"""Conforming Hex8 or Hex8/Prism6 box mesh; no hidden cell conversion."""
from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

FACES = {
    5: ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)),
    6: ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
}
NAMES = ("x_min", "x_max", "y_min", "y_max", "z_min", "z_max")


def box(kind: str, subdivisions: int):
    if kind not in {"hex", "mixed"} or subdivisions < 1:
        raise ValueError("kind must be hex/mixed and subdivisions positive")
    n = subdivisions
    coordinates = [(i / n, j / n, k / n) for k in range(n + 1) for j in range(n + 1) for i in range(2 * n + 1)]
    vertex = lambda i, j, k: (k * (n + 1) + j) * (2 * n + 1) + i
    cells = []
    for k in range(n):
        for j in range(n):
            for i in range(2 * n):
                if kind == "mixed" and i >= n:
                    for triangle in (((i, j), (i + 1, j), (i, j + 1)), ((i + 1, j), (i + 1, j + 1), (i, j + 1))):
                        cells.append((6, 12, tuple(vertex(a, b, z) for z in (k, k + 1) for a, b in triangle)))
                else:
                    cells.append((5, 11, tuple(vertex(i + a, j + b, k + c) for a, b, c in
                                              ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
                                               (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)))))
    incident = defaultdict(list)
    for cell_index, (cell_type, _, nodes) in enumerate(cells):
        for face in FACES[cell_type]:
            oriented = tuple(nodes[a] for a in face)
            incident[tuple(sorted(oriented))].append((cell_index, oriented))
    boundary = []
    for entries in incident.values():
        if len(entries) == 2:
            continue
        if len(entries) != 1:
            raise AssertionError("nonmanifold generated mesh")
        cell, nodes = entries[0]
        tag = None
        for axis, end, candidate in ((0, 0, 1), (0, 2, 2), (1, 0, 3), (1, 1, 4), (2, 0, 5), (2, 1, 6)):
            if all(abs(coordinates[a][axis] - end) < 1e-13 for a in nodes):
                tag = candidate
                break
        if tag is None:
            raise AssertionError("unmatched internal facet in generated mesh")
        boundary.append((2 if len(nodes) == 3 else 3, tag, nodes, cell))
    return coordinates, cells, boundary


def write_mesh(path: Path, kind: str = "mixed", subdivisions: int = 2, version: str = "2.2", warp: float = 0.):
    coordinates, cells, boundary = box(kind, subdivisions)
    coordinates = [(x, y, z * (1 + warp * x)) for x, y, z in coordinates]
    # IDs intentionally exceed 2^53: the native path and VTK identity arrays
    # must preserve integers instead of routing imported IDs through doubles.
    ids = [9_007_199_254_740_993 + 7 * i for i in range(len(coordinates))]
    elements = [(cell_type, tag, nodes) for cell_type, tag, nodes, _ in boundary] + cells
    groups = sorted({(2 if cell_type in (2, 3) else 3, tag) for cell_type, tag, _ in elements})
    lines = ["$MeshFormat", f"{version} 0 8", "$EndMeshFormat", "$PhysicalNames", str(len(groups))]
    for dimension, tag in groups:
        name = NAMES[tag - 1] if dimension == 2 else ("hex" if tag == 11 else "prism")
        lines.append(f'{dimension} {tag} "{name}"')
    lines.append("$EndPhysicalNames")
    if version == "4.1":
        surfaces = [g for g in groups if g[0] == 2]
        volumes = [g for g in groups if g[0] == 3]
        lines += ["$Entities", f"0 0 {len(surfaces)} {len(volumes)}"]
        for dimension, tag in surfaces + volumes:
            used = {a for cell_type, physical, nodes in elements if physical == tag and (2 if cell_type in (2, 3) else 3) == dimension for a in nodes}
            lower = [min(coordinates[a][d] for a in used) for d in range(3)]
            upper = [max(coordinates[a][d] for a in used) for d in range(3)]
            lines.append(f"{tag} " + " ".join(format(v, ".17g") for v in lower + upper) + f" 1 {tag} 0")
        lines += ["$EndEntities", "$Nodes", f"1 {len(ids)} {min(ids)} {max(ids)}", f"3 11 0 {len(ids)}"]
        lines += [str(i) for i in ids]
        lines += [" ".join(format(v, ".17g") for v in x) for x in coordinates]
    elif version == "2.2":
        lines += ["$Nodes", str(len(ids))]
        lines += [f"{i} " + " ".join(format(v, ".17g") for v in x) for i, x in zip(ids, coordinates)]
    else:
        raise ValueError("only Gmsh 2.2/4.1 ASCII are generated")
    lines += ["$EndNodes", "$Elements"]
    if version == "2.2":
        lines.append(str(len(elements)))
        for i, (cell_type, tag, nodes) in enumerate(elements, 1):
            lines.append(f"{i} {cell_type} 2 {tag} {tag} " + " ".join(str(ids[a]) for a in nodes))
    else:
        blocks = defaultdict(list)
        for i, (cell_type, tag, nodes) in enumerate(elements, 1):
            blocks[(2 if cell_type in (2, 3) else 3, tag, cell_type)].append((i, nodes))
        lines.append(f"{len(blocks)} {len(elements)} 1 {len(elements)}")
        for (dimension, tag, cell_type), entries in sorted(blocks.items()):
            lines.append(f"{dimension} {tag} {cell_type} {len(entries)}")
            lines += [f"{i} " + " ".join(str(ids[a]) for a in nodes) for i, nodes in entries]
    lines += ["$EndElements", ""]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines), encoding="utf-8")
    return coordinates, cells, boundary, ids


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kind", choices=("hex", "mixed"), default="mixed")
    parser.add_argument("--subdivisions", type=int, default=2)
    parser.add_argument("--version", choices=("2.2", "4.1"), default="2.2")
    parser.add_argument("--warp", type=float, default=0., help="map z to z*(1+warp*x), retaining the volume cells")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    coordinates, cells, boundary, _ = write_mesh(args.output, args.kind, args.subdivisions, args.version, args.warp)
    print(f"points={len(coordinates)} cells={len(cells)} boundary_faces={len(boundary)}")


if __name__ == "__main__":
    main()
