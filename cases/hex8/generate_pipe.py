#!/usr/bin/env python3
"""Extrude a conforming square core and concentric quad rings along +z, in metres."""
import argparse
import math
from pathlib import Path

RADIUS = 0.005
LENGTH = 0.020


def section(refinement):
    """Return points, counterclockwise quads and a counterclockwise wall loop."""
    n = 2 * refinement
    half = 0.43 * RADIUS
    points = [(half * (2 * i / n - 1), half * (2 * j / n - 1))
              for j in range(n + 1) for i in range(n + 1)]

    def node(i, j):
        return j * (n + 1) + i

    quads = [(node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1))
             for j in range(n) for i in range(n)]
    # Keep the square corners at 45 degrees to both axes. Each corner belongs
    # to just one side of this loop, with no polar singularity on the axis.
    core = ([node(i, 0) for i in range(n)] + [node(n, j) for j in range(n)]
            + [node(n - i, n) for i in range(n)] + [node(0, n - j) for j in range(n)])
    prev = core
    for layer in range(1, refinement + 1):
        alpha = layer / refinement
        ring = []
        for k, source in enumerate(core):
            theta = math.pi * (-0.75 + 2 * k / len(core))
            x, y = points[source]
            ring.append(len(points))
            points.append(((1 - alpha) * x + alpha * RADIUS * math.cos(theta),
                           (1 - alpha) * y + alpha * RADIUS * math.sin(theta)))
        quads.extend((prev[k - 1], ring[k - 1], ring[k], prev[k]) for k in range(len(core)))
        prev = ring
    return points, quads, prev


def write_mesh(output, refinement):
    if refinement < 1:
        raise ValueError("refinement must be a positive integer")
    points, quads, wall = section(refinement)
    nz = 8 * refinement
    size = len(points)
    count = nz * len(quads)
    faces = 2 * len(quads) + nz * len(wall)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="ascii") as f:
        f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n4\n'
                '2 1 "inlet"\n2 2 "outlet"\n2 3 "wall"\n3 10 "fluid"\n$EndPhysicalNames\n')
        f.write(f"$Nodes\n{size * (nz + 1)}\n")
        for k in range(nz + 1):
            for i, (x, y) in enumerate(points, 1):
                f.write(f"{k * size + i} {x:.17g} {y:.17g} {LENGTH * k / nz:.17g}\n")
        f.write(f"$EndNodes\n$Elements\n{count + faces}\n")
        index = 0

        def emit(kind, tag, nodes):
            nonlocal index
            index += 1
            f.write(f"{index} {kind} 2 {tag} {tag} " + " ".join(str(i + 1) for i in nodes) + "\n")

        for quad in quads:
            emit(3, 1, reversed(quad))
            emit(3, 2, (nz * size + i for i in quad))
        for k in range(nz):
            for i in range(len(wall)):
                a, b = k * size + wall[i - 1], k * size + wall[i]
                emit(3, 3, (a, b, b + size, a + size))
            for quad in quads:
                emit(5, 10, (z * size + i for z in (k, k + 1) for i in quad))
        f.write("$EndElements\n")
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("pipe.msh"))
    parser.add_argument("--refinement", type=int, default=2, help="m >= 1 gives 96*m^3 Hex8 cells")
    args = parser.parse_args()
    cells = write_mesh(args.output, args.refinement)
    print(f"{args.output}: {cells} Hex8, radius={RADIUS:g} m, length={LENGTH:g} m")
