"""Unit cube with native Tet4/Pyramid5/Prism6/Hex8, matching facets, tags 1..6 and region 10."""
import argparse
from collections import Counter, defaultdict
from itertools import permutations, product
from pathlib import Path

FACES = {
    4: ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)),
    5: ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)),
    6: ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    7: ((0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
}
KINDS = ("mixed", "hybrid", "tet", "prism", "hex", "pyramid")


def write_mesh(path, kind="mixed", n=4):
    """Extrude each face of a tetrahedral core into prisms. Bricks fill edges and corners."""
    if kind not in KINDS or n < 2 or (kind in ("mixed", "hybrid") and n < 3):
        raise ValueError("Use a supported shape with n >= 2 or mixed/hybrid with n >= 3")
    grid = list(product(range(n+1), repeat=3))
    index = {p: i for i, p in enumerate(grid, 1)}
    cells = []
    for p in product(range(n), repeat=3):
        outer = [d for d in range(3) if p[d] in (0, n-1)]
        shape = kind
        if kind in ("mixed", "hybrid"):
            shape = "tet" if not outer else "prism" if len(outer) == 1 else "hex"
            if kind == "hybrid" and p == (0, 0, 0):
                shape = "pyramid"

        def node(*axes):
            return index[tuple(p[d]+int(d in axes) for d in range(3))]

        if shape == "tet":
            for a, b, c in permutations(range(3)):
                ids = [node(), node(a), node(a, b), node(a, b, c)]
                if (b-a) % 3 == 2:
                    ids[1], ids[2] = ids[2], ids[1]
                cells.append((4, ids))
        elif shape == "prism":
            c = outer[0] if kind in ("mixed", "hybrid") else 2
            a, b = (c+1) % 3, (c+2) % 3
            for tri in (((), (a,), (a, b)), ((), (a, b), (b,))):
                cells.append((6, [node(*v) for v in tri] + [node(*v, c) for v in tri]))
        else:
            brick = [node(), node(0), node(0, 1), node(1),
                     node(2), node(0, 2), node(0, 1, 2), node(1, 2)]
            if shape == "pyramid":
                grid.append(tuple(v+.5 for v in p))
                for face in FACES[5]:
                    cells.append((7, [brick[i] for i in reversed(face)]+[len(grid)]))
            else:
                cells.append((5, brick))
    faces = defaultdict(list)
    for code, nodes in cells:
        for local in FACES[code]:
            face = tuple(nodes[i] for i in local)
            faces[tuple(sorted(face))].append(face)
    elements = []
    for incident in faces.values():
        if len(incident) == 2:
            continue
        face, = incident
        tags = [2*d+s+1 for d in range(3) for s in range(2)
                if all(grid[i-1][d] == s*n for i in face)]
        if len(tags) != 1:
            raise ValueError("Unpaired interior face")
        elements.append((len(face)-1, tags[0], face))
    elements.extend((code, 10, nodes) for code, nodes in cells)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="ascii") as f:
        f.write(f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n{len(grid)}\n")
        for i, (x, y, z) in enumerate(grid, 1):
            f.write(f"{i} {x/n:.17g} {y/n:.17g} {z/n:.17g}\n")
        f.write(f"$EndNodes\n$Elements\n{len(elements)}\n")
        for i, (code, tag, nodes) in enumerate(elements, 1):
            f.write(f"{i} {code} 2 {tag} {tag} " + " ".join(map(str, nodes)) + "\n")
        f.write("$EndElements\n")
    return Counter(code for code, _ in cells)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kind", choices=KINDS, default="hybrid")
    parser.add_argument("--n", type=int, default=4)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("mixed.msh"))
    args = parser.parse_args()
    print("Gmsh volume counts", dict(write_mesh(args.output, args.kind, args.n)))
