"""Conforming two-domain FSI tubes with native Gmsh first-order volume cells.

An O-grid connects a square core to circular rings. In the boundary layer
Prism6 is extruded *radially* from triangles in the axial/circumferential
plane. The hybrid case uses real Pyramid5 bases on quadrilateral neighbours.
No geometry conversion or cell subdivision occurs in the solver.
"""
import argparse
from collections import Counter
import json
import math
from pathlib import Path


KINDS = ("tet", "tet-prism", "hex", "hybrid", "prism", "pyramid", "mixed-trace")
GMSH = {4: 4, 5: 7, 6: 6, 8: 5}
NAMES = {4: "Tet4", 5: "Pyramid5", 6: "Prism6", 8: "Hex8"}
FACES = {
    4: ((1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)),
    5: ((0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)),
    6: ((0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)),
    8: ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5),
        (2, 3, 7, 6), (3, 0, 4, 7)),
}


def cross_section(side, radial, layers, wall, radius, thickness, layer_fraction=.2):
    """Quad cycles are positive in (y,z), axis x. Ring index -1 is the core."""
    a = .40 * radius
    points = [(-a + 2*a*i/side, -a + 2*a*j/side)
              for j in range(side+1) for i in range(side+1)]

    def grid(i, j):
        return (side+1)*j+i

    quads = [(-1, (grid(i, j), grid(i+1, j), grid(i+1, j+1), grid(i, j+1)))
             for j in range(side) for i in range(side)]
    perimeter = ([grid(i, 0) for i in range(side)]
                 + [grid(side, j) for j in range(side)]
                 + [grid(side-i, side) for i in range(side)]
                 + [grid(0, side-j) for j in range(side)])
    start = [points[i] for i in perimeter]
    sectors = len(start)
    inner = radial-layers
    for l in range(1, radial+wall+1):
        ring = list(range(len(points), len(points)+sectors))
        for j, (y, z) in enumerate(start):
            theta = math.pi*(2*j/sectors-.75)
            if l <= inner:
                f, r = 1-l/inner, (1.-layer_fraction)*radius*l/inner
            elif l <= radial:
                f, r = 0., radius*(1.-layer_fraction+layer_fraction*(l-inner)/layers)
            else:
                f, r = 0., radius+thickness*(l-radial)/wall
            points.append((f*y+r*math.cos(theta), f*z+r*math.sin(theta)))
        for j in range(sectors):
            k = (j+1) % sectors
            quads.append((l-1, (perimeter[j], ring[j], ring[k], perimeter[k])))
        perimeter = ring
    return points, quads


def domain(path, solid, points, quads, kind, axial, radial, layers, wall, length, radius):
    quads = [(l, q) for l, q in quads if (l >= radial) == solid]
    active = sorted({v for _, quad in quads for v in quad})
    local = {v: i for i, v in enumerate(active)}
    width = len(active)
    xyz = [(length*k/axial if k < axial else length, *points[v])
           for k in range(axial+1) for v in active]
    cells = []
    exterior = {}

    def add(nodes):
        cells.append(nodes)
        for indices in FACES[len(nodes)]:
            face = tuple(nodes[i] for i in indices)
            key = tuple(sorted(face))
            if key in exterior:
                del exterior[key]
            else:
                exterior[key] = face

    def positive(i, j, k, l):
        x = xyz[i]
        u, v, w = ([xyz[n][d]-x[d] for d in range(3)] for n in (j, k, l))
        det = (u[0]*(v[1]*w[2]-v[2]*w[1]) + u[1]*(v[2]*w[0]-v[0]*w[2])
               + u[2]*(v[0]*w[1]-v[1]*w[0]))
        if det == 0:
            raise ValueError("Degenerate cell")
        return det > 0

    def tet(a, b, c, d):
        add((a, b, c, d) if positive(a, b, c, d) else (a, c, b, d))

    def radial_faces(a, b):
        # Same node ordering gives identical diagonals on both domains,
        # including the circumferential seam.
        a, b = sorted((a, b))
        return ((a, b, b+width), (a, b+width, a+width))

    def decompose(l, q):
        a, b, c, d = q
        h = (*q, *(v+width for v in q))
        mode = kind
        if kind == "tet-prism":
            mode = "tet" if l < radial-layers else "radial"
        elif kind == "mixed-trace":
            # Alternate Quad4 and Tri3 patches on the same interface.
            # Every shared axial cross-section remains quadrilateral.
            if (a//width) % 2 == 0 or l < radial-layers-1:
                mode = "hex"
            elif l == radial-layers-1:
                mode = "outer-transition"
            else:
                mode = "radial"
        elif kind == "hybrid":
            if l < radial-layers-2:
                mode = "hex"
            elif l == radial-layers-2:
                mode = "outer-transition"
            elif l < radial-layers:
                mode = "tet"
            elif solid and wall >= 3 and l > radial:
                mode = "inner-transition" if l == radial+1 else "hex"
            else:
                mode = "radial"
        if mode == "hex":
            add(h)
        elif mode in ("tet", "prism"):
            for tri in ((a, b, c), (a, c, d)):
                if mode == "prism":
                    add((*tri, *(v+width for v in tri)))
                else:
                    i, j, k = sorted(tri)
                    tet(i, j, k, k+width)
                    tet(i, j, j+width, k+width)
                    tet(i, i+width, j+width, k+width)
        elif mode == "radial":
            for inner, outer in zip(radial_faces(a, d), radial_faces(b, c)):
                i, j, k = inner
                m, n, p = outer
                add((i, j, k, m, n, p) if positive(i, j, k, m) else (i, k, j, m, p, n))
        else:
            # Cone the unsplit faces to an interior point. The one face
            # abutting a triangular trace uses two tetrahedral cones.
            split = {"outer-transition": 3, "inner-transition": 5, "pyramid": -1}[mode]
            center = len(xyz)
            xyz.append(tuple(sum(xyz[v][i] for v in h)/8 for i in range(3)))
            for f, face in enumerate(FACES[8]):
                if f == split:
                    for tri in radial_faces(*(h[i] for i in face[:2])):
                        tet(*tri, center)
                else:
                    add((*(h[i] for i in reversed(face)), center))

    for k in range(axial):
        for l, quad in quads:
            decompose(l, tuple(k*width+local[v] for v in quad))

    region = 20 if solid else 10
    boundary = []
    for face in exterior.values():
        if all(xyz[v][0] == 0 for v in face):
            tag = 11 if solid else 1
        elif all(xyz[v][0] == length for v in face):
            tag = 12 if solid else 2
        elif all(math.isclose(math.hypot(*xyz[v][1:]), radius, rel_tol=1.e-12) for v in face):
            tag = 13 if solid else 3
        elif solid and all(math.hypot(*xyz[v][1:]) > radius for v in face):
            tag = 14
        else:
            raise ValueError(f"Unexpected unmatched face {face}")
        boundary.append((tag, face))
    with path.open("w", encoding="ascii", newline="\n") as out:
        out.write(f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n{len(xyz)}\n")
        for i, x in enumerate(xyz, 1):
            out.write(f"{i} " + " ".join(format(v, ".17g") for v in x) + "\n")
        out.write(f"$EndNodes\n$Elements\n{len(cells)+len(boundary)}\n")
        for i, (tag, face) in enumerate(boundary, 1):
            out.write(f"{i} {len(face)-1} 2 {tag} {tag} " + " ".join(str(v+1) for v in face) + "\n")
        for i, cell in enumerate(cells, len(boundary)+1):
            out.write(f"{i} {GMSH[len(cell)]} 2 {region} {region} " + " ".join(str(v+1) for v in cell) + "\n")
        out.write("$EndElements\n")
    return dict(nodes=len(xyz), volumes=dict(Counter(NAMES[len(cell)] for cell in cells)),
                faces=dict(Counter(tag for tag, _ in boundary)))


def generate(directory, kind="hybrid", side=2, radial=3, layers=1, wall=1, axial=3,
             radius=1., thickness=.2, length=6., steps=3, tet_wall=False, layer_fraction=.2):
    if (kind not in KINDS or side < 2 or axial < 2 or wall < 1 or layers < 1 or steps < 1
            or radial < layers+2 or not all(math.isfinite(x) and x > 0 for x in (radius, thickness, length))):
        raise ValueError("Require side, axial >= 2, radial >= layers+2 and positive dimensions")
    if tet_wall and kind not in ("tet", "tet-prism", "hybrid"):
        raise ValueError("A tetrahedral wall requires an all-triangular interface")
    # The inner edge of the layer must enclose the square core.
    if not 0. < layer_fraction < 1.-.4*math.sqrt(2.) or 1.-layer_fraction/layers == 1.:
        raise ValueError("Invalid layer fraction for the square core and radial resolution")
    root = Path(directory)
    root.mkdir(exist_ok=True, parents=True)
    points, quads = cross_section(side, radial, layers, wall, radius, thickness, layer_fraction)
    sectors = 4*side
    stats = dict(kind=kind, side=side, sectors=sectors, radial=radial, layers=layers, wall=wall, axial=axial,
                 radius=radius, thickness=thickness, length=length,
                 interface_area=2*sectors*radius*math.sin(math.pi/sectors)*length,
                 fluid_volume=.5*sectors*radius**2*math.sin(2*math.pi/sectors)*length)
    if layer_fraction != .2:
        # Keep existing default geometry files byte-identical.
        stats["layer_fraction"] = layer_fraction
        stats["layer_height"] = radius*layer_fraction/layers
        stats["outer_diagonal_over_height"] = math.hypot(
            2*radius*math.sin(math.pi/sectors), length/axial)/stats["layer_height"]
    for name in ("fluid", "solid"):
        topology = "tet" if tet_wall and name == "solid" else kind
        stats[name] = domain(root/f"{name}.msh", name == "solid", points, quads, topology,
                             axial, radial, layers, wall, length, radius)
    stats["cells"] = sum(sum(stats[k]["volumes"].values()) for k in ("fluid", "solid"))
    stats["nodes"] = stats["fluid"]["nodes"]+stats["solid"]["nodes"]-sectors*(axial+1)
    (root/"geometry.json").write_text(json.dumps(stats, indent=2)+"\n", encoding="utf8")

    def clamp(tag):
        return dict(tag=tag, components=[0, 1, 2])

    domains = dict(solid_mesh="solid.msh", fluid_region=10, solid_region=20, fluid_interface=3,
                   solid_interface=13, pressure_tags=[2], fluid_constraints=[],
                   mesh_constraints=[clamp(1), clamp(2)], solid_constraints=[clamp(11), clamp(12)])
    flow = dict(profile="circle", axis=0, center=[0, 0, 0], radius=radius,
                mean=.01, amplitude=.005, period=.04)
    case = dict(mesh="fluid.msh", output="tube.vtu",
                fsi=dict(body="elastic", material="linear", domains=domains, pressure=0,
                         density=1., viscosity=.04, young=1000., poisson=.3, solid_density=1.,
                         dt=.002, steps=steps, output_interval=1, pressure_face_history=True,
                         stabilization_model="svfsi_vms", inlet=dict(tag=1, ramp_time=.01, flow_rate=flow)),
                time=dict(scheme="generalized_alpha", rho_infinity=.5),
                solver=dict(relative_tolerance=1.e-9, absolute_tolerance=1.e-12, maximum_iterations=20))
    target = root/"case.json"
    target.write_text(json.dumps(case, indent=2)+"\n", encoding="utf8")
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--kind", choices=KINDS, default="hybrid")
    parser.add_argument("--tet-wall", action="store_true", help="Use a Tet4 solid on a triangular fluid trace")
    for flag, default in dict(side=2, radial=3, layers=1, wall=1, axial=3, steps=3).items():
        parser.add_argument("--"+flag, type=int, default=default)
    for flag, default in dict(radius=1., thickness=.2, length=6.).items():
        parser.add_argument("--"+flag, type=float, default=default)
    parser.add_argument("--layer-fraction", type=float, default=.2,
                        help="Fraction of the fluid radius occupied by all outer layers combined")
    args = vars(parser.parse_args())
    print(generate(args.pop("output"), **args))
