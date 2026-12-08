"""Independent Tet4 domains with a fine fluid trace and a compatible coarse wall trace."""
import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "poisson"))
from generate_mesh import write_mesh


def generate(directory, master=2, slave=None):
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    slave = 2 * master if slave is None else slave
    fluid, solid = directory / "fluid.msh", directory / "solid.msh"
    write_mesh(fluid, slave, warp=True)
    # One true interior trace point exercises all three barycentric donors.
    # Splitting its incident tetrahedron into three preserves every other face,
    # so the volume and the opposite domain retain valid independent meshes.
    raw = fluid.read_text().splitlines()
    ns, ne = raw.index("$Nodes"), raw.index("$EndNodes")
    es, ee = raw.index("$Elements"), raw.index("$EndElements")
    points = {int(row[0]): tuple(map(float, row[1:])) for row in (line.split() for line in raw[ns + 2:ne])}
    elements = [line.split() for line in raw[es + 2:ee]]
    face = next(row for row in elements if row[1] == "2" and row[3] == "2")
    vertices = list(map(int, face[-3:]))
    volume = next(row for row in elements if row[1] == "4" and set(vertices) <= set(map(int, row[-4:])))
    center = max(points) + 7
    points[center] = tuple(sum(points[v][d] for v in vertices) / 3 for d in range(3))
    elements.remove(face)
    elements.remove(volume)
    eid = max(int(row[0]) for row in elements) + 1
    for original in (face, volume):
        for vertex in vertices:
            row = original.copy()
            row[0] = str(eid)
            start = 3 + int(row[2])
            row[start:] = [str(center) if int(v) == vertex else v for v in row[start:]]
            elements.append(row)
            eid += 1
    fluid.write_text("\n".join(raw[:ns + 1] + [str(len(points))] +
                              [str(n) + " " + " ".join(format(v, ".17g") for v in p) for n, p in points.items()] +
                              ["$EndNodes", "$Elements", str(len(elements))] +
                              [" ".join(row) for row in elements] + ["$EndElements", ""]))
    write_mesh(solid, master, warp=True, id_offset=100001)
    lines = solid.read_text().splitlines()
    for i in range(lines.index("$Nodes") + 2, lines.index("$EndNodes")):
        row = lines[i].split()
        x, y, z = map(float, row[1:])
        lines[i] = f"{row[0]} {1 + .25 * x:.17g} {y:.17g} {z:.17g}"
    for i in range(lines.index("$PhysicalNames") + 2, lines.index("$EndPhysicalNames")):
        row = lines[i].split()
        row[1] = str(int(row[1]) + 10)
        lines[i] = " ".join(row)
    for i in range(lines.index("$Elements") + 2, lines.index("$EndElements")):
        row = lines[i].split()
        row[3] = str(int(row[3]) + 10)
        lines[i] = " ".join(row)
    solid.write_text("\n".join(lines) + "\n")
    constraint = lambda tag, components: dict(tag=tag, components=components)
    domains = dict(
        interface="reference_projection", solid_mesh="solid.msh", fluid_region=10,
        solid_region=20, fluid_interface=2, solid_interface=11, pressure_tags=[1],
        fluid_constraints=[constraint(1, [1, 2]), constraint(3, [1]), constraint(4, [1]),
                           constraint(5, [2]), constraint(6, [2])],
        mesh_constraints=[constraint(1, [0, 1, 2]), constraint(3, [1]), constraint(4, [1]),
                          constraint(5, [2]), constraint(6, [2])],
        solid_constraints=[constraint(12, [0, 1, 2]), constraint(13, [1]), constraint(14, [1]),
                           constraint(15, [2]), constraint(16, [2])])
    case = dict(mesh="fluid.msh", output="solution.vtu", time=dict(scheme="be"),
                fsi=dict(body="elastic", domains=domains, young=100., poisson=.3,
                         dt=.02, steps=4, pressure=1., stabilization_tau=.05,
                         pressure_time=dict(amplitude=0., period=1., ramp_time=.04)),
                solver=dict(relative_tolerance=1e-10, absolute_tolerance=1e-12,
                            maximum_iterations=30,
                            fields={name: dict(residual_scale=scale) for name, scale in
                                    (("velocity", 1), ("pressure", .01), ("mesh", .01), ("structure", 1))}))
    path = directory / "case.yaml"
    path.write_text(json.dumps(case, indent=2) + "\n")
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--master", type=int, default=2)
    parser.add_argument("--slave", type=int)
    args = parser.parse_args()
    generate(args.output, args.master, args.slave)
