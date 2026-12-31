"""Synthetic aortic arch, scattered 3-D Tet4 core and radial Prism6 layers.

This idealized, branch-free example uses no patient data. Generation requires
NumPy and SciPy. The emitted ASCII meshes and JSON are portable solver inputs.
"""
import argparse
from collections import Counter
import json
import math
from pathlib import Path

from generate_bent_mixed_tube import exterior_integrals
from generate_mixed_tube import FACES, GMSH, NAMES


TURN = math.radians(165.)
CURVE = 3.5
CORE_RADIUS = .94
UP, DOWN = 1.4, 2.2
LENGTH = UP + CURVE*TURN + DOWN


def position(s, y, z):
    """Straight ascending limb, arch, descending limb and a tapered radius."""
    a = min(TURN, max(0., (s-UP)/CURVE))
    leg = s-UP-CURVE*a
    t = s/LENGTH
    radius = 1.-.16*t+.045*math.sin(2*math.pi*t)
    x = UP + CURVE*math.sin(a) + leg*math.cos(a)
    h = CURVE*(1.-math.cos(a)) + leg*math.sin(a)
    return (x-radius*y*math.sin(a), h+radius*y*math.cos(a), radius*z+.35*math.sin(math.pi*t)**2)


def core(sectors, axial, seed):
    import numpy as np
    from scipy.spatial import Delaunay

    # The outer polygons delimit a convex straight reference domain. Scatter
    # interior points directly in 3-D, with no cross-section connectivity.
    rng = np.random.default_rng(seed)
    points = []
    for k in range(axial+1):
        for i in range(sectors):
            theta = 2*math.pi*i/sectors
            shift = rng.uniform(-.14, .14) if 0 < k < axial else 0.
            s = LENGTH if k == axial else LENGTH*(k+shift)/axial
            points.append((s, math.cos(theta), math.sin(theta)))
    skin = len(points)
    for s in (0., LENGTH):
        points.append((s, 0., 0.))
        for i in range(sectors//2):
            theta = 2*math.pi*(i+.1)/(sectors//2)
            points.append((s, .5*math.cos(theta), .5*math.sin(theta)))
    spacing = 4.6/sectors
    for s, y, z in rng.uniform((.32, -.75, -.75), (LENGTH-.32, .75, .75), (40*axial, 3)):
        if y*y+z*z > .70**2:
            continue
        if np.min(np.sum((np.asarray(points)-(s, y, z))**2, axis=1)) > spacing**2:
            points.append((float(s), float(y), float(z)))
    ref = np.asarray(points)
    tet = Delaunay(ref).simplices
    # Qhull can triangulate a coplanar surface polygon with zero-volume
    # simplices. Only its true 3-D cells form the fluid core.
    det = np.linalg.det(ref[tet[:, 1:]]-ref[tet[:, :1]])
    active = abs(det) > 1.e-12
    tet = tet[active]
    negative = det[active] < 0.
    tet[negative] = tet[negative][:, [0, 2, 1, 3]]
    mapped = np.asarray([position(s, CORE_RADIUS*y, CORE_RADIUS*z) for s, y, z in points])
    if not (np.linalg.det(mapped[tet[:, 1:]]-mapped[tet[:, :1]]) > 0.).all():
        raise ValueError("Bending inverted an interior tetrahedron, change seed or resolution")
    # Canonical traversal also makes mesh IDs insensitive to simplex order.
    return points, skin, sorted(tuple(map(int, cell)) for cell in tet)


def exterior(cells):
    faces = {}
    for cell in cells:
        for side in FACES[len(cell)]:
            face = tuple(cell[j] for j in side)
            key = tuple(sorted(face))
            if key in faces:
                del faces[key]
            else:
                faces[key] = face
    return faces.values()


def write(path, xyz, cells, boundaries, region):
    with path.open("w", encoding="ascii", newline="\n") as out:
        out.write(f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n{len(xyz)}\n")
        for i, point in enumerate(xyz, 1):
            out.write(f"{i} "+" ".join(format(x, ".17g") for x in point)+"\n")
        out.write(f"$EndNodes\n$Elements\n{len(cells)+len(boundaries)}\n")
        for i, (tag, face) in enumerate(boundaries, 1):
            out.write(f"{i} {len(face)-1} 2 {tag} {tag} "+" ".join(str(v+1) for v in face)+"\n")
        for i, cell in enumerate(cells, 1+len(boundaries)):
            out.write(f"{i} {GMSH[len(cell)]} 2 {region} {region} "+" ".join(str(v+1) for v in cell)+"\n")
        out.write("$EndElements\n")
    return dict(nodes=len(xyz), volumes=dict(Counter(NAMES[len(c)] for c in cells)),
                faces=dict(Counter(tag for tag, _ in boundaries)))


def generate(directory, sectors=10, axial=22, seed=17, first_height=.004, steps=2):
    if sectors < 8 or axial < 16 or steps < 1 or not 0 < first_height < .04:
        raise ValueError("Require >=8 sectors, >=16 axial intervals, positive steps and 0 < first height < .04")
    root = Path(directory)
    root.mkdir(parents=True, exist_ok=True)
    ref, skin, tets = core(sectors, axial, seed)
    trace = []
    for face in exterior(tets):
        if all(ref[j][0] == 0. for j in face) or all(ref[j][0] == LENGTH for j in face):
            continue
        if max(face) >= skin:
            raise ValueError("Exposed interior vertex on core side")
        trace.append(face)
    stats = dict(kind="synthetic-unstructured-arch", seed=seed, sectors=sectors, axial=axial,
                 turn_degrees=165., first_height=first_height, length=LENGTH,
                 trace_nodes=skin, interface_triangles=len(trace))

    def build(name, solid, radii):
        points = [] if solid else [(s, CORE_RADIUS*y, CORE_RADIUS*z) for s, y, z in ref]
        cells = [] if solid else tets.copy()
        previous = 0
        for r in radii:
            current = len(points)
            points.extend((s, r*y, r*z) for s, y, z in ref[:skin])
            if current:
                cells.extend(tuple(start+j for start in (previous, current) for j in face) for face in trace)
            previous = current
        xyz = [position(*p) for p in points]
        boundaries = []
        for face in exterior(cells):
            if all(points[j][0] == 0. for j in face):
                tag = 11 if solid else 1
            elif all(points[j][0] == LENGTH for j in face):
                tag = 12 if solid else 2
            elif min(face) >= previous:
                tag = 14 if solid else 3
            elif solid and max(face) < skin:
                tag = 13
            else:
                raise ValueError("Unmatched element face")
            boundaries.append((tag, face))
        moments = exterior_integrals(xyz, boundaries, 13 if solid else 3)
        if not solid:
            stats["interface_area"] = moments["area"]
        stats[name+"_volume"] = moments["volume"]
        stats[name] = write(root/(name+".msh"), xyz, cells, boundaries, 20 if solid else 10)

    build("fluid", False, [1.-first_height, 1.])
    build("solid", True, [1., 1.16])
    stats["cells"] = sum(sum(stats[k]["volumes"].values()) for k in ("fluid", "solid"))
    stats["nodes"] = stats["fluid"]["nodes"]+stats["solid"]["nodes"]-skin
    (root/"geometry.json").write_text(json.dumps(stats, indent=2)+"\n", encoding="utf8")

    def clamp(tag):
        return dict(tag=tag, components=[0, 1, 2])

    domains = dict(solid_mesh="solid.msh", fluid_region=10, solid_region=20, fluid_interface=3,
                   solid_interface=13, pressure_tags=[2], fluid_constraints=[],
                   mesh_constraints=[clamp(1), clamp(2)], solid_constraints=[clamp(11), clamp(12)])
    flow = dict(profile="circle", direction=[1., 0., 0.], center=[0., 0., 0.], radius=1.,
                mean=.01, amplitude=.005, period=.04)
    case = dict(mesh="fluid.msh", output="arch.vtu",
                fsi=dict(body="elastic", material="linear", domains=domains, pressure=0.,
                         density=1., viscosity=.04, young=1000., poisson=.3, solid_density=1.,
                         dt=.002, steps=steps, output_interval=1, pressure_face_history=True,
                         stabilization_model="svfsi_vms", inlet=dict(tag=1, ramp_time=.01, flow_rate=flow)),
                time=dict(scheme="generalized_alpha", rho_infinity=.5),
                solver=dict(relative_tolerance=1.e-9, absolute_tolerance=1.e-12, maximum_iterations=20))
    path = root/"case.json"
    path.write_text(json.dumps(case, indent=2)+"\n", encoding="utf8")
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    for key, default in dict(sectors=10, axial=22, seed=17, first_height=.004, steps=2).items():
        parser.add_argument("--"+key.replace("_", "-"), type=type(default), default=default)
    args = vars(parser.parse_args())
    print(generate(args.pop("output"), **args))
