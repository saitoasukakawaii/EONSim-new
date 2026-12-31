"""Bend a native two-domain O-grid tube and twist the cross-section mesh.

The inlet frame and the circular end profiles are unchanged in local
coordinates. Twist rotates the mesh around the centreline. It makes the
bilinear traces nonplanar even on a geometrically circular section.
"""
import argparse
import json
import math
from pathlib import Path

from generate_curved import basis
from generate_mixed_tube import KINDS, generate as straight
from study_rigid_tube import cross, sub


def dot(a, b):
    return sum(u*v for u, v in zip(a, b))


def surface(points):
    """Yield the shape weights and outward vector area with quadrature weight."""
    if len(points) == 3:
        a, b, c = points
        yield (1/3, 1/3, 1/3), tuple(v/2 for v in cross(sub(b, a), sub(c, a)))
        return
    a, b, c, d = points
    u, v = sub(b, a), sub(d, a)
    uv = sub(sub(c, d), u)
    delta = math.sqrt(.6)/2
    line = ((.5-delta, 5/18), (.5, 4/9), (.5+delta, 5/18))
    for r, wr in line:
        for s, ws in line:
            dr = [x+s*y for x, y in zip(u, uv)]
            ds = [x+r*y for x, y in zip(v, uv)]
            yield ((1-r)*(1-s), r*(1-s), r*s, (1-r)*s), tuple(wr*ws*x for x in cross(dr, ds))


def read_exterior(path):
    """Read just the Gmsh 2.2 ASCII subset emitted by generate_mixed_tube."""
    lines = path.read_text(encoding="ascii").splitlines()
    start = lines.index("$Nodes")+2
    xyz = {}
    for line in lines[start:lines.index("$EndNodes")]:
        node, *x = line.split()
        xyz[int(node)] = tuple(map(float, x))
    faces = []
    for line in lines[lines.index("$Elements")+2:lines.index("$EndElements")]:
        _, kind, count, tag, _, *nodes = map(int, line.split())
        if kind in (2, 3):
            if count != 2 or len(nodes) != kind+1:
                raise ValueError("Expected a Tri3 or Quad4 boundary with two tags")
            faces.append((tag, nodes))
    return lines, start, xyz, faces


def exterior_integrals(xyz, faces, interface, velocity=None):
    """V = integral x.n / 3, interface area, and signed flow by boundary tag."""
    area, volume, flow = [], [], {}
    triangles = quads = warped = 0
    for tag, nodes in faces:
        points = [xyz[i] for i in nodes]
        if tag == interface:
            if len(points) == 3:
                triangles += 1
            else:
                quads += 1
                a, b, c, d = points
                e = [sub(p, a) for p in (b, c, d)]
                warped += abs(dot(cross(e[0], e[1]), e[2])) > 1.e-12*math.prod(math.hypot(*v) for v in e)
        for weights, normal in surface(points):
            if tag == interface:
                area.append(math.hypot(*normal))
            volume.append(sum(w*dot(p, normal) for w, p in zip(weights, points))/3.)
            if velocity is not None:
                flow.setdefault(tag, []).append(sum(w*dot(velocity[i], normal) for w, i in zip(weights, nodes)))
    return dict(volume=math.fsum(volume), area=math.fsum(area), triangles=triangles, quads=quads,
                warped_quads=warped, outward_flow={k: math.fsum(v) for k, v in flow.items()})


def generate(directory, kind="tet-prism", side=2, radial=4, layers=2, wall=2, axial=6,
             radius=1., thickness=.2, length=6., steps=2, tet_wall=False,
             bend_degrees=75., twist_degrees=18., direction=(1., 0., 0.), origin=(0., 0., 0.)):
    if (not math.isfinite(bend_degrees) or abs(bend_degrees) >= 360 or not math.isfinite(twist_degrees)
            or len(origin) != 3 or not all(map(math.isfinite, origin))):
        raise ValueError("Use a finite centre and twist, and a bend below one full turn")
    angle, twist = map(math.radians, (bend_degrees, twist_degrees))
    if length <= 0 or abs(angle)*(radius+thickness) >= length or max(abs(angle), abs(twist)) >= axial*math.pi:
        raise ValueError("Bend or twist would invert the tube or an axial layer")
    axes = basis(direction)

    def transform(x, y, z):
        t = x/length
        s, c = math.sin(twist*t), math.cos(twist*t)
        y, z = c*y-s*z, s*y+c*z
        a = angle*t
        arc_x = length*math.sin(a)/angle if angle else x
        arc_y = length*2*math.sin(a/2)**2/angle if angle else 0.
        p = (arc_x-y*math.sin(a), arc_y+y*math.cos(a), z)
        return tuple(x0+dot(p, axis) for x0, axis in zip(origin, zip(*axes)))

    root = Path(directory)
    path = straight(root, kind, side, radial, layers, wall, axial, radius, thickness, length, steps, tet_wall)
    meta = root/"geometry.json"
    geometry = json.loads(meta.read_text(encoding="utf8"))
    geometry.update(bend_degrees=bend_degrees, twist_degrees=twist_degrees,
                    inlet_center=origin, inward_direction=axes[0], outlet_center=transform(length, 0., 0.))
    for name, interface in (("fluid", 3), ("solid", 13)):
        file = root/(name+".msh")
        lines, start, original, faces = read_exterior(file)
        points = {i: transform(*x) for i, x in original.items()}
        for row, (i, x) in enumerate(points.items(), start):
            lines[row] = f"{i} "+" ".join(format(v, ".17g") for v in x)
        moments = exterior_integrals(points, faces, interface)
        if not (moments["area"] > 0 and moments["volume"] > 0):
            raise ValueError("Invalid swept domain")
        geometry[name+"_volume"] = moments["volume"]
        if name == "fluid":
            geometry.update(interface_area=moments["area"], interface_triangles=moments["triangles"],
                            interface_quads=moments["quads"], warped_quads=moments["warped_quads"])
        elif not math.isclose(moments["area"], geometry["interface_area"], rel_tol=1.e-13):
            raise ValueError("Different solid and fluid interface areas")
        file.write_text("\n".join(lines)+"\n", encoding="ascii", newline="\n")
    cfg = json.loads(path.read_text(encoding="utf8"))
    profile = cfg["fsi"]["inlet"]["flow_rate"]
    del profile["axis"]
    profile.update(direction=axes[0], center=origin)
    for file, data in ((meta, geometry), (path, cfg)):
        file.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    return path


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--kind", choices=KINDS, default="tet-prism")
    parser.add_argument("--tet-wall", action="store_true")
    for key, value in dict(side=2, radial=4, layers=2, wall=2, axial=6, radius=1., thickness=.2,
                           length=6., steps=2, bend_degrees=75., twist_degrees=18.).items():
        parser.add_argument("--"+key.replace("_", "-"), type=type(value), default=value)
    parser.add_argument("--direction", type=float, nargs=3, default=(1., 0., 0.))
    parser.add_argument("--origin", type=float, nargs=3, default=(0., 0., 0.))
    args = vars(parser.parse_args())
    print(generate(args.pop("output"), **args))
