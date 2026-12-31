"""Check the synthetic unstructured arch mesh, then compare serial and MPI FSI."""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import tempfile

from verify_fsi_inlet import Runner
from verify_curved_fsi import reference_nodes
from verify_fsi_volumes import DIRECT, ITERATIVE, inventory, compare, balances
from generate_unstructured_arch import generate
from generate_mixed_tube import FACES, NAMES
from generate_bent_mixed_tube import cross, dot, exterior_integrals, read_exterior, sub, surface


def opposite(a, b):
    reverse = b[::-1]
    return any(a == reverse[k:]+reverse[:k] for k in range(len(a)))


def prism_geometry(p):
    # The determinant is affine over each triangular section and quadratic
    # in the extrusion parameter. Test all three edges including their extrema.
    a, b, c, d, e, f = p
    u, v = sub(b, a), sub(c, a)
    du, dv = sub(sub(e, d), u), sub(sub(f, d), v)
    candidates, volume = [], 0.
    for w in (sub(d, a), sub(e, b), sub(f, c)):
        q = dot(cross(du, dv), w)
        r = dot(cross(u, dv), w)+dot(cross(du, v), w)
        s = dot(cross(u, v), w)
        volume += (s+r/2+q/3)/6
        candidates.extend((s, q+r+s))
        if q > 0. and -2*q < r < 0.:
            candidates.append(s-r*r/(4*q))
    return min(candidates), volume


def audit(root, geo, name):
    solid = name == "solid"
    lines = (root/(name+".msh")).read_text(encoding="ascii").splitlines()
    xyz = {}
    for line in lines[lines.index("$Nodes")+2:lines.index("$EndNodes")]:
        node, *point = line.split()
        xyz[int(node)] = tuple(map(float, point))
    assert len(xyz) == len(set(xyz.values())) == geo[name]["nodes"]
    faces, skin, cells = defaultdict(list), {}, Counter()
    tet_degree, aspect, volumes = Counter(), {}, []
    minimum = math.inf
    for line in lines[lines.index("$Elements")+2:lines.index("$EndElements")]:
        _, kind, count, tag, _, *nodes = map(int, line.split())
        assert count == 2 and len(set(nodes)) == len(nodes)
        if kind in (2, 3):
            key = tuple(sorted(nodes))
            assert key not in skin and len(nodes) == kind+1
            skin[key] = (tag, tuple(nodes))
            continue
        assert kind == len(nodes) and kind in (4, 6) and tag == (20 if solid else 10)
        cells[NAMES[kind]] += 1
        p = [xyz[i] for i in nodes]
        if kind == 4:
            tet_degree.update(nodes)
            a, b, c, d = p
            det = dot(cross(sub(b, a), sub(c, a)), sub(d, a))
            volumes.append(det/6)
        else:
            det, volume = prism_geometry(p)
            volumes.append(volume)
            length = max(math.dist(p[i], p[(i+1)%3]) for i in range(3))
            depth = max(math.dist(p[i], p[i+3]) for i in range(3))
            aspect[tuple(sorted(nodes[3:]))] = length/depth
        assert det > 0., (name, nodes, det)
        minimum = min(det, minimum)
        for index in FACES[kind]:
            side = tuple(nodes[i] for i in index)
            faces[tuple(sorted(side))].append((kind, side))
    assert cells == geo[name]["volumes"]
    assert math.isclose(math.fsum(volumes), geo[name+"_volume"], rel_tol=1.e-12)
    assert set(skin) == {k for k, f in faces.items() if len(f) == 1}
    assert set(xyz) == {i for k in faces for i in k}
    transition = 0
    interior = set(tet_degree)
    for key, owners in faces.items():
        if len(owners) == 1:
            assert owners[0][1] == skin[key][1]
            interior.difference_update(key)
        else:
            assert len(owners) == 2 and opposite(owners[0][1], owners[1][1])
            if owners[0][0] != owners[1][0]:
                assert len(key) == 3
                transition += 1
                interior.difference_update(key)
    assert {str(k): n for k, n in Counter(tag for tag, _ in skin.values()).items()} == geo[name]["faces"]
    assert {t for t, _ in skin.values()} == ({11, 12, 13, 14} if solid else {1, 2, 3})
    trace, areas, ratios = {}, [], []
    angle = math.radians(geo["turn_degrees"])
    directions = {1: (-1., 0., 0.), 2: (math.cos(angle), math.sin(angle), 0.)}
    for key, (tag, side) in skin.items():
        p = tuple(xyz[i] for i in side)
        if tag in (3, 13):
            assert len(side) == 3
            trace[tuple(sorted(p))] = p
            areas.append(math.hypot(*cross(sub(p[1], p[0]), sub(p[2], p[0])))/2)
            if not solid:
                ratios.append(aspect[key])
        if tag%10 in directions:
            for _, normal in surface(p):
                assert dot(normal, directions[tag%10]) > (1.-1.e-11)*math.hypot(*normal)
    assert len(trace) == geo["interface_triangles"]
    assert abs(math.fsum(areas)-geo["interface_area"]) < 1.e-12
    if not solid:
        assert transition == len(trace) and min(ratios) > 80.
        assert len(interior) > 20 and len({tet_degree[i] for i in interior}) > 5
        print(f"core_interior={len(interior)} tet_prism_faces={transition} "
              f"near_wall_aspect={min(ratios):.4g}..{max(ratios):.4g}")
    print(f"{name}={dict(cells)} min_det={minimum:.8g}", flush=True)
    return trace


def endpoint_check(root, fields, row):
    """Integrate VTU fields on oriented Gmsh faces, including the oblique outlet."""
    _, _, points, faces = read_exterior(root/"fluid.msh")

    def key(x):
        return tuple(round(v, 10) for v in x)

    fluid = {key(p): i for (solid, i), p in reference_nodes(fields).items() if not solid}
    ids = {i: fluid[key(p)] for i, p in points.items()}
    assert len(set(ids.values())) == len(fluid) == len(points)
    x = {i: fields[False, j, "coordinates"] for i, j in ids.items()}
    u = {i: fields[False, j, "velocity"] for i, j in ids.items()}
    moments = exterior_integrals(x, faces, 3, u)
    flux = moments["outward_flow"]
    error = max(abs(moments["volume"]-row["endpoint_volume"]),
                abs(moments["area"]-row["current_interface_area"]),
                abs(flux[1]+row["endpoint_inlet_flow"]),
                abs(flux[2]-row["endpoint_outlet_flow"]),
                abs(flux[3]-row["endpoint_wall_flux"]))
    assert error < 2.e-11, error
    return error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, help="Read a generated directory without requiring SciPy")
    parser.add_argument("--work", type=Path)
    parser.add_argument("--mesh-only", action="store_true")
    parser.add_argument("--executable")
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--m5", action="store_true", help="Also compare the native split solver")
    args = parser.parse_args()
    if not args.mesh_only and not args.executable:
        parser.error("--executable is required for solves")
    if args.work:
        args.work.mkdir(parents=True, exist_ok=True)
    work = None if args.mesh_only and args.input else Path(tempfile.mkdtemp(prefix="arch-", dir=args.work)).resolve()
    root = args.input.resolve() if args.input else generate(work).parent
    geo = json.loads((root/"geometry.json").read_text())
    assert geo["kind"] == "synthetic-unstructured-arch" and geo["turn_degrees"] == 165.
    fluid, solid = (audit(root, geo, name) for name in ("fluid", "solid"))
    assert fluid.keys() == solid.keys() and all(opposite(face, solid[k]) for k, face in fluid.items())
    cfg = json.loads((root/"case.json").read_text())
    fsi = cfg["fsi"]
    inlet = fsi["inlet"]
    assert inlet["tag"] == 1 and inlet["flow_rate"]["direction"] == [1., 0., 0.]
    assert fsi["domains"]["pressure_tags"] == [2]
    assert fsi["domains"]["fluid_interface"] == 3 and fsi["domains"]["solid_interface"] == 13
    for kind, ends in (("mesh", [1, 2]), ("solid", [11, 12])):
        clamps = fsi["domains"][kind+"_constraints"]
        assert [c["tag"] for c in clamps] == ends and all(c["components"] == [0, 1, 2] for c in clamps)
    if args.mesh_only:
        return
    assert cfg["mesh"] == "fluid.msh" and fsi["domains"]["solid_mesh"] == "solid.msh"
    cfg["mesh"] = str(root/"fluid.msh")
    fsi["domains"]["solid_mesh"] = str(root/"solid.msh")
    run = Runner(args.executable, args.mpiexec, work, interface_area=geo["interface_area"], singleton=True)
    cases = [("serial", 1, DIRECT), ("parallel", 2, [*DIRECT, "-fsi_coo", "-fsi_overlap"])]
    if args.m5:
        presets = Path(__file__).resolve().parents[1]/"benchmarks/kernels/fsi_server"
        cases.append(("m5", 2, ["-options_file", presets/"34.opts", "-options_file", presets/"native-split.opts",
                                *ITERATIVE, "-eon_nest_borrow", "true", "-eon_nest_block_spmv", "true",
                                "-options_file", presets/"native-tube-blocks.opts",
                                "-options_file", presets/"native-tube-spmv.opts",
                                "-options_file", presets/"native-tube-layer.opts",
                                "-eon_fsi_accel", 5131, "-fsi_matnest_check", "true"]))
    reference = None
    for label, ranks, options in cases:
        fields, rows, log = run.solve(label, cfg, ranks, options)
        inventory(work, label, ranks, geo)
        balances(rows)
        assert len(rows) == fsi["steps"]
        if label == "m5":
            assert "nest_block_spmv " in log and "nest_borrow enabled=1" in log
            assert "nest_coupling_halo enabled=1 pairs=2 products=4 verified=4" in log
            for tag in ("velocity_fused_ilu", "ale_fused_rhs"):
                assert tag+" active=2 owners=2 native=0" in log
        if reference is None:
            reference = fields
        defect = endpoint_check(root, fields, rows[-1])
        print(f"arch={label} steps={len(rows)} parity={compare(reference, fields):.4g} surface={defect:.4g}", flush=True)


if __name__ == "__main__":
    main()
