"""SIMP equilibrium, physical volume and density sensitivities on 1 and 2 ranks."""
import csv
import json
import math
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cases/scalar3d"))
from generate import write_mesh


FIELDS = ("design_density", "physical_density", "stiffness_scale",
          "compliance_gradient", "volume_gradient")
MINIMUM = 1.e-3


def check(actual, expected, label):
    if not math.isclose(actual, expected, rel_tol=2.e-8, abs_tol=2.e-10):
        raise AssertionError(f"{label}: {actual} != {expected}")


def run(*command, reject=None):
    result = subprocess.run(list(map(str, command)), stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=90)
    if reject:
        if result.returncode == 0 or reject not in result.stdout:
            raise AssertionError(f"Expected {reject} from {command}\n{result.stdout}")
    elif result.returncode:
        raise RuntimeError(f"{command}\n{result.stdout}")


def read_output(output, ranks, count, target):
    with output.with_name(output.stem + "_topopt.csv").open(newline="") as stream:
        history = list(csv.DictReader(stream))
    for i, row in enumerate(history):
        check(int(row["iteration"]), i, "iteration")
        check(float(row["volume_fraction"]), target, "physical volume fraction")
        compliance = float(row["compliance"])
        if not (0 < compliance < math.inf and 0 <= float(row["max_change"]) <= .2 + 1.e-12):
            raise AssertionError(row)

    pieces = [output]
    if ranks > 1:
        index = ET.parse(output.with_suffix(".pvtu"))
        pieces = [output.parent / p.attrib["Source"] for p in index.findall(".//Piece")]
        check(len(pieces), ranks, "VTU piece count")
    cells, displacement = {}, {}
    for piece in pieces:
        root = ET.parse(piece)
        data = {a.attrib["Name"]: a.text.split() for a in root.findall(".//CellData/DataArray")}
        for i, element in enumerate(map(int, data["mesh_element_id"])):
            if element in cells:
                raise AssertionError(f"Repeated element {element}")
            values = {name: float(data[name][i]) for name in FIELDS}
            rho = values["physical_density"]
            if not (0 <= rho <= 1 and 0 <= values["design_density"] <= 1 and
                    all(map(math.isfinite, values.values())) and
                    values["compliance_gradient"] <= 1.e-12 and values["volume_gradient"] >= 0):
                raise AssertionError(values)
            check(values["stiffness_scale"], MINIMUM + (1-MINIMUM)*rho**3, "SIMP")
            cells[element] = dict(values, tag=int(data["physical_tag"][i]))
        points = {a.attrib["Name"]: a.text.split() for a in root.findall(".//PointData/DataArray")}
        for i, node in enumerate(map(int, points["mesh_node_id"])):
            u = tuple(map(float, points["displacement"][3*i:3*i+3]))
            for a, b in zip(displacement.setdefault(node, u), u):
                check(a, b, "shared displacement")
    check(len(cells), count, "volume cell count")
    return history, cells, displacement


def check_derivatives(work, exe, cfg, cells):
    """Perturb the final design and solve two ordinary solids with explicit E_e."""
    path = work / "independent.msh"
    xyz, mesh, boundary, ids = write_mesh(path, "hex", 3, "2.2")
    lines = path.read_text().splitlines()
    start = lines.index("$Elements") + 2 + len(boundary)
    centers, design, direction, gradients = [], [], [], []
    for i, (_, _, nodes) in enumerate(mesh):
        row = lines[start+i].split()
        c = cells[int(row[0])]
        row[3:5] = [str(100+i)] * 2
        lines[start+i] = " ".join(row)
        centers.append(tuple(sum(xyz[a][d] for a in nodes)/8 for d in range(3)))
        x = c["design_density"]
        design.append(x)
        direction.append(x*(1-x)*(.5 + math.sin(1.7*i)))
        gradients.append((c["compliance_gradient"], c["volume_gradient"]))
    path.write_text("\n".join(lines)+"\n")
    # Independent dense conical stencil on these equal-volume bricks.
    solid = cfg["solid"].copy()
    radius = solid.pop("topology_optimization")["filter_radius"]
    weights = [[max(0, radius-math.dist(a, b)) for b in centers] for a in centers]
    loaded = [nodes for _, tag, nodes, _ in boundary if tag == 2]

    def evaluate(h):
        x = [a+h*b for a, b in zip(design, direction)]
        rho = [sum(a*b for a, b in zip(w, x))/sum(w) for w in weights]
        solid["regions"] = [dict(tag=100+i, density=1, poisson=solid["poisson"],
                                 young=solid["young"]*(MINIMUM+(1-MINIMUM)*r**3))
                            for i, r in enumerate(rho)]
        case = work / "independent.yaml"
        case.write_text(json.dumps(dict(cfg, solid=solid, mesh=path.name, output="independent.vtu")))
        run(exe, "-case", case)
        data = {a.attrib["Name"]: a.text.split() for a in
                ET.parse(work / "independent.vtu").findall(".//PointData/DataArray")}
        uy = dict(zip(map(int, data["mesh_node_id"]), map(float, data["displacement"][1::3])))
        return -sum(uy[ids[a]] for face in loaded for a in face)/(4*len(loaded)), sum(rho)/len(rho)

    h = 1.e-5
    plus, minus = evaluate(h), evaluate(-h)
    for i, name in enumerate(("compliance", "volume fraction")):
        exact = sum(d*g[i] for d, g in zip(direction, gradients))
        fd = (plus[i]-minus[i])/(2*h)
        print(f"{name} directional derivative {exact:.12g}, central difference {fd:.12g}")
        if not math.isclose(exact, fd, rel_tol=2.e-6, abs_tol=1.e-9):
            raise AssertionError(f"{name} sensitivity mismatch")


def verify(work, exe, mpi):
    xyz, mesh, boundary, ids = write_mesh(work / "bar.msh", "hex", 3, "4.1")
    options = dict(volume_fraction=.5, filter_radius=.52, penalty=3, minimum_stiffness=MINIMUM,
                   max_iterations=5, move_limit=.2, change_tolerance=1.e-7)
    # On the uniaxial bar all cells have the same strain. A uniform design
    # stays stationary even though the boundary filter rows are truncated.
    case = work / "extension.yaml"
    template = (ROOT / "cases/hex8/extension.yaml").read_text().replace("../../results/hex8/", "")
    case.write_text(template.replace("  mode: static", "  mode: static\n  topology_optimization: "
                                     + json.dumps(options)))
    run(exe, "-case", case)
    rows, cells, u = read_output(work / "extension.vtu", 1, len(mesh), .5)
    scale = MINIMUM + (1-MINIMUM)*.5**3
    check(float(rows[-1]["compliance"]), .02/scale, "analytic axial compliance")
    if rows[-1]["converged"].lower() not in ("1", "true"):
        raise AssertionError("Uniform extension failed to converge")
    for node, (x, y, z) in zip(ids, xyz):
        for i, expected in enumerate((.01*x, -.003*y, -.003*z)):
            check(u[node][i], expected/scale, "analytic axial displacement")
    check(sum(c["compliance_gradient"] for c in cells.values()),
          -.02*(1-MINIMUM)*3*.5**2/scale**2, "uniform density derivative")
    check(sum(c["volume_gradient"] for c in cells.values()), 1, "volume derivative")

    # Fixed end at x=0, unit transverse traction on x=2.
    faces = [dict(tag=i, type="displacement" if i == 1 else "traction",
                  value=[0, -1 if i == 2 else 0, 0]) for i in range(1, 7)]
    solid = dict(mode="static", young=100, poisson=.3, boundaries=faces,
                 topology_optimization=options)
    cfg = dict(mesh="bar.msh", output="beam.vtu", solid=solid,
               solver=dict(relative_tolerance=1.e-11, absolute_tolerance=1.e-13))
    case = work / "beam.yaml"
    case.write_text(json.dumps(cfg))
    cmd = [exe, "-case", case]
    run(*cmd)
    serial, reference, u = read_output(work / "beam.vtu", 1, len(mesh), .5)
    check(len(serial), options["max_iterations"]+1, "capped history length")
    final = float(serial[-1]["compliance"])
    if serial[-1]["converged"].lower() not in ("0", "false") or not final < float(serial[0]["compliance"]):
        raise AssertionError(serial)
    densities = [c["physical_density"] for c in reference.values()]
    check(sum(densities)/len(mesh), .5, "VTU volume fraction")
    if max(densities)-min(densities) < .05:
        raise AssertionError("Cantilever did not redistribute material")
    # Each loaded Quad4 contributes one quarter of its area to each corner.
    # Reconstruct final external work without using field energy or the CSV.
    loaded = [nodes for _, tag, nodes, _ in boundary if tag == 2]
    work_done = -sum(u[ids[a]][1] for face in loaded for a in face)/(4*len(loaded))
    check(final, work_done, "final compliance vs external work")

    check_derivatives(work, exe, cfg, reference)
    run(*cmd, "-prepare", work / "parts", "-parts", 2)
    output = work / "parallel.vtu"
    run(mpi, "-n", 2, *cmd, "-partition", work / "parts", "-output", output)
    parallel, distributed, displacement = read_output(output, 2, len(mesh), .5)
    check(len(parallel), len(serial), "MPI history length")
    for a, b in zip(serial, parallel):
        for key in ("compliance", "volume_fraction", "max_change"):
            check(float(a[key]), float(b[key]), "MPI " + key)
    if distributed.keys() != reference.keys() or displacement.keys() != u.keys():
        raise AssertionError("MPI mesh IDs changed")
    for e in reference:
        for name in FIELDS:
            check(distributed[e][name], reference[e][name], f"MPI {name} at element {e}")
    for node in u:
        for i in range(3):
            check(displacement[node][i], u[node][i], "MPI displacement")
    print(f"Cantilever compliance {serial[0]['compliance']} -> {final}, 1 and 2 ranks")

    # Exercise all four cell types and the solid tangent action at nonuniform E.
    generator = runpy.run_path(str(ROOT / "cases/mechanics/generate.py"))
    counts = generator["write_mesh"](work / "hybrid.msh", "hybrid", n=3)
    if set(counts) != {4, 5, 6, 7}:
        raise AssertionError(counts)
    cfg.update(mesh="hybrid.msh")
    hybrid = []
    for mf in (False, True):
        cfg["output"] = f"hybrid-{mf}.vtu"
        solid.update(matrix_free=mf, cell_fields=True)
        case.write_text(json.dumps(cfg))
        run(*cmd)
        hybrid.append(read_output(work / cfg["output"], 1, sum(counts.values()), .5))
    for e, a in hybrid[0][1].items():
        for field in FIELDS:
            check(a[field], hybrid[1][1][e][field], "hybrid tangent " + field)
    check(float(hybrid[0][0][-1]["compliance"]), float(hybrid[1][0][-1]["compliance"]),
          "hybrid compliance")
    solid.update(matrix_free=False, cell_fields=False)

    # The two material tags have equal total volume, but tag 12 has twice
    # as many cells. A simple average of the element densities would be wrong.
    _, mixed, _, _ = write_mesh(work / "mixed.msh", "mixed", 2)
    cfg.update(mesh="mixed.msh", output="passive.vtu")
    options.update(solid_tags=[11], volume_fraction=.75, max_iterations=2)
    case.write_text(json.dumps(cfg))
    run(*cmd)
    _, passive, _ = read_output(work / "passive.vtu", 1, len(mixed), .75)
    for c in passive.values():
        if c["tag"] == 11:
            for name in ("design_density", "physical_density", "stiffness_scale"):
                check(c[name], 1, "fixed " + name)
            for name in ("compliance_gradient", "volume_gradient"):
                check(c[name], 0, "fixed " + name)
    check(sum(c["physical_density"] * (2 if c["tag"] == 11 else 1)
              for c in passive.values())/32, .75, "mixed physical volume")
    options.update(volume_fraction=.25, void_tags=options.pop("solid_tags"))
    case.write_text(json.dumps(cfg))
    run(*cmd)
    _, voids, _ = read_output(work / "passive.vtu", 1, len(mixed), .25)
    for c in voids.values():
        if c["tag"] == 11:
            for name in ("design_density", "physical_density", "compliance_gradient", "volume_gradient"):
                check(c[name], 0, "void " + name)
    options["volume_fraction"] = .75
    case.write_text(json.dumps(cfg))
    run(*cmd, reject="infeasible")
    options["solid_tags"] = [11]
    case.write_text(json.dumps(cfg))
    run(*cmd, reject="unique and disjoint")
    del options["void_tags"]
    options["solid_tags"] = [500]
    case.write_text(json.dumps(cfg))
    run(*cmd, reject="Unknown passive volume tag")
    del options["solid_tags"]
    solid["material"] = "neo_hookean"
    case.write_text(json.dumps(cfg))
    run(*cmd, reject="linear elasticity")
    del solid["material"]
    faces[0]["value"] = [.1, 0, 0]
    case.write_text(json.dumps(cfg))
    run(*cmd, reject="zero prescribed displacements")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="eonsim-topopt-") as directory:
        verify(Path(directory), sys.argv[1], sys.argv[2])
