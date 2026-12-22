"""Analytic shear and nonlinear dynamics on the same unconstrained cell inventory."""
import argparse
from collections import Counter
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

CASES = Path(__file__).resolve().parents[1]/"cases/mechanics"
sys.path.insert(0, str(CASES))
from generate import write_mesh


def run(args, reject=None):
    p = subprocess.run(list(map(str, args)), text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=75)
    if reject is None:
        if p.returncode or "status=success" not in p.stdout:
            raise RuntimeError(p.stdout)
    elif not p.returncode or reject not in p.stdout:
        raise AssertionError(f"Expected {reject}\n{p.stdout}")
    return p.stdout


def read_output(output, ranks, counts, node_count=None):
    vtk = {4: 10, 5: 12, 6: 13, 7: 14}
    expected = Counter({vtk[k]: v for k, v in counts.items()})
    seen, boundary, fields, ghosts = Counter(), set(), {}, []
    for rank in range(ranks):
        piece = output if ranks == 1 else output.with_name(f"{output.stem}_rank{rank}.vtu")
        tree = ET.parse(piece)
        surface = ET.parse(piece.with_name(piece.stem+"_boundary.vtu"))
        seen.update(map(int, tree.find(".//Cells/DataArray[@Name='types']").text.split()))
        boundary.update(map(int, surface.find(".//Cells/DataArray[@Name='types']").text.split()))
        data = {a.get("Name"): a.text.split() for a in tree.findall(".//PointData/DataArray")}
        xyz = list(map(float, tree.find(".//Points/DataArray").text.split()))
        for i, node in enumerate(map(int, data["mesh_node_id"])):
            values = tuple(map(float, data["velocity"][3*i:3*i+3]+[data["pressure"][i]]+
                               data["momentum_residual"][3*i:3*i+3]))
            if len(values) != 7 or not all(map(math.isfinite, values)):
                raise AssertionError("Missing or nonfinite nodal data")
            if int(data["owner"][i]) == rank:
                if node in fields:
                    raise AssertionError("Duplicate owner")
                fields[node] = (xyz[3*i+1], *values)
            else:
                ghosts.append((node, values))
    if node_count is None:
        node_count = 125+counts[7]//6
    expected_boundary = {5} if set(counts) == {4} else {5, 9} if counts[6] else {9}
    if seen != expected or boundary != expected_boundary or len(fields) != node_count:
        raise AssertionError((seen, expected, boundary, len(fields)))
    for node, ghost in ghosts:
        if math.dist(fields[node][1:], ghost) > 1e-10:
            raise AssertionError("Inconsistent ghost values")
    return fields


def compare(actual, expected):
    error = max(math.dist(row, expected[node]) for node, row in actual.items())
    if error > 2e-9:
        raise AssertionError(f"Serial/MPI field mismatch {error}")
    print("max nodal difference", error, flush=True)


def traction_outlet(args, root):
    # The unaccelerated PISO iteration diverged at this resolution. The inlet
    # is one third of its final value, while the outlet velocity is unknown.
    n = 8
    flux = (1-1/n**2)/36
    for kind in ("tet", "hybrid"):
        mesh = root/f"open-{kind}.msh"
        counts = write_mesh(mesh, kind, n)
        for method in ("monolithic", "piso", "simple"):
            label = f"open-{kind}-{method}"
            case, output = root/f"{label}.json", root/f"{label}.vtu"
            case.write_text(json.dumps(dict(mesh=str(mesh), output=str(output),
                fluid=dict(coupling=method, mode="transient", dt=.05, steps=1, ramp_time=.15, outlet="traction"),
                solver=dict(maximum_iterations=30))))
            log = run([args.executable, "-case", case])
            (root/f"{label}.log").write_text(log)
            data = dict(re.findall(r"\b(\w+)=(\S+)", log))
            if not all(abs(float(data[key])-flux) < 1e-10 for key in ("inlet_flow", "outlet_flow")):
                raise AssertionError(log)
            field = read_output(output, 1, counts, (n+1)**3+counts[7]//6)
            if method == "monolithic":
                reference = field
                continue
            iterations = int(data["block_iterations"])
            if data["method"] != method or int(data["anderson_depth"]) <= 0 or not 0 < iterations <= 30:
                raise AssertionError(log)
            du = max(math.dist(row[1:4], reference[node][1:4]) for node, row in field.items())
            dp = max(abs(row[4]-reference[node][4]) for node, row in field.items())
            print(label, "iterations", iterations, "velocity_max_error", du, "pressure_max_error", dp, flush=True)
            if du > 2e-9 or dp > 2e-8:
                raise AssertionError(log)


def hex_chambers(args, root):
    # Only the first cube has a pressure face (tag 2). The second reuses wall tags.
    mesh, case, part = root/"chambers.msh", root/"chambers.yaml", root/"chambers-parts"
    counts = write_mesh(mesh, "hex", 2)
    rows = mesh.read_text().splitlines()
    nodes = rows[rows.index("$Nodes")+2:rows.index("$EndNodes")]
    elements = rows[rows.index("$Elements")+2:rows.index("$EndElements")]

    def duplicate(touching=False):
        # In the invalid fixture the last vertex of cube one is also the first of cube two.
        offset = len(nodes)-int(touching)
        points, cells = nodes.copy(), elements.copy()
        for row in nodes[int(touching):]:
            node, *xyz = row.split()
            points.append(f"{offset+int(node)} " + " ".join(str(float(x)+(1 if touching else 2)) for x in xyz))
        for row in elements:
            _, code, _, tag, _, *ids = map(int, row.split())
            if tag == 2:
                tag = 1
            cells.append(f"{len(cells)+1} {code} 2 {tag} {tag} " + " ".join(str(offset+i) for i in ids))
        mesh.write_text("\n".join([*rows[:rows.index("$Nodes")+1], str(len(points)), *points, "$EndNodes",
                                   "$Elements", str(len(cells)), *cells, "$EndElements", ""]))

    def configure(**gauge):
        boundaries = [dict(tag=t, type="pressure", value=2) if t == 2 else
                      dict(tag=t, type="velocity", value=[0, 0, 0]) for t in range(1, 7)]
        case.write_text(json.dumps(dict(mesh=str(mesh), output=str(root/"chambers.vtu"),
                                        fluid=dict(mode="stokes", boundaries=boundaries, **gauge))))

    def check_report(log, datum):
        # In the closed box both end faces have tag 1 and tag 2 is absent.
        second = len(nodes)+1
        expected = {(1, t): (1., 0., 2.) for t in range(1, 7)}
        expected.update({(second, t): (2. if t == 1 else 1., 0., datum) for t in (1, 3, 4, 5, 6)})
        faces = re.findall(r"fluid_domain_min_node=(\d+) tag=(\d+) area=(\S+) outward_flow=(\S+) mean_pressure=(\S+)", log)
        for node, tag, *metrics in faces:
            target = expected.pop((int(node), int(tag)), None)
            if target is None or not math.dist(tuple(map(float, metrics)), target) < 2e-9:
                raise AssertionError(log)
        totals = re.findall(r"fluid_domain_min_node=(\d+) closed=(\d+) volume=(\S+) net_outward_flow=(\S+) divergence_l2=(\S+)", log)
        if expected or sorted(int(row[0]) for row in totals) != [1, second]:
            raise AssertionError(log)
        for node, *metrics in totals:
            if not math.dist(tuple(map(float, metrics)), (int(node) == second, 1., 0., 0.)) < 2e-9:
                raise AssertionError(log)
        if sorted(map(int, re.findall(r"boundary_tag=(\d+)", log))) != list(range(1, 7)):
            raise AssertionError("Missing or repeated global boundary diagnostics")
        # Tag 1 covers one face in the open box and two in the closed box.
        tag1 = re.search(r"^boundary_tag=1 area=(\S+) outward_flow=(\S+) mean_pressure=(\S+)", log, re.M)
        if not tag1 or math.dist(tuple(map(float, tag1.groups())), (3., 0., (2.+2*datum)/3)) > 2e-9:
            raise AssertionError("Expected area-weighted global pressure")

    base = [args.executable, "-case", case]
    mpi = [args.mpiexec, "-n", 2, args.executable, "-partition", part]
    configure(pressure_normalization="mean")
    duplicate(touching=True)
    run([*base, "-inspect"], "Disjoint volume domains must not share vertices")
    duplicate()
    run([*base, "-prepare", part, "-parts", 2])
    run([*mpi, "-case", CASES/"poisson.yaml"], "Disjoint volume partitions require tagged standalone fluid")
    for ranks, cmd in ((1, base), (2, [*mpi, "-case", case])):
        configure()
        run([*cmd, "-inspect"], "Closed normal-velocity boundary")
        configure(pressure_gauge=dict(node=1, value=0))
        run([*cmd, "-inspect"], "Pressure gauge conflicts with free normal boundary")
    for name, datum, gauge in (("mean", 0., dict(pressure_normalization="mean")),
                               ("point", 3., dict(pressure_gauge=dict(node=len(nodes)+1, value=3.)))):
        configure(**gauge)
        for ranks, cmd in ((1, base), (2, [*mpi, "-case", case])):
            output = root/f"chambers-{name}-{ranks}.vtu"
            check_report(run([*cmd, "-fluid_domain_report", "-output", output]), datum)
            fields = read_output(output, ranks, counts+counts, 2*len(nodes))
            for node, row in fields.items():
                pressure = 2. if node <= len(nodes) else datum
                if math.dist(row[1:5], (0., 0., 0., pressure)) > 2e-9:
                    raise AssertionError((ranks, node, row))
            if ranks == 1:
                reference = fields
            else:
                compare(fields, reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    root = args.work.resolve()
    root.mkdir(exist_ok=True, parents=True)
    hex_chambers(args, root)
    traction_outlet(args, root)
    for kind in ("prism", "mixed", "pyramid", "hybrid"):
        mesh = root/f"{kind}.msh"
        counts = write_mesh(mesh, kind, 4)
        part = root/f"{kind}-parts"
        base = [args.executable, "-case", CASES/"shear.yaml", "-mesh", mesh]
        run([*base, "-prepare", part, "-parts", 2])
        mpi = [args.mpiexec, "-n", 2, *base, "-partition", part, "-fluid_coo"]
        for ranks, cmd in ((1, base), (2, mpi)):
            output = root/f"{kind}-{ranks}.vtu"
            log = run([*cmd, "-output", output])
            inventory = re.search(r"^volume_cells (.*)$", log, re.M)
            names = {4: "Tet4", 5: "Hex8", 6: "Prism6", 7: "Pyramid5"}
            if not inventory or set(inventory[1].split()) != {f"{names[k]}={v}" for k, v in counts.items()}:
                raise AssertionError(log)
            fields = read_output(output, ranks, counts)
            err = max(math.dist(row[1:5], (row[0], 0, 0, 2)) for row in fields.values())
            print(kind, ranks, "shear max error", err, flush=True)
            rows = re.findall(r"boundary_tag=(\d+) area=(\S+) outward_flow=(\S+) mean_pressure=(\S+)", log)
            if err > 2e-9 or len(rows) != 6:
                raise AssertionError(log)
            for tag, area, flux, pressure in rows:
                target = {"1": -.5, "2": .5}.get(tag, 0.)
                if not math.dist(tuple(map(float, (area, flux, pressure))), (1., target, 2.)) < 2e-9:
                    raise AssertionError(log)
            if ranks == 1:
                reference = fields
            else:
                compare(fields, reference)
                entries = sum(map(int, re.findall(r"fluid_coo_plan .*?entries=(\d+)", log)))
                if entries != sum(counts[k]*(4*v)**2 for k, v in ((4, 4), (5, 8), (6, 6), (7, 5))):
                    raise AssertionError("Variable COO block sizes were not respected")
    # A genuinely time-dependent solve: all four cell shapes participate in
    # every solve. Compare the standard matrix path with a partitioned COO restart.
    case = root/"pulse.yaml"
    out = root/"transient.vtu"
    case.write_text(json.dumps(dict(mesh=str(mesh), output=str(out), time=dict(scheme="bdf2"),
        fluid=dict(mode="transient", dt=.03, steps=4, ramp_time=.09, outlet="traction",
                   density=1, viscosity=.6, grad_div_viscosity=.1))))
    base = [args.executable, "-case", case]
    run([*base, "-fluid_domain_report", "-inspect"], "requires tagged fluid boundaries")
    run(base)
    full = read_output(out, 1, counts)
    cmd = [args.mpiexec, "-n", 2, *base, "-partition", part, "-fluid_coo"]
    run([*cmd, "-checkpoint", root/"checkpoint", "-stop_after", 2])
    run([*cmd, "-restart", root/"checkpoint"])
    compare(full, read_output(out, 2, counts))
    # Exercise the consistent projection mass and viscous divergence on
    # all four shapes, including off-process contributions and reactions.
    pulse = json.loads(case.read_text())
    for method in ("chorin", "ipcs", "ripcs"):
        pulse["fluid"]["coupling"] = method
        case.write_text(json.dumps(pulse))
        run(base)
        reference = read_output(out, 1, counts)
        log = run(cmd)
        if log.count("pressure_solves=1 ") != 4:
            raise AssertionError(log)
        compare(reference, read_output(out, 2, counts))
    # Unsupported second-order geometry must not be silently linearized.
    bad = mesh.read_text().splitlines()
    start = bad.index("$Elements")+2
    for i in range(start, bad.index("$EndElements")):
        words = bad[i].split()
        if words[1] == "5":
            words[1] = "17"
            bad[i] = " ".join(words+words[-8:]+words[-4:])
            break
    malformed = root/"unsupported.msh"
    malformed.write_text("\n".join(bad)+"\n")
    run([*base, "-mesh", malformed], "Unsupported Gmsh topology/order")


if __name__ == "__main__":
    main()
