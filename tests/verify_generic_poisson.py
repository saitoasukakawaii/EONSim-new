"""Manufactured Poisson checks on pure and conforming mixed volume meshes."""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/mechanics"))
from generate import write_mesh

N = 4
BASIS = {4: "Tet4/P1", 5: "Hex8/Q1", 6: "Prism6/P1", 7: "Pyramid5/P1"}
VTK = {4: 10, 5: 12, 6: 13, 7: 14}


def run(command, marker="status=success"):
    proc = subprocess.run(list(map(str, command)), stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, timeout=60)
    if proc.returncode or marker not in proc.stdout:
        raise RuntimeError(proc.stdout)
    return proc.stdout


def fixture(mesh, kind):
    counts = write_mesh(mesh, kind=kind, n=N)
    if kind == "hybrid" and set(counts) != set(BASIS):
        raise AssertionError("The hybrid case must exercise all four topologies")
    lines = mesh.read_text().splitlines()
    points = {}
    for i in range(lines.index("$Nodes")+2, lines.index("$EndNodes")):
        node, *data = lines[i].split()
        x, y, z = map(float, data)
        if kind == "mixed" and all(0 < v < 1 for v in (x, y, z)):
            # Keep the cube fixed and make the interior maps nonaffine.
            x += .02*math.sin(math.pi*y)*math.sin(math.pi*z)
            lines[i] = f"{node} {x:.17g} {y:.17g} {z:.17g}"
        points[int(node)] = (x, y, z)
    if kind == "mixed":
        mesh.write_text("\n".join(lines)+"\n")
    return points, counts, int(lines[lines.index("$Elements")+1])-sum(counts.values())


def hybrid_gmsh41(source, points, mesh, inverted):
    """Preserve 2.2 source IDs and tags, with distinct 4.1 entity and physical IDs."""
    lines = source.read_text().splitlines()
    blocks = defaultdict(list)
    entities = defaultdict(set)
    ids = []
    for line in lines[lines.index("$Elements")+2:lines.index("$EndElements")]:
        element, code, ntags, tag, entity, *nodes = map(int, line.split())
        if ntags != 2 or entity != tag:
            raise AssertionError("Unexpected mechanics fixture tags")
        dim = 2 if code in (2, 3) else 3
        entities[dim, tag].update(nodes)
        blocks[dim, tag, code].append((element, nodes))
        ids.append(element)
    if set(entities) != {(2, i) for i in range(1, 7)} | {(3, 10)}:
        raise AssertionError("Missing surface or volume tags")
    rows = ["$MeshFormat", "4.1 0 8", "$EndMeshFormat", "$Entities", "0 0 6 1"]
    for (_, tag), nodes in sorted(entities.items()):
        bounds = [op(points[n][d] for n in nodes) for op in (min, max) for d in range(3)]
        rows.append(f"{100+tag} " + " ".join(map(str, bounds)) + f" 1 {tag} 0")
    rows += ["$EndEntities", "$Nodes", f"1 {len(points)} {min(points)} {max(points)}",
             f"3 110 0 {len(points)}", *map(str, points)]
    rows += [" ".join(map(str, xyz)) for xyz in points.values()]
    rows += ["$EndNodes", "$Elements", f"{len(blocks)} {len(ids)} {min(ids)} {max(ids)}"]
    for (dim, tag, code), entries in sorted(blocks.items()):
        rows.append(f"{dim} {100+tag} {code} {len(entries)}")
        if code == 7:
            first_pyramid = len(rows)
        rows += [f"{element} " + " ".join(map(str, nodes)) for element, nodes in entries]
    rows += ["$EndElements", ""]
    mesh.write_text("\n".join(rows))
    # Reverse only the first pyramid's base cycle, leaving its apex and all IDs intact.
    element, a, b, c, d, apex = rows[first_pyramid].split()
    rows[first_pyramid] = " ".join((element, a, d, c, b, apex))
    inverted.write_text("\n".join(rows))


def check_fields(output, ranks, points, counts, quadratic, sampled=False):
    seen = set()
    types = Counter()
    worst = 0.
    pieces = [output]
    if ranks > 1:
        if sampled:
            pieces = [output.parent / p.attrib["Source"] for p in ET.parse(output.with_suffix(".pvtu")).findall(".//Piece")]
        else:
            pieces = [output.with_name(f"{output.stem}_rank{r}.vtu") for r in range(ranks)]
    if len(pieces) != ranks:
        raise AssertionError("Unexpected number of VTU pieces")
    for rank, piece in enumerate(pieces):
        tree = ET.parse(piece)
        f = {a.get("Name"): a.text.split() for a in tree.findall(".//PointData/DataArray")}
        types.update(map(int, tree.find(".//Cells/DataArray[@Name='types']").text.split()))
        if sampled and set(tree.find(".//CellData/DataArray[@Name='physical_tag']").text.split()) != {"10"}:
            raise AssertionError("Volume physical group lost during 4.1 import or partition")
        for i, node in enumerate(map(int, f["sample_id" if sampled else "mesh_node_id"])):
            x, y, z = points[node]
            expected = 1+x+2*y+3*z
            if quadratic:
                expected += x*x+2*y*y+3*z*z
            u, exact, error = (float(f[name][i]) for name in ("u", "u_exact", "nodal_error"))
            if not all(map(math.isfinite, (u, exact, error))) or abs(error-(u-exact)) > 1.e-13:
                raise AssertionError(f"Invalid scalar output for node {node}")
            worst = max(worst, abs(u-expected), abs(exact-expected))
            if int(f["owner"][i]) == rank:
                if node in seen:
                    raise AssertionError(f"Duplicate owner for node {node}")
                seen.add(node)
    if types != Counter({VTK[k]: n for k, n in counts.items()}) or seen != points.keys() or worst > 2e-9:
        raise AssertionError(f"{output}: native cells or nodal values differ, max error {worst}")
    return worst


def check_metrics(log, quadratic, points, counts, faces):
    values = {k: float(v) for k, v in re.findall(r"\b([a-z][a-z0-9_]*)=([-+0-9.eE]+)(?=\s|$)", log)}
    # On each uniform pure Tet, Prism or Hex grid the assembled quadratic
    # solution equals the tensor nodal interpolant. Its error on a brick is
    # h² Σ_i a_i t_i(1-t_i), a=(1,2,3). These are exact moments, not a
    # quadrature oracle copied from the implementation.
    h = 1/N
    targets = dict(volume=1., solution_integral=6+h*h if quadratic else 4.,
                   l2_error=math.sqrt(97/90)*h*h if quadratic else 0.,
                   h1_seminorm_error=math.sqrt(14/3)*h if quadratic else 0.,
                   boundary_max_error=0., nodes=len(points), cells=sum(counts.values()),
                   boundary_faces=faces, constrained=(N+1)**3-(N-1)**3)
    for name, expected in targets.items():
        if not abs(values[name]-expected) < 2e-9:
            raise AssertionError(f"{name}: {values[name]} vs {expected}\n{log}")
    if not values["true_residual"] <= max(values["atol"], values["rtol"]*values["rhs_norm"]):
        raise AssertionError(log)


def check_scalar3d(args, work, source, points, counts):
    mesh, inverted = work/"hybrid41.msh", work/"inverted41.msh"
    hybrid_gmsh41(source, points, mesh, inverted)
    case, parts = work/"scalar41.json", work/"scalar41-parts"
    scalar = dict(diffusivity=1.7, manufactured="linear",
                  boundaries=[dict(region=str(i), type="robin", coefficient=1.5) for i in range(1, 7)])
    case.write_text(json.dumps(dict(mesh=str(mesh), output=str(work/"scalar41.vtu"), scalar3d=scalar,
                                    solver=dict(relative_tolerance=1e-12, absolute_tolerance=1e-13))))
    serial = [args.executable, "-case", case]
    run([*serial, "-prepare", parts, "-parts", 2])
    parallel = [args.mpiexec, "-n", 2, *serial, "-partition", parts]
    for ranks, command in enumerate((serial, parallel), 1):
        output = work/f"scalar41-{ranks}.vtu"
        log = run([*command, "-output", output])
        line = next(row for row in log.splitlines() if row.startswith("scalar3d "))
        metrics = {k: float(v) for k, v in re.findall(r"(\w+)=([^ ]+)", line)}
        # u=1+x+2y+3z on the unit cube has mean 4 and zero net diffusive flux.
        expected = dict(volume=1., integral=4., boundary_flux=0., nodal_error=0., l2_error=0.,
                        h1_error=0., cells=sum(counts.values()), dofs=len(points))
        if not all(abs(metrics[name]-target) < 2e-9 for name, target in expected.items()):
            raise AssertionError(log)
        worst = check_fields(output, ranks, points, counts, quadratic=False, sampled=True)
        print("scalar3d 4.1 hybrid Robin", ranks, "maximum nodal error", worst, flush=True)
    rejected = work/"rejected41.vtu"
    result = subprocess.run([*serial, "-mesh", inverted, "-output", rejected], stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=60)
    if (result.returncode == 0 or "Pyramid5 requires a positive" not in result.stdout
            or rejected.exists() or rejected.with_suffix(".pvtu").exists()):
        raise AssertionError("Expected inverted pyramid rejection without output\n" + result.stdout)


def check_hybrid_convergence(executable, work):
    """A quadratic field cannot be reproduced by the lowest-order spaces."""
    previous = None
    for n in (4, 8, 16):
        mesh = work/f"refined-{n}.msh"
        counts = write_mesh(mesh, kind="hybrid", n=n)
        if set(counts) != set(BASIS):
            raise AssertionError(counts)
        case = work/f"quadratic-{n}.json"
        case.write_text(json.dumps(dict(
            mesh=str(mesh), output=str(work/f"quadratic-{n}.vtu"),
            poisson=dict(diffusivity=2., exact_solution="quadratic", dirichlet_tags=list(range(1, 7))),
            solver=dict(relative_tolerance=1.e-12, absolute_tolerance=1.e-13, maximum_iterations=1000))))
        text = run([executable, "-case", case, "-diagnostics", "full"])
        errors = tuple(float(re.search(rf"\b{name}=(\S+)", text)[1])
                       for name in ("l2_error", "h1_seminorm_error"))
        if not all(math.isfinite(e) and e > 0. for e in errors):
            raise AssertionError(text)
        print("hybrid quadratic", n, "errors", *errors, flush=True)
        if previous:
            rates = tuple(math.log2(coarse/fine) for coarse, fine in zip(previous, errors))
            print("hybrid convergence L2 H1", *rates, flush=True)
            if rates[0] < 1.8 or rates[1] < .85:
                raise AssertionError(f"Insufficient rates {rates} at n={n}")
        previous = errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    for kind in ("tet", "prism", "hex", "pyramid", "mixed", "hybrid"):
        mesh, case, parts = work/f"{kind}.msh", work/f"{kind}.json", work/f"{kind}-parts"
        points, counts, faces = fixture(mesh, kind)
        quadratic = kind in ("tet", "prism", "hex")
        poisson = dict(diffusivity=2., exact_solution="quadratic" if quadratic else "affine",
                       dirichlet_tags=list(range(1, 7)))
        case.write_text(json.dumps(dict(mesh=str(mesh), output=str(work/"solution.vtu"), poisson=poisson,
                                        solver=dict(relative_tolerance=1e-12, absolute_tolerance=1e-13))))
        serial = [args.executable, "-case", case]
        run([*serial, "-prepare", parts, "-parts", 2])
        parallel = [args.mpiexec, "-n", 2, *serial, "-partition", parts]
        for ranks, command in enumerate((serial, parallel), 1):
            output = work/f"{kind}-{ranks}.vtu"
            if kind == "hybrid":
                text = run([*command, "-inspect"], "status=validated")
                plan = json.loads(re.search(r"^problem_plan=(.+)$", text, re.M)[1])
                expected = {BASIS[k].split("/")[0]: v for k, v in counts.items()}
                field = plan["fields"][0]
                if (plan["native_entry"] != "solve_poisson" or plan["mesh"]["cell_types"] != expected
                        or field["dofs"] != len(points) or set(field["basis"].split(", ")) != set(BASIS.values())):
                    raise AssertionError(plan)
            log = run([*command, "-output", output, "-diagnostics", "full"])
            check_metrics(log, quadratic, points, counts, faces)
            worst = check_fields(output, ranks, points, counts, quadratic)
            print(kind, ranks, "maximum nodal error", worst, flush=True)
        if kind == "hybrid":
            check_scalar3d(args, work, mesh, points, counts)
    check_hybrid_convergence(args.executable, work)


if __name__ == "__main__":
    main()
