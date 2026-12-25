"""Verify two-material axial extension on prism, pyramid and conforming mixed bars."""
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/mechanics"))
from generate import write_mesh

VTK = {4: 10, 5: 12, 6: 13, 7: 14}
# Expected left/right element counts of each Gmsh type at n=4. The hybrid
# mesh replaces one brick in the lower left corner with six pyramids.
COUNTS = {
    "prism": {6: (64, 64)},
    "mixed": {4: (24, 24), 5: (16, 16), 6: (24, 24)},
    "pyramid": {7: (192, 192)},
    "hybrid": {4: (24, 24), 5: (15, 16), 6: (24, 24), 7: (6, 0)},
}
YOUNG = {10: 100., 20: 400.}
TRACTION = 2.


def displacement(x):
    # Perfect bond, zero Poisson ratio and unit cross-section give constant axial stress.
    return TRACTION * (min(x, .5) / YOUNG[10] + max(0., x-.5) / YOUNG[20])


def bar(path, kind):
    counts = write_mesh(path, kind, n=4)
    if counts != {code: sum(pair) for code, pair in COUNTS[kind].items()}:
        raise AssertionError(counts)
    lines = path.read_text().splitlines()
    x = {}
    for line in lines[lines.index("$Nodes")+2:lines.index("$EndNodes")]:
        node, coord, _, _ = line.split()
        x[int(node)] = float(coord)
    cells = {}
    # Keep the generator's spatial order. The two materials share topologies,
    # so a material index taken from a topology batch gives the wrong stiffness.
    for i in range(lines.index("$Elements")+2, lines.index("$EndElements")):
        row = list(map(int, lines[i].split()))
        cell, code, ntags = row[:3]
        if code not in VTK:
            continue
        xx = [x[n] for n in row[3+ntags:]]
        if min(xx) < .5 < max(xx):
            raise AssertionError("Cell crosses the material interface")
        tag = 10 if max(xx) <= .5 else 20
        row[3:5] = [tag, tag]
        lines[i] = " ".join(map(str, row))
        cells[cell] = (VTK[code], tag)
    expected = Counter({(VTK[code], tag): n for code, pair in COUNTS[kind].items()
                        for tag, n in zip((10, 20), pair) if n})
    if Counter(cells.values()) != expected:
        raise AssertionError("Incomplete two-region test")
    path.write_text("\n".join(lines)+"\n")
    return x, cells


def run(args):
    p = subprocess.run(list(map(str, args)), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, timeout=75)
    if p.returncode or "status=success" not in p.stdout:
        raise RuntimeError(f"{args}\n{p.stdout}")
    return p.stdout


def check_metric(text, name, exact):
    value = float(re.search(r"\b"+name+r"=(\S+)", text)[1])
    if not math.isclose(value, exact, rel_tol=1e-9, abs_tol=1e-11):
        raise AssertionError(f"{name} {value} != {exact}")


def check_cell_fields(path, cells):
    # Use Gmsh element order, independent of the solver's topology batches.
    data = {a.get("Name"): a for a in ET.parse(path).findall(".//CellData/DataArray")}
    if list(map(int, data["mesh_element_id"].text.split())) != list(cells):
        raise AssertionError("Hybrid volume order changed")
    strains = [TRACTION/YOUNG[tag] for _, tag in cells.values()]
    for name, width, exact in (
        ("cauchy_stress", 9, lambda e: TRACTION),
        ("strain", 9, lambda e: e),
        ("von_mises", 1, lambda e: TRACTION),
        ("jacobian", 1, lambda e: 1+e),
        ("min_jacobian", 1, lambda e: 1+e),
        ("strain_energy_density", 1, lambda e: .5*TRACTION*e),
    ):
        field = data[name]
        values = list(map(float, field.text.split()))
        if int(field.get("NumberOfComponents", "1")) != width or len(values) != width*len(cells):
            raise AssertionError(f"Invalid CellData shape for {name}")
        for i, e in enumerate(strains):
            # With nu=0 the only nonzero tensor entry is xx.
            expected = [exact(e)] + [0.]*(width-1)
            if not math.dist(values[i*width:(i+1)*width], expected) <= 1.e-9:
                raise AssertionError(f"Incorrect {name} at hybrid volume {i}")


def check(path, ranks, text, x, cells):
    check_metric(text, "strain_energy", .5*TRACTION*displacement(1.))
    check_metric(text, "kinetic_energy", 0.)
    check_metric(text, "support_reaction_x", -TRACTION)
    for axis in "yz":
        check_metric(text, "support_reaction_"+axis, 0.)
    boundaries = {int(line.split()[0].split("=")[1]): line for line in text.splitlines()
                  if line.startswith("solid_boundary_tag=")}
    for tag in range(1, 7):
        check_metric(boundaries[tag], "reference_area", 1.)
    check_metric(boundaries[1], "reaction_x", -TRACTION)
    check_metric(boundaries[2], "mean_displacement_x", displacement(1.))
    # Each half has linear displacement. Integrating the side surfaces must
    # include both the triangle and quadrilateral traces of the mixed bar.
    for tag in range(3, 7):
        check_metric(boundaries[tag], "mean_displacement_x", (2*displacement(.5)+displacement(1.))/4)
    owned, ghost, actual = {}, [], {}
    for rank in range(ranks):
        piece = path if ranks == 1 else path.with_name(f"{path.stem}_rank{rank}.vtu")
        root = ET.parse(piece)
        arrays = {a.get("Name"): a.text.split() for a in root.findall(".//DataArray") if a.text}
        for i, cell in enumerate(map(int, arrays["mesh_element_id"])):
            if cell in actual:
                raise AssertionError("Repeated volume ID")
            actual[cell] = int(arrays["types"][i]), int(arrays["physical_tag"][i])
        for i, node in enumerate(map(int, arrays["mesh_node_id"])):
            row = tuple(float(arrays[name][3*i+c]) for name in ("displacement", "momentum_residual")
                        for c in range(3))
            if not all(map(math.isfinite, row)):
                raise AssertionError("Nonfinite node field")
            if int(arrays["owner"][i]) == rank:
                if node in owned:
                    raise AssertionError("Repeated node owner")
                owned[node] = row
            else:
                ghost.append((node, row))
    if actual != cells or owned.keys() != x.keys():
        raise AssertionError("Native topology, region or node identity changed")
    err = max(math.dist(row[:3], (displacement(x[node]), 0., 0.)) for node, row in owned.items())
    if err > 1e-10 or any(math.dist(owned[n], row) > 1e-9 for n, row in ghost):
        raise AssertionError(f"Displacement/ghost mismatch, max displacement error {err}")
    print(path.stem, "ranks", ranks, "max displacement error", err, flush=True)
    return owned


def check_translated_traction(args, work):
    # x is exactly x_max on the loaded face. Only the tangential slope in y
    # can contribute, giving integral(t_x)=1. A large normal derivative exposes
    # roundoff if the absolute quadrature position is interpolated first.
    for kind in ("tet", "hex"):
        fields = []
        for shift in (0, 1_000_000):
            stem = f"affine-{kind}-{shift}"
            mesh, case, output = (work/f"{stem}.{ext}" for ext in ("msh", "json", "vtu"))
            write_mesh(mesh, kind, n=2)
            lines = mesh.read_text().splitlines()
            for i in range(lines.index("$Nodes")+2, lines.index("$EndNodes")):
                node, x, y, z = lines[i].split()
                lines[i] = f"{node} {float(x)+shift} {float(y)+shift} {z}"
            mesh.write_text("\n".join(lines)+"\n")
            boundaries = [dict(tag=2*i+1, type="displacement", components=[i],
                               value=[0, 0, 0], ramp_time=0) for i in range(3)]
            boundaries += [dict(tag=2, type="traction", value=[0, 0, 0], origin=[shift+1, shift, 0],
                                gradient=[[1.e9, 2, 0], [0, 0, 0], [0, 0, 0]], ramp_time=0),
                           dict(tag=4, type="pressure", value=.25, ramp_time=0),
                           dict(tag=6, type="traction", value=[0, 0, 0])]
            case.write_text(json.dumps(dict(mesh=str(mesh), output=str(output),
                                            solid=dict(mode="static", boundaries=boundaries))))
            text = run([args.executable, "-case", case])
            check_metric(text, "support_reaction_x", -1.)
            check_metric(text, "support_reaction_y", .25)
            data = ET.parse(output).find('.//PointData/DataArray[@Name="displacement"]')
            fields.append(list(map(float, data.text.split())))
        if not math.dist(*fields) < 1.e-10:
            raise AssertionError(f"{kind} affine traction changed under translation")


def check_supports(args, work, case, parts):
    def reject(name, config, rank, partition):
        trial = work/f"{name}.json"
        config["output"] = str(work/f"{name}.vtu")
        trial.write_text(json.dumps(config))
        for ranks in (1, 2):
            cmd = [args.executable, "-case", trial]
            if ranks == 2:
                cmd = [args.mpiexec, "-n", "2", *cmd, "-partition", partition]
            failed = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                    text=True, timeout=45)
            if not failed.returncode or f"rigid-body constraint rank {rank}/6" not in failed.stdout:
                raise AssertionError(f"{name}, {ranks} ranks\n{failed.stdout}")

    # Constraining x only on x_min leaves two translations and one rotation.
    # Unchecked, even the load factor depends on the partition through |du|.
    config = json.loads(case.read_text())
    solid = config["solid"]
    solid["arc_length"] = dict(steps=1, radius=.005, load_scale=.001)
    boundaries = solid["boundaries"]
    for i in (2, 4):
        boundaries[i] = dict(tag=i+1, type="traction", value=[0, 0, 0])
    reject("free-arc", config, 3, parts)

    # All directions occur, but a rotation about z still satisfies every row.
    del solid["arc_length"]
    boundaries[0]["components"] = [1, 2]
    boundaries[2] = dict(tag=3, type="displacement", components=[0], value=[0, 0, 0])
    reject("free-rotation", config, 5, parts)

    # A global rank test would pass because the first tetrahedron is clamped.
    # With all loads zero even an entirely unsupported body has zero residual.
    mesh, trial, partition = work/"two.msh", work/"two.json", work/"two-parts"
    nodes, elements = [], []
    for tag in (1, 2):
        first = len(nodes)+1
        for x, y, z in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
            nodes.append(f"{len(nodes)+1} {x+3*tag} {y} {z}")
        elements.append(f"{len(elements)+1} 4 2 10 1 {first} {first+1} {first+2} {first+3}")
        for omitted in range(4):
            face = " ".join(str(first+i) for i in range(4) if i != omitted)
            elements.append(f"{len(elements)+1} 2 2 {tag} {tag} {face}")
    mesh.write_text("\n".join(["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", "8",
                               *nodes, "$EndNodes", "$Elements", "10", *elements, "$EndElements", ""]))
    boundaries = [dict(tag=t, type="displacement", value=[0, 0, 0]) for t in (1, 2)]
    config = dict(mesh=str(mesh), output=str(work/"two.vtu"), solid=dict(mode="static", boundaries=boundaries))
    trial.write_text(json.dumps(config))
    cmd = [args.executable, "-case", trial]
    run([*cmd, "-prepare", partition, "-parts", 2])
    run([args.mpiexec, "-n", 2, *cmd, "-partition", partition])
    boundaries[1]["type"] = "traction"
    reject("free-component", config, 0, partition)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    check_translated_traction(args, work)
    boundaries = []
    for i in range(3):
        boundaries.append(dict(tag=2*i+1, type="displacement", components=[i], value=[0, 0, 0]))
        boundaries.append(dict(tag=2*i+2, type="traction", value=[TRACTION if i == 0 else 0., 0., 0.]))
    regions = [dict(tag=t, young=e, density=1., poisson=0.) for t, e in YOUNG.items()]
    for kind in COUNTS:
        mesh, case, output = (work/f"{kind}.{ext}" for ext in ("msh", "yaml", "vtu"))
        x, cells = bar(mesh, kind)
        case.write_text(json.dumps(dict(mesh=str(mesh), output=str(output),
            solid=dict(mode="static", boundaries=boundaries, regions=regions),
            solver=dict(relative_tolerance=1.e-11, absolute_tolerance=1.e-13))))
        cmd = [args.executable, "-case", case]
        serial = check(output, 1, run(cmd), x, cells)
        if kind == "hybrid":
            # Reuse the assembled solution for the same Tet/Hex/Prism/Pyramid bar.
            mf_case, mf_output = work/"hybrid-mf.yaml", work/"hybrid-mf.vtu"
            config = json.loads(case.read_text())
            config["solid"].update(matrix_free=True, cell_fields=True)
            config["output"] = str(mf_output)
            mf_case.write_text(json.dumps(config))
            log = run([args.executable, "-case", mf_case, "-solver_report"])
            if not re.search(r"\bmatrix_free_actions=[1-9]\d*", log):
                raise AssertionError("No matrix-free solid action")
            mf = check(mf_output, 1, log, x, cells)
            if max(math.dist(serial[n], mf[n]) for n in x) > 1.e-9:
                raise AssertionError("Hybrid matrix-free displacement or residual changed")
            check_cell_fields(mf_output, cells)
        parts = work/f"{kind}-parts"
        run([*cmd, "-prepare", parts, "-parts", 2])
        if kind == "hybrid":
            check_supports(args, work, case, parts)
        parallel = work/f"{kind}-mpi.vtu"
        text = run([args.mpiexec, "-n", 2, *cmd, "-partition", parts, "-output", parallel])
        mpi = check(parallel, 2, text, x, cells)
        error = max(math.dist(serial[n], mpi[n]) for n in x)
        if error > 1.e-9:
            raise AssertionError(f"{kind} MPI mismatch {error}")
        print(kind, "max MPI field difference", error, flush=True)


if __name__ == "__main__":
    main()
