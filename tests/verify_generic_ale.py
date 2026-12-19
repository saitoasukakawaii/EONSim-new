"""Prescribed ALE on native Tet4, Prism6, Hex8, Pyramid5 and conforming mixed cells."""
import argparse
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

DT, SPEED, AMPLITUDE, STEPS = .04, .2, .1, 3
VTK = {4: 10, 5: 12, 6: 13, 7: 14}
TOPOLOGIES = {"tet": {10}, "hex": {12}, "prism": {13}, "pyramid": {14},
              "mixed": {10, 12, 13}, "hybrid": {10, 12, 13, 14}}


def run(command, failure=None):
    result = subprocess.run(list(map(str, command)), stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=60)
    if failure is not None:
        if not result.returncode or failure not in result.stdout:
            raise AssertionError(f"Expected {failure}\n{result.stdout}")
    elif result.returncode or "status=success" not in result.stdout:
        raise RuntimeError(result.stdout)
    return result.stdout


def reference(path, kind):
    write_mesh(path, kind=kind, n=4)
    lines = path.read_text().splitlines()
    points, cells = {}, {}
    for row in lines[lines.index("$Nodes")+2:lines.index("$EndNodes")]:
        node, *xyz = row.split()
        points[int(node)] = tuple(map(float, xyz))
    for row in lines[lines.index("$Elements")+2:lines.index("$EndElements")]:
        eid, topology, tags, *data = map(int, row.split())
        if topology in VTK:
            cells[eid] = VTK[topology], tuple(data[tags:])
    if {v[0] for v in cells.values()} != TOPOLOGIES[kind]:
        raise AssertionError(f"Unexpected {kind} source mesh")
    return points, cells


def fields(output, ranks, ref, mode, scheme):
    points, cells = ref
    owners, ghosts, actual, errors = {}, [], {}, []
    time = STEPS*DT
    for rank in range(ranks):
        piece = output if ranks == 1 else output.with_name(f"{output.stem}_rank{rank}.vtu")
        tree = ET.parse(piece)
        arrays = {a.get("Name"): a.text.split() for a in tree.findall(".//DataArray")}
        coords = list(map(float, tree.find(".//Points/DataArray").text.split()))
        ids = list(map(int, arrays["mesh_node_id"]))
        connectivity = [ids[i] for i in map(int, arrays["connectivity"])]
        start = 0
        for i, eid in enumerate(map(int, arrays["mesh_element_id"])):
            end = int(arrays["offsets"][i])
            if eid in actual:
                raise AssertionError(f"Duplicate cell {eid}")
            actual[eid] = int(arrays["types"][i]), tuple(connectivity[start:end])
            start = end
        for i, node in enumerate(ids):
            def vector(name):
                return tuple(map(float, arrays[name][3*i:3*i+3]))
            x = points[node]
            u, d, w = map(vector, ("velocity", "mesh_displacement", "mesh_velocity"))
            p = float(arrays["pressure"][i])
            state = u + d + w + (p,)
            if scheme == "generalized_alpha":
                state += vector("fluid_algorithmic_acceleration") + vector("mesh_algorithmic_acceleration")
            if not all(map(math.isfinite, state)):
                raise AssertionError(f"Nonfinite state at node {node}")
            if int(arrays["owner"][i]) == rank:
                if node in owners:
                    raise AssertionError(f"Duplicate owner of {node}")
                owners[node] = state
            else:
                ghosts.append((node, state))
            errors.extend(abs(coords[3*i+c] - x[c] - d[c]) for c in range(3))
            errors.extend(map(abs, (p, *u[1:], *d[1:], *w[1:])))
            if mode == "shear":
                exact = SPEED*x[1]
                errors.extend(map(abs, (u[0]-exact, w[0]-exact, d[0]-time*exact)))
            else:
                errors.append(abs(u[0]-SPEED))
                if x == (.5, .5, .5):
                    errors.append(abs(d[0]-AMPLITUDE*math.sin(time)))
                elif any(c in (0., 1.) for c in x):
                    errors.extend(map(abs, (d[0], w[0])))
    if actual != cells or owners.keys() != points.keys():
        raise AssertionError("Native cells, connectivity, or node ownership changed")
    for node, state in ghosts:
        errors.extend(abs(v-w) for v, w in zip(state, owners[node]))
    if not all(error < 2e-10 for error in errors):
        raise AssertionError(f"{output}: field or moving-coordinate error, max={max(errors)}")
    print(output.stem, "max field error", max(errors), flush=True)
    return owners


def compare(a, b):
    if a.keys() != b.keys() or max(abs(v-w) for n in a for v,w in zip(a[n], b[n])) >= 2e-9:
        raise AssertionError("ALE results differ across MPI layouts or restart")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    for kind in TOPOLOGIES:
        mesh, parts = work/f"{kind}.msh", work/f"{kind}-parts"
        ref = reference(mesh, kind)
        cases = [("shear", "bdf2" if kind in ("mixed", "hybrid", "prism") else "be")]
        if kind == "hybrid":
            cases.append(("uniform", "generalized_alpha"))
        for mode, scheme in cases:
            label = f"{kind}-{mode}"
            case = work/f"{label}.json"
            cfg = dict(mesh=str(mesh), output=str(work/f"{label}.vtu"), time=dict(scheme=scheme),
                       motion=dict(mode=mode, speed=SPEED, amplitude=AMPLITUDE, dt=DT, steps=STEPS),
                       solver=dict(relative_tolerance=1e-12, absolute_tolerance=1e-13))
            case.write_text(json.dumps(cfg))
            serial = [args.executable, "-case", case]
            parallel = [args.mpiexec, "-n", 2, *serial, "-partition", parts]
            if mode == "shear":
                run([*serial, "-prepare", parts, "-parts", 2])
            results = []
            for ranks, command in enumerate((serial, parallel), 1):
                output = work/f"{label}-{ranks}.vtu"
                text = run([*command, "-output", output])
                volumes = list(map(float, re.findall(r"min_volume=(\S+)", text)))
                if len(volumes) != STEPS or not all(0 < v < 1 for v in volumes):
                    raise AssertionError(text)
                if mode == "shear":
                    # The exact simple shear has unit determinant. Each brick
                    # contains one Hex, two Prisms, six Tets or six Pyramids.
                    pieces = {10: 6, 12: 1, 13: 2, 14: 6}
                    minimum = 1/(4**3 * max(pieces[t] for t in TOPOLOGIES[kind]))
                    if max(abs(v-minimum) for v in volumes) > 2e-12:
                        raise AssertionError(f"Unexpected minimum volume in {label}: {volumes}")
                results.append(fields(output, ranks, ref, mode, scheme))
            compare(*results)
            if mode == "uniform":
                checkpoint = work/"hybrid-checkpoint"
                run([*parallel, "-checkpoint", checkpoint, "-stop_after", 2])
                resumed = work/"hybrid-resumed.vtu"
                run([*parallel, "-restart", checkpoint, "-output", resumed])
                compare(results[1], fields(resumed, 2, ref, mode, scheme))
                # The prescribed anchor moves beyond the fixed cube boundary.
                cfg["motion"]["amplitude"] = 30.
                case = work/"folded.json"
                case.write_text(json.dumps(cfg))
                run([args.mpiexec, "-n", 2, args.executable, "-case", case, "-partition", parts],
                    "Invalid trial ALE geometry")


if __name__ == "__main__":
    main()
