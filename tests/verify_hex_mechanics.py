"""Native Hex8 channel, elastic bar, nonlinear block, dynamics and restart."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cases/scalar3d"))
from generate import write_mesh


def run(cmd, reject=None):
    proc = subprocess.run(list(map(str, cmd)), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          timeout=75, text=True)
    if reject is not None:
        if not proc.returncode or reject not in proc.stdout:
            raise AssertionError(f"Expected {reject} from {cmd}\n{proc.stdout}")
    elif proc.returncode or "status=success" not in proc.stdout:
        raise RuntimeError(f"{cmd}\n{proc.stdout}")
    return proc.stdout


def metric(text, name):
    value = float(re.search(r"\b"+name+r"=(\S+)", text)[1])
    if not math.isfinite(value):
        raise AssertionError(text)
    return value


def fields(file, ranks, names, count, expected_types=frozenset({"12"})):
    owned, ghosts = {}, []
    observed = set()
    for rank in range(ranks):
        piece = file if ranks == 1 else file.with_name(f"{file.stem}_rank{rank}.vtu")
        root = ET.parse(piece)
        data = {a.get("Name"): a.text.split() for a in root.findall(".//PointData/DataArray")}
        types = root.find(".//Cells/DataArray[@Name='types']").text.split()
        observed.update(types)
        count -= len(types)
        for i, node in enumerate(map(int, data["mesh_node_id"])):
            row = []
            for name in names:
                width = 1 if name == "pressure" else 3
                row.extend(map(float, data[name][width*i:width*(i+1)]))
            if not all(map(math.isfinite, row)):
                raise AssertionError("Nonfinite output")
            if int(data["owner"][i]) == rank:
                if node in owned:
                    raise AssertionError("Duplicate node owner")
                owned[node] = row
            else:
                ghosts.append((node, row))
    if observed != expected_types or count or not owned or any(distance(v, owned[n]) > 2e-9 for n, v in ghosts):
        raise AssertionError("Wrong cell count or unsynchronized ghost field")
    return owned


def distance(x, y):
    if len(x) != len(y):
        raise AssertionError("Field width mismatch")
    return max(abs(a-b) for a, b in zip(x, y))


def compare(first, second, label):
    if first.keys() != second.keys():
        raise AssertionError("Node IDs changed")
    err = max(distance(first[i], second[i]) for i in first)
    print(label, "max_error", err, flush=True)
    if err > 2e-9:
        raise AssertionError(label)


def cube(path, n):
    # Rescale only x of the existing 2:1:1 all-Hex8 Gmsh 2.2 box.
    xyz, cells, _, ids = write_mesh(path, "hex", n)
    lines = path.read_text().splitlines()
    start = lines.index("$Nodes")+2
    for i, (node, (x, y, z)) in enumerate(zip(ids, xyz)):
        lines[start+i] = f"{node} {x/2} {y} {z}"
    path.write_text("\n".join(lines)+"\n")
    return len(cells)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    mesh = work/"cube.msh"
    count = cube(mesh, 2)
    base = [args.executable, "-case"]

    def solve(label, problem, physics, scheme=None, restart=False):
        output = work/f"{label}.vtu"
        cfg = dict(mesh=str(mesh), output=str(output), solver=dict(relative_tolerance=1e-11,
                   absolute_tolerance=1e-13, maximum_iterations=30))
        cfg[problem] = physics
        if scheme:
            cfg["time"] = dict(scheme=scheme)
            if scheme == "generalized_alpha":
                cfg["time"]["rho_infinity"] = 0.5
        case = work/f"{label}.yaml"
        case.write_text(json.dumps(cfg))
        cmd = base + [case]
        serial = run(cmd)
        names = ("velocity", "pressure") if problem == "fluid" else ("displacement", "velocity", "acceleration")
        reference = fields(output, 1, names, count)
        partition = work/f"{label}-parts"
        run(cmd + ["-prepare", partition, "-parts", 2])
        mpi_out = work/f"{label}-mpi.vtu"
        mpi = [args.mpiexec, "-n", 2, *cmd, "-partition", partition, "-output", mpi_out]
        if problem == "fluid":
            mpi.append("-fluid_coo")
        run(mpi)
        compare(reference, fields(mpi_out, 2, names, count), label+" MPI2")
        if restart:
            checkpoint = work/f"{label}-restart"
            run(mpi + ["-stop_after", 2, "-checkpoint", checkpoint])
            run(mpi + ["-restart", checkpoint])
            compare(reference, fields(mpi_out, 2, names, count), label+" restarted MPI2")
        return serial

    solid = dict(mode="static", young=100, poisson=.3, density=1, traction=1)
    elastic = solve("elastic", "solid", solid)
    if (metric(elastic, "displacement_max_error") > 1e-11 or
            abs(metric(elastic, "reaction_x")+1) > 1e-10 or
            abs(metric(elastic, "strain_energy")-.005) > 1e-11):
        raise AssertionError(elastic)
    nonlinear = solve("finite", "solid", dict(solid, material="neo_hookean", traction=10))
    if not (.09 < metric(nonlinear, "tip_displacement") < .14 and
            abs(metric(nonlinear, "reaction_x")+10) < 1e-8):
        raise AssertionError(nonlinear)
    unloaded = dict(solid, mode="unload", steps=4, dt=.01)
    energy = solve("unload", "solid", unloaded, "be")
    energies = list(map(float, re.findall(r"\btotal_energy=(\S+)", energy)))
    if len(energies) != 5 or not all(0 < b < a for a, b in zip(energies, energies[1:])):
        raise AssertionError(energy)
    solve("vibration", "solid", unloaded, "generalized_alpha", restart=True)
    solve("steady", "fluid", dict(mode="steady", outlet="traction"))
    solve("pulse", "fluid", dict(mode="transient", dt=.02, steps=4, ramp_time=.07), "bdf2", restart=True)
    errors = []
    for n in (2, 4):
        count = cube(mesh, n)
        text = solve(f"channel{n}", "fluid", dict(mode="stokes"))
        errors.append(metric(text, "velocity_l2_error"))
        # Q1 interpolant of y(1-y)/2 on the inlet has this exact integral.
        flux = (1-1/n**2)/12
        if max(abs(metric(text, key)-flux) for key in ("inlet_flow", "outlet_flow")) > 1e-10:
            raise AssertionError(text)
    print("Channel L2 errors", errors)
    if not 0 < errors[1] < errors[0]/2.5:
        raise AssertionError("Channel refinement failed")

    # The outlet samples y(1-y) at y=1/4 instead of 1/2. Pinning one pressure
    # row must not allow the incompatible velocity boundary data to pass.
    cube(mesh, 2)
    lines = mesh.read_text().splitlines()
    for i in range(lines.index("$Nodes")+2, lines.index("$EndNodes")):
        node, x, y, z = lines[i].split()
        if float(y) == .5:
            lines[i] = f"{node} {x} {0.5-0.25*float(x)} {z}"
    mesh.write_text("\n".join(lines)+"\n")
    run(base + [work/"channel2.yaml"], "Incompatible channel end fluxes")

    # Physical groups and large integer node IDs in a 4.1 input.
    xyz, cells, _, ids = write_mesh(work/"bar.msh", "hex", 2, "4.1")
    bar = work/"extension.yaml"
    bar.write_text((ROOT/"cases/hex8/extension.yaml").read_text().replace("../../results/hex8/", ""))
    exact = {node: [.01*x, -.003*y, -.003*z] for node, (x, y, z) in zip(ids, xyz)}
    for ranks in (1, 2):
        cmd = base + [bar]
        if ranks == 2:
            run(cmd + ["-prepare", work/"bar-parts", "-parts", 2])
            cmd = [args.mpiexec, "-n", 2, *cmd, "-partition", work/"bar-parts"]
        text = run(cmd)
        if abs(metric(text, "support_reaction_x")+1) > 1e-10:
            raise AssertionError(text)
        compare(exact, fields(work/"extension.vtu", ranks, ("displacement",), len(cells)), "tagged bar")

    # An explicit second material is required for region 12. Reuse an existing
    # scalar general3d partition and check both physical types survive intact.
    _, mixed, _, _ = write_mesh(work/"bar.msh", "mixed", 2)
    run(base + [bar], "Missing material for region 12")
    bar.write_text(bar.read_text().replace("  boundaries:",
        "    - {tag: 12, young: 100, poisson: 0.3, density: 1}\n  boundaries:"))
    run(base + [bar])
    compare(exact, fields(work/"extension.vtu", 1, ("displacement",), len(mixed), {"12", "13"}), "mixed bar")
    scalar = work/"scalar.yaml"
    scalar.write_text(json.dumps(dict(mesh=str(work/"bar.msh"), output=str(work/"scalar.vtu"),
        scalar3d=dict(diffusivity=1, manufactured="linear",
                      boundaries=[dict(region=i, type="dirichlet") for i in range(1, 7)]))))
    run(base + [scalar, "-prepare", work/"mixed", "-parts", 2])
    run([args.mpiexec, "-n", 2, *base, bar, "-partition", work/"mixed"])
    compare(exact, fields(work/"extension.vtu", 2, ("displacement",), len(mixed), {"12", "13"}), "mixed bar MPI2")


if __name__ == "__main__":
    main()
