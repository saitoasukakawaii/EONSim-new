"""Hex8 warped pressure equilibrium, accelerated plug flow and invalid pressure gauge."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/scalar3d"))
from generate import write_mesh

B = 0.2
VOLUME = 2 + B
MEAN_X = (2 + 4*B/3) / VOLUME
SPEED, DT, PRESSURE = 0.2, 0.1, 2.5


def warped_mesh(path):
    """Map z to z(1+Bxy) and deliberately reverse the supplied Quad4 windings."""
    xyz, cells, faces, ids = write_mesh(path, kind="hex", subdivisions=2)
    lines = path.read_text().splitlines()
    start = lines.index("$Nodes") + 2
    for i, (node, (x, y, z)) in enumerate(zip(ids, xyz)):
        lines[start+i] = f"{node} {x} {y} {z*(1+B*x*y):.17g}"
    start = lines.index("$Elements") + 2
    for i in range(start, start+len(faces)):
        row = lines[i].split()
        lines[i] = " ".join(row[:-4] + row[-4:][::-1])
    path.write_text("\n".join(lines) + "\n")
    return {node: x for node, (x, _, _) in zip(ids, xyz)}, len(cells), len(faces)


def top_moments():
    # Independent tensor Simpson integration of the graph z=1+Bxy.
    n = 128
    weights = [1] + [4 if i % 2 else 2 for i in range(1, n)] + [1]
    area = moment = 0.
    for i, wi in enumerate(weights):
        for j, wj in enumerate(weights):
            x, y = 2*i/n, j/n
            da = 2*wi*wj*math.sqrt(1+B*B*(x*x+y*y))/(9*n*n)
            area += da
            moment += x*da
    return area, moment/area


def run(command, error=None):
    proc = subprocess.run(list(map(str, command)), stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, timeout=60)
    if error is None:
        if proc.returncode or "status=success" not in proc.stdout:
            raise RuntimeError(proc.stdout)
    elif proc.returncode == 0 or error not in proc.stdout:
        raise AssertionError(f"Expected rejection {error}\n{proc.stdout}")
    return proc.stdout


def check(path, ranks, text, mesh, transient):
    x_by_id, cells, faces = mesh
    speed = SPEED if transient else 0.

    def pressure(x):
        # A single BE step from rest with rho=1 has dp/dx = -speed/dt.
        return speed/DT*(MEAN_X-x) if transient else PRESSURE

    errors = []
    owned = set()
    reaction_moment = 0.
    for rank in range(ranks):
        piece = path if ranks == 1 else path.with_name(f"{path.stem}_rank{rank}.vtu")
        volume = ET.parse(piece)
        surface = ET.parse(piece.with_name(piece.stem+"_boundary.vtu"))
        for grid, kind in ((volume, "12"), (surface, "9")):
            types = grid.find(".//Cells/DataArray[@Name='types']").text.split()
            if set(types) != {kind}:
                raise AssertionError(f"Unexpected VTK cell type in {piece}: {types}")
            if kind == "12":
                cells -= len(types)
            else:
                faces -= len(types)
        data = {a.get("Name"): a.text.split() for a in volume.findall(".//PointData/DataArray")}
        for i, node in enumerate(map(int, data["mesh_node_id"])):
            x = x_by_id[node]
            for c, target in enumerate((speed, 0., 0.)):
                errors.append(abs(float(data["velocity"][3*i+c])-target))
            errors.append(abs(float(data["pressure"][i])-pressure(x)))
            if int(data["owner"][i]) == rank:
                if node in owned:
                    raise AssertionError(f"Duplicate owner of node {node}")
                owned.add(node)
                reaction_moment += x*float(data["momentum_residual"][3*i])
    if cells or faces or owned != x_by_id.keys():
        raise AssertionError("Incomplete Hex8/Quad4 output or missing owner")
    # Test the pressure shift in the reactions using the virtual velocity (x,0,0).
    if transient:
        errors.append(abs(reaction_moment - speed/DT*VOLUME*MEAN_X))

    area, top_x = top_moments()
    areas = (1., 1+B, 2., 2+2*B, 2., area)
    mean_x = (0., 2., 1., (2+8*B/3)/(2+2*B), 1., top_x)
    flux = (-speed, (1+B)*speed, 0., 0., 0., -B*speed)
    rows = re.findall(r"boundary_tag=(\d+) area=(\S+) outward_flow=(\S+) mean_pressure=(\S+)", text)
    if sorted(int(row[0]) for row in rows) != list(range(1, 7)):
        raise AssertionError(text)
    for tag, measure, flow, mean in rows:
        i = int(tag)-1
        errors.extend((abs(float(measure)-areas[i]), abs(float(flow)-flux[i]),
                       abs(float(mean)-pressure(mean_x[i]))))
    for name in ("net_outward_flow", "divergence_l2"):
        errors.append(abs(float(re.search(name+r"=(\S+)", text)[1])))
    if not all(error < 2e-9 for error in errors):
        raise AssertionError(f"{path}: invalid field, reaction or integral, max error {max(errors)}")
    print(path.stem, "max error", max(errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    path = work/"warped.msh"
    mesh = warped_mesh(path)
    partition = work/"partition"
    natural = dict(mode="stokes", boundaries=[
        dict(tag=t, type="velocity", value=[0, 0, 0]) if t == 5 else
        dict(tag=t, type="pressure", value=PRESSURE) for t in range(1, 7)])
    plug = dict(mode="transient", dt=DT, steps=1, pressure_normalization="mean", boundaries=[
        dict(tag=t, type="velocity", value=[2*SPEED, 0, 0], ramp_time=2*DT) for t in range(1, 7)])
    invalid = dict(natural, pressure_gauge=dict(node=min(mesh[0]), value=0))
    for name, fluid in (("pressure", natural), ("plug", plug), ("bad_gauge", invalid)):
        case = work/f"{name}.yaml"
        case.write_text(json.dumps(dict(mesh=str(path), output=str(work/"solution.vtu"), fluid=fluid,
                                       solver=dict(relative_tolerance=1e-11, absolute_tolerance=1e-13))))
        command = [args.executable, "-case", case]
        if name == "pressure":
            run(command + ["-prepare", partition, "-parts", 2])
        for ranks in (1, 2):
            prefix = command if ranks == 1 else [args.mpiexec, "-n", 2, *command, "-partition", partition]
            output = work/f"{name}{ranks}.vtu"
            if name == "bad_gauge":
                run(prefix, "Pressure gauge conflicts with free normal boundary")
            else:
                text = run(prefix + ["-output", output])
                check(output, ranks, text, mesh, name == "plug")


if __name__ == "__main__":
    main()
