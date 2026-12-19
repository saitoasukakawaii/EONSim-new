"""Check circular-pipe flow, wall impermeability, refinement and MPI agreement."""
import argparse
import math
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

CASE_DIR = Path(__file__).resolve().parents[1] / "cases/hex8"
sys.path.insert(0, str(CASE_DIR))
from generate_pipe import write_mesh

# Independent of the generator. The computed domain is a regular polygon
# inscribed in this circle, so compare against the circle under refinement.
RADIUS, LENGTH, MU, DROP = 0.005, 0.020, 0.004, 0.2
FLOW = math.pi * RADIUS**4 * DROP / (8 * MU * LENGTH)
PEAK = DROP * RADIUS**2 / (4 * MU * LENGTH)


def run(command, log):
    result = subprocess.run(list(map(str, command)), text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=90)
    log.write_text(result.stdout)
    if result.returncode or "status=success" not in result.stdout:
        raise RuntimeError(result.stdout)
    return result.stdout


def check(text, output, m, ranks):
    records = re.findall(r"boundary_tag=(\d+) area=(\S+) outward_flow=(\S+) mean_pressure=(\S+)", text)
    if sorted(int(row[0]) for row in records) != [1, 2, 3]:
        raise AssertionError(text)
    data = {int(tag): tuple(map(float, values)) for tag, *values in records}
    sides = 8*m
    end_area = sides * RADIUS**2 * math.sin(2*math.pi/sides) / 2
    wall_area = 2*sides * RADIUS * LENGTH * math.sin(math.pi/sides)
    for tag, target in enumerate((end_area, end_area, wall_area), 1):
        if not math.isclose(data[tag][0], target, rel_tol=1e-11):
            raise AssertionError(f"Wrong surface measure for tag {tag}: {data}")
    qin, qout, wall = -data[1][1], data[2][1], data[3][1]
    balance = (abs(qin-qout) + abs(wall)) / FLOW
    drop = data[1][2] - data[2][2]
    if not (qin > 0 and qout > 0 and balance < 1e-7 and abs(drop/DROP-1) < 0.15):
        raise AssertionError(f"Flux balance or pressure drop failed: {data}")

    # Recover owner values by the persistent input ids, independent of partition.
    field = {}
    count = 0
    center = None
    for rank in range(ranks):
        path = output if ranks == 1 else output.with_name(f"{output.stem}_rank{rank}.vtu")
        root = ET.parse(path)
        kinds = root.find(".//Cells/DataArray[@Name='types']").text.split()
        if set(kinds) != {"12"}:
            raise AssertionError(f"Non-Hex8 volume output: {path}")
        count += len(kinds)
        xyz = list(map(float, root.find(".//Points/DataArray").text.split()))
        values = {a.get("Name"): a.text.split() for a in root.findall(".//PointData/DataArray")}
        for i, node in enumerate(map(int, values["mesh_node_id"])):
            if int(values["owner"][i]) == rank:
                if node in field:
                    raise AssertionError(f"Duplicate node owner: {node}")
                field[node] = tuple(float(u)/PEAK for u in values["velocity"][3*i:3*i+3]) + (
                    float(values["pressure"][i])/DROP,)
                if math.dist(xyz[3*i:3*i+3], (0, 0, LENGTH/2)) < 1e-12:
                    center = field[node][2]
    expected_nodes = ((2*m+1)**2 + 8*m*m) * (8*m+1)
    if (count != 96*m**3 or len(field) != expected_nodes or
            not all(math.isfinite(v) for row in field.values() for v in row)):
        raise AssertionError("Missing Hex8 cells, missing nodes or nonfinite field")
    error = abs(qout/FLOW - 1)
    if center is None or abs(center-1) > .12/m**2:
        raise AssertionError(f"Unexpected mid-pipe centerline speed ratio {center}")
    print(f"{count} Hex8, ranks={ranks}, Q={qout:.12g}, relative error={error:.6g}, "
          f"relative imbalance={balance:.3g}, pressure drop={drop:.8g}, centerline={center*PEAK:.12g}", flush=True)
    return error, field


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--mpiexec", required=True)
    args = parse_work_args(parser)
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    errors = []
    for m in (1, 2, 4):
        mesh = work / f"pipe{m}.msh"
        write_mesh(mesh, m)
        base = [args.executable, "-case", CASE_DIR/"pipe.yaml", "-mesh", mesh]
        out = work / f"pipe{m}.vtu"
        serial = run([*base, "-output", out], out.with_suffix(".log"))
        error, field = check(serial, out, m, 1)
        errors.append(error)
        if m == 1:
            part = work / "partition"
            run([*base, "-prepare", part, "-parts", 2], work/"prepare.log")
            out = work / "pipe-mpi.vtu"
            parallel = run([args.mpiexec, "-n", 2, *base, "-partition", part, "-output", out],
                           out.with_suffix(".log"))
            _, other = check(parallel, out, m, 2)
            if field.keys() != other.keys() or any(
                abs(a-b) > 2e-8 for node in field for a, b in zip(field[node], other[node])
            ):
                raise AssertionError("Serial/MPI velocity or pressure mismatch")
    if not (errors[1] < min(0.10, 0.5*errors[0]) and errors[2] < min(.015, .5*errors[1])):
        raise AssertionError(f"Insufficient convergence to Hagen-Poiseuille Q={FLOW}: {errors}")


if __name__ == "__main__":
    main()
