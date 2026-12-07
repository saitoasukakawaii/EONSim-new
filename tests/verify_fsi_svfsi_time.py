"""Check both accepted endpoints and restart against the independent nodal recurrences."""
import argparse
import csv
import json
import math
import re
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/fsi"))
from generate_domains import generate

WALL = ("displacement", "velocity", "algorithmic_acceleration")
GRID = ("mesh_displacement", "mesh_velocity", "mesh_algorithmic_acceleration")
FLUID = ("velocity", "pressure", "fluid_algorithmic_acceleration")


def read_states(path, fields):
    root = ET.parse(path)
    arrays = {a.get("Name"): (a.text.split(), int(a.get("NumberOfComponents", 1)))
              for a in root.findall(".//PointData/DataArray")}
    connectivity = root.find('.//Cells/DataArray[@Name="connectivity"]')
    states = {}
    for i in set(map(int, connectivity.text.split())):
        states[int(arrays["mesh_node_id"][0][i])] = tuple(
            tuple(map(float, values[width*i:width*(i+1)])) for values, width in (arrays[name] for name in fields)
        )
    return states


def close(value, expected):
    if not math.isclose(value, expected, abs_tol=3e-13, rel_tol=2e-10):
        raise AssertionError(f"{value:.17g} differs from {expected:.17g}")


def compare_endpoints(work, first, second):
    for suffix, fields in ((".vtu", FLUID+GRID), ("_solid.vtu", WALL)):
        left = read_states(work/(first+suffix), fields)
        right = read_states(work/(second+suffix), fields)
        assert left.keys() == right.keys()
        for node in left:
            for values, expected in zip(left[node], right[node]):
                for x, y in zip(values, expected):
                    close(x, y)


def verify_cutback(prefix, case, cfg, work):
    # A real Newton iteration limit causes the large loaded hyperelastic step to fail.
    nominal = .04
    cfg["fsi"].update(dt=nominal, steps=2, pressure=20., material="neo_hookean")
    cfg["time_control"] = dict(max_retries=15, minimum_dt=1e-7, reduction=.5)
    case.write_text(json.dumps(cfg))
    limited = prefix+["-snes_max_it", "2", "-ksp_type", "preonly", "-pc_type", "lu"]
    checkpoint = str(work/"cutback-checkpoint")

    def run(name, *options):
        result = subprocess.run(limited+list(options)+["-output", str(work/(name+".vtu"))],
                                text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (work/(name+".log")).write_text(result.stdout)
        if result.returncode:
            raise RuntimeError(result.stdout)
        return result.stdout

    first = run("cutback", "-stop_after", "1", "-checkpoint", checkpoint)
    retries = re.findall(r"^step_retry=\d+ time=(\S+) next_dt=(\S+)", first, re.M)
    assert retries and all(float(t) == 0. for t, _ in retries), first
    second = run("cutback-resumed", "-restart", checkpoint, "-stop_after", "2")
    # The accepted h includes any further cutback of the second step.
    schedule = [float(h) for h in re.findall(r"^fsi_step=\d+ time=\S+ accepted_dt=(\S+)", first+"\n"+second, re.M)]
    assert len(schedule) == 2 and 0 < schedule[0] < nominal and schedule[1] > 0, schedule
    cfg["time_control"] = dict(step_sizes=schedule, max_retries=0)
    case.write_text(json.dumps(cfg))
    replay = run("cutback-replay", "-stop_after", "2")
    replayed = [float(h) for h in re.findall(r"^fsi_step=\d+ time=\S+ accepted_dt=(\S+)", replay, re.M)]
    assert replayed == schedule and "step_retry=" not in replay
    compare_endpoints(work, "cutback", "cutback-replay_step1")
    compare_endpoints(work, "cutback-resumed", "cutback-replay_step2")


def verify_step(states, previous, mesh_interior, be, candidate, h):
    zero = ((0., 0., 0.),) * 3
    for node, current in states.items():
        d, v, acc = current
        dn, vn, an = previous[node] if previous else zero
        gamma, beta = ((2/3, 49/144) if candidate and node not in mesh_interior
                       else (5/6, 4/9))
        for k in range(3):
            if be:
                close(v[k], vn[k]+h*acc[k])
                close(d[k], dn[k]+h*v[k])
            else:
                close(v[k], vn[k]+h*((1-gamma)*an[k]+gamma*acc[k]))
                close(d[k], dn[k]+h*vn[k]+h*h*((.5-beta)*an[k]+beta*acc[k]))


def check_case(executable, work, candidate):
    case = generate(work)
    cfg = json.loads(case.read_text())
    h = cfg["fsi"]["dt"]
    cfg["time"] = {"scheme": "generalized_alpha", "rho_infinity": .5}
    cfg["fsi"].update(steps=2, output_interval=1, stabilization_tau=.05)
    if candidate:
        cfg["fsi"]["svfsi_time_integration"] = True
    case.write_text(json.dumps(cfg))
    prefix = [executable, "-case", str(case)]
    subprocess.run(prefix+["-prepare", str(work/"part"), "-parts", "1"], check=True)
    prefix += ["-partition", str(work/"part")]
    subprocess.run(prefix+["-output", str(work/"full.vtu")], check=True)
    previous_wall, previous_grid = {}, {}
    for step in (1, 2):
        wall = read_states(work/f"full_step{step}_solid.vtu", WALL)
        grid = read_states(work/f"full_step{step}.vtu", GRID)
        interface = grid.keys() & wall.keys()
        interior = grid.keys() - interface
        assert interface and interior
        for subset in (interface, interior):
            assert max(abs(x) for node in subset for x in grid[node][1]) > 1e-9
        for node in interface:
            for values, expected in zip(grid[node], wall[node]):
                for x, y in zip(values, expected):
                    close(x, y)
        be = step == 1 and not candidate
        verify_step(wall, previous_wall, set(), be, candidate, h)
        verify_step(grid, previous_grid, interior, be, candidate, h)
        previous_wall, previous_grid = wall, grid
    with (work/"full.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    assert [int(row["time_order"]) for row in rows] == ([2, 2] if candidate else [1, 2])
    for i, row in enumerate(rows):
        af = 1 if i == 0 and not candidate else 2/3
        close(float(row["evaluation_time"]), (i+af)*h)
        assert min(float(row[name]) for name in ("endpoint_min_fluid_j", "endpoint_min_solid_j")) > 0
    if candidate:
        restart = str(work/"checkpoint")
        subprocess.run(prefix+["-stop_after", "1", "-checkpoint", restart,
                               "-output", str(work/"part1.vtu")], check=True)
        subprocess.run(prefix+["-restart", restart, "-output", str(work/"resumed.vtu")], check=True)
        compare_endpoints(work, "resumed", "full_step2")
        cfg["fsi"]["svfsi_time_integration"] = False
        case.write_text(json.dumps(cfg))
        mismatch = subprocess.run(prefix+["-restart", restart, "-output", str(work/"mismatch.vtu")],
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if mismatch.returncode == 0 or "Checkpoint mesh/partition/physics mismatch" not in mismatch.stdout:
            raise AssertionError("Switching the wall time scheme must reject the saved history: "+mismatch.stdout)
        cfg["fsi"]["svfsi_time_integration"] = True
        verify_cutback(prefix, case, cfg, work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", required=True)
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    for candidate in (False, True):
        check_case(args.executable, args.work/("candidate" if candidate else "default"), candidate)
