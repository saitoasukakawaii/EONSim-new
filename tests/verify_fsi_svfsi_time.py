"""Check both accepted endpoints and restart against the independent nodal recurrences."""
import argparse
import csv
import json
import math
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cases/fsi"))
from generate_domains import generate


def read_states(path, fields):
    root = ET.parse(path)
    arrays = {a.get("Name"): a.text.split() for a in root.findall(".//PointData/DataArray")}
    connectivity = root.find('.//Cells/DataArray[@Name="connectivity"]')
    states = {}
    for i in set(map(int, connectivity.text.split())):
        states[int(arrays["mesh_node_id"][i])] = tuple(
            tuple(map(float, arrays[name][3*i:3*i+3])) for name in fields
        )
    return states


def close(value, expected):
    if not math.isclose(value, expected, abs_tol=3e-13, rel_tol=2e-10):
        raise AssertionError(f"{value:.17g} differs from {expected:.17g}")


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
        wall = read_states(work/f"full_step{step}_solid.vtu",
                           ("displacement", "velocity", "algorithmic_acceleration"))
        grid = read_states(work/f"full_step{step}.vtu",
                           ("mesh_displacement", "mesh_velocity", "mesh_algorithmic_acceleration"))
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
        for filename, names, uninterrupted in (
            ("resumed_solid.vtu", ("displacement", "velocity", "algorithmic_acceleration"), previous_wall),
            ("resumed.vtu", ("mesh_displacement", "mesh_velocity", "mesh_algorithmic_acceleration"), previous_grid)
        ):
            resumed = read_states(work/filename, names)
            assert resumed.keys() == uninterrupted.keys()
            for node in resumed:
                for values, expected in zip(resumed[node], uninterrupted[node]):
                    for x, y in zip(values, expected):
                        close(x, y)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", required=True)
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    for candidate in (False, True):
        check_case(args.executable, args.work/("candidate" if candidate else "default"), candidate)
