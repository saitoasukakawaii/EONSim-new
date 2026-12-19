#!/usr/bin/env python3
"""Paired one-core comparison of two EONSim executables on identical volume inputs."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "cases/mechanics"))
from generate import write_mesh

PROBLEMS = {
    "fluid": dict(mode="steady", density=1, viscosity=1, pressure_drop=1),
    "solid": dict(mode="unload", dt=.01, steps=3, young=100, poisson=.3, density=1, traction=1),
}
FIELDS = {
    "fluid": ("velocity", "pressure", "momentum_residual"),
    "solid": ("displacement", "velocity", "acceleration", "momentum_residual"),
}
THREADS = {key: "1" for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def finite(value):
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"Nonfinite diagnostic {value}")
    return number


def fields(path, problem, nodes, cells, vtk):
    root = ET.parse(path)
    kinds = root.find(".//Cells/DataArray[@Name='types']").text.split()
    arrays = {a.get("Name"): a.text.split() for a in root.findall(".//PointData/DataArray")}
    ids = list(map(int, arrays["mesh_node_id"]))
    if (len(kinds) != cells or set(kinds) != {vtk} or len(ids) != nodes or
            set(ids) != set(range(1, nodes+1)) or set(arrays["owner"]) != {"0"}):
        raise AssertionError(f"Unexpected mesh, ownership or topology in {path}")
    order = sorted(range(nodes), key=ids.__getitem__)
    result = {}
    for name in FIELDS[problem]:
        width = 1 if name == "pressure" else 3
        if len(arrays[name]) != width*nodes:
            raise AssertionError(f"Invalid {name} width in {path}")
        result[name] = [finite(arrays[name][width*i+c]) for i in order for c in range(width)]
    return result


def parse(text, problem, cells):
    def records(prefix):
        return [dict(re.findall(r"(\w+)=(\S+)", line)) for line in text.splitlines()
                if line.startswith(prefix)]

    reports = records("solver_report ")
    marker = problem + "_step"
    steps = records(marker + "=")
    expected = [1] if problem == "fluid" else [0, 1, 2, 3]
    if ("status=success" not in text or "step_retry=" in text or len(reports) != len(expected)
            or [int(s[marker]) for s in steps] != expected
            or any(int(r["ranks"]) != 1 or int(r["snes_reason"]) <= 0 or int(r["ksp_reason"]) <= 0
                   for r in reports)):
        raise AssertionError("Incomplete or unsuccessful solve; inspect the run log")
    iterations = [int(n) for n in re.findall(r"Nonlinear .*?converged.*?iterations\s+(\d+)", text)]
    if len(iterations) != len(expected):
        raise AssertionError("Missing PETSc nonlinear convergence reports")
    times = {name: sum(finite(r[name]) for r in reports)
             for name in ("solve_seconds", "assembly_seconds", "linear_seconds")}
    counts = {"snes_iterations": iterations,
              "linear_iterations": [int(r["linear_iterations"]) for r in reports],
              "jacobian_assemblies": [int(r["jacobian_assemblies"]) for r in reports]}
    if problem == "fluid":
        if int(steps[0]["snes_iterations"]) != iterations[0]:
            raise AssertionError("SNES report and accepted step disagree")
        element, = records("fluid_element_report ")
        if int(element["local_cells"]) != cells or element["rank"] != "0" or element["step"] != "1":
            raise AssertionError("Inconsistent element report")
        for key in ("residual_elements", "jacobian_elements"):
            counts[key] = int(element[key])
            if counts[key] <= 0 or counts[key] % cells:
                raise AssertionError("Incomplete element traversal")
        for key in ("kernel_seconds", "insert_seconds"):
            times[key] = finite(element[key])
        diagnostic, = records("inlet_flow=")
        names = ("inlet_flow", "outlet_flow", "pressure_drop", "velocity_l2_error", "divergence_l2")
    else:
        diagnostic, = records("tip_displacement=")
        names = ("reaction_x", "tip_displacement")
    scalars = {name: finite(diagnostic[name]) for name in names}
    for step in steps:
        scalars["residual_" + step[marker]] = finite(step["residual"])
        if problem == "solid":
            scalars["total_energy_" + step[marker]] = finite(step["total_energy"])
    return times, counts, scalars


def difference(x, y):
    if x.keys() != y.keys():
        raise AssertionError("Output names differ")
    return {key: max(abs(a-b) for a, b in zip(x[key], y[key])) for key in x}


def study(folder, problem, kind, n, executables, repeats):
    folder.mkdir()
    mesh = folder / "cube.msh"
    cells = sum(write_mesh(mesh, kind, n).values())
    case = folder / "case.yaml"
    cfg = {"mesh": mesh.name, "output": "solution.vtu", problem: PROBLEMS[problem],
           "solver": {"relative_tolerance": 1.e-10, "absolute_tolerance": 1.e-12, "maximum_iterations": 30}}
    case.write_text(json.dumps(cfg, indent=2) + "\n")
    common = ["-case", str(case), "-solver_report", "-snes_converged_reason"]
    if problem == "fluid":
        common.append("-fluid_element_report")
    runs = []
    max_fields, max_scalars = {}, {}
    reference_counts = None
    counts_equal = True
    for index in range(-1, repeats):
        # Exclude one warmup pair per case. Reverse order at each measured pair.
        order = ("candidate", "baseline") if index % 2 else ("baseline", "candidate")
        pair = {}
        for version in order:
            label = ("warmup" if index < 0 else f"pair{index}") + "-" + version
            out = folder / (label + ".vtu")
            command = [str(executables[version]), *common, "-output", str(out)]
            with (folder / (label + ".log")).open("w") as log:
                start = time.perf_counter()
                proc = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, cwd=folder,
                                      env={**os.environ, **THREADS}, timeout=120)
                wall = time.perf_counter() - start
            if proc.returncode:
                raise RuntimeError(f"Solver failed, see {log.name}")
            times, counts, metrics = parse(Path(log.name).read_text(), problem, cells)
            times["wall_seconds"] = wall
            values = fields(out, problem, (n+1)**3, cells, "10" if kind == "tet" else "12")
            pair[version] = values, metrics
            if reference_counts is None:
                reference_counts = counts
            counts_equal &= counts == reference_counts
            runs.append(dict(version=version, pair=index, command=command, times=times, counts=counts,
                             diagnostics=metrics))
        x, a = pair["baseline"]
        y, b = pair["candidate"]
        for key, value in difference(x, y).items():
            max_fields[key] = max(max_fields.get(key, 0.), value)
        for key in a:
            max_scalars[key] = max(max_scalars.get(key, 0.), abs(a[key]-b[key]))

    measured = [run for run in runs if run["pair"] >= 0]
    timings = {}
    for key in measured[0]["times"]:
        base, new = (median(run["times"][key] for run in measured if run["version"] == version)
                     for version in ("baseline", "candidate"))
        timings[key] = dict(baseline=base, candidate=new,
                            change_percent=100*(new/base-1) if base else None)
    (folder / "runs.json").write_text(json.dumps(runs, indent=2, allow_nan=False) + "\n")
    return dict(cells=cells, nodes=(n+1)**3, case_sha256=sha(case), mesh_sha256=sha(mesh),
                medians=timings, identical_counts=counts_equal, counts=reference_counts,
                max_abs_field_delta=max_fields, max_abs_diagnostic_delta=max_scalars,
                run_file=f"{folder.name}/runs.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("baseline", "candidate", "work"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--n", type=int, default=7, help="Subdivisions per coordinate direction")
    parser.add_argument("--repeats", type=int, default=6, help="Measured pairs per case (minimum 5)")
    parser.add_argument("--cpu", type=int, help="Default is the first CPU allowed by Linux affinity")
    args = parser.parse_args()
    if args.n < 2 or args.repeats < 5:
        parser.error("Use n >= 2 and at least five measured pairs")
    if not hasattr(os, "sched_getaffinity"):
        parser.error("Use Linux or WSL to fix the CPU affinity")
    allowed = os.sched_getaffinity(0)
    cpu = min(allowed) if args.cpu is None else args.cpu
    if cpu not in allowed:
        parser.error(f"CPU {cpu} not available")
    os.sched_setaffinity(0, {cpu})
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    executables = {name: getattr(args, name).resolve(strict=True) for name in ("baseline", "candidate")}
    summary = dict(cpu=cpu, threads=THREADS, n=args.n, measured_pairs=args.repeats, warmup_pairs=1,
                   executables={key: dict(path=str(exe), sha256=sha(exe)) for key, exe in executables.items()},
                   change_percent="100 * (candidate median / baseline median - 1)", results={})
    for kind in ("tet", "hex"):
        for problem in PROBLEMS:
            key = kind + "-" + problem
            row = study(work/key, problem, kind, args.n, executables, args.repeats)
            summary["results"][key] = row
            (work/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
            print(key, json.dumps(row), flush=True)
    for key, row in summary["results"].items():
        if (not row["identical_counts"] or max(row["max_abs_field_delta"].values()) > 2e-8 or
                max(row["max_abs_diagnostic_delta"].values()) > 2e-8):
            raise AssertionError(f"Non-equivalent results for {key}; inspect {work/'summary.json'}")


if __name__ == "__main__":
    main()
