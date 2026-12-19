#!/usr/bin/env python3
"""Time local FE work and solve-to-convergence in two disposable source exports.

The --instrument step edits only an exported, unversioned source copy.
Keep the uninstrumented builds for CTest. See docs/development/FE_SPECIALIZATION.md.
"""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import time
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[4]
TIMER = """#pragma once
#include <mpi.h>
#include <cstdio>
namespace fe_probe {
inline double begin=0, local=0, apply=0;
inline int calls=0;
inline void finish(int iterations) {
    const double elapsed=MPI_Wtime()-begin;
    std::printf("fe_probe seconds=%.17g local=%.17g apply=%.17g calls=%d iterations=%d\\n",
        elapsed,local,apply,calls,iterations);
}
}
"""


def instrument(root):
    """Place identical timing boundaries around each solver's actual work."""
    root = root.resolve(strict=True)
    if (root / ".git").exists() or root == ROOT or (root / "src/fe_probe.hpp").exists():
        raise ValueError("Use a fresh git archive export, never the working tree")
    sources = {}

    def edit(path, anchor, before="", after="", first=False):
        file = root / "src" / path
        if file not in sources:
            header = "fe_probe.hpp" if file.parent == root / "src" else "../fe_probe.hpp"
            sources[file] = f'#include "{header}"\n' + file.read_text()
        text = sources[file]
        if not text.count(anchor) or (not first and text.count(anchor) != 1):
            raise ValueError(f"Missing or ambiguous timer location in {path}: {anchor}")
        sources[file] = text.replace(anchor, before + anchor + after, 1)

    # Time after mesh verification, including space/geometry preparation.
    edit("main.cpp", "const double input_seconds = std::chrono::duration<double>(Clock::now()-begin).count();",
         after="\n            fe_probe::begin=MPI_Wtime();")
    driver = "physics/scalar_driver.hpp"
    edit(driver, "evaluate(trial,state.accepted,workspace,rhs_only);",
         before="const double local_start=MPI_Wtime();\n        ",
         after="\n        fe_probe::local+=MPI_Wtime()-local_start;")
    edit(driver, "trial.solved=system->solve(config.solver,true);",
         after="\n            fe_probe::finish(trial.solved.iterations);")
    volume = "physics/scalar3d.cpp"
    marker = ("validate_scalar3d_geometry(xyz,N);" if "visit_volume_cells(" in (root/"src"/volume).read_text()
              else "const auto quadrature=make_scalar3d_quadrature(xyz,cell.vertices);")
    edit(volume, marker, before="const double local_start=MPI_Wtime();\n            ")
    edit(volume, "contributions.push_back(contribution);", first=True,
         before="fe_probe::local+=MPI_Wtime()-local_start;\n            ")
    edit(volume, "auto solved=system.solve(solver,true);", after="\n    fe_probe::finish(solved.iterations);")
    high = "physics/scalar_hex.cpp"
    edit(high, "cell.quadrature=make_hex_qdata(cell.geometry,config.diffusivity);",
         before="const double local_start=MPI_Wtime();\n            ")
    edit(high, "cell.diagonal=hex_diagonal(op.basis,cell.quadrature);",
         after="\n            fe_probe::local+=MPI_Wtime()-local_start;")
    edit(high, "PetscCall(VecGetArrayRead(in,&a));PetscCall(VecGetArray(out,&b));",
         after="\n        const double apply_start=MPI_Wtime();")
    edit(high, "PetscCall(VecRestoreArray(out,&b));PetscCall(VecRestoreArrayRead(in,&a));",
         before="fe_probe::apply+=MPI_Wtime()-apply_start; ++fe_probe::calls;\n        ")
    edit(high, "EONSIM_PETSC(KSPGetIterationNumber(solver.get(),&iterations));",
         after="\n    fe_probe::finish(iterations);")
    edit("physics/fluid.cpp", "kernel_seconds+=std::chrono::duration<double>(insert_begin-kernel_begin).count();",
         after="\n                    if(!j)fe_probe::local+=std::chrono::duration<double>(insert_begin-kernel_begin).count();")
    edit("physics/fluid.cpp", "result.nonlinear=system.solve(config.solver,accepted,bc,prescribed,assemble,phases);",
         after="\n        fe_probe::finish(0);")
    (root / "src/fe_probe.hpp").write_text(TIMER)
    for path, content in sources.items():
        path.write_text(content)


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def case_files(folder, model, shape, degree, n):
    folder.mkdir()
    mesh = folder / "mesh.msh"
    data = dict(mesh=mesh.name, output="solution.vtu")
    if model == "2d":
        generator = module("plane", "cases/scalar2d/generate.py")
        case = generator.generate(folder, n, shape, "4.1", True, False)
        data = json.loads(case.read_text())
        data["scalar2d"].update(degree=degree, manufactured="quadratic" if degree == 1 else "sine")
        cells = (2*n*n if shape == "tri" else n*n+n*((n+1)//2))
    else:
        generator = module("volume", "cases/mechanics/generate.py")
        cells = sum(generator.write_mesh(mesh, shape, n).values())
        if model == "fluid":
            data["fluid"] = dict(mode="steady", density=1, viscosity=1, pressure_drop=1)
        else:
            data["scalar3d"] = dict(degree=degree, diffusivity=1.3,
                                    assembly="partial_assembly" if degree > 1 else "assembled",
                                    manufactured="sine" if degree > 1 else "quadratic",
                                    boundaries=[dict(region=str(i), type="dirichlet") for i in range(1, 7)])
    data["solver"] = dict(relative_tolerance=1e-10, absolute_tolerance=1e-12,
                          maximum_iterations=30 if model == "fluid" else 1500)
    case = folder / "case.json"
    case.write_text(json.dumps(data, indent=2) + "\n")
    return case, cells


def read_fields(path, model, degree, cells):
    tree = ET.parse(path)
    piece = tree.find(".//Piece")
    nodes = int(piece.get("NumberOfPoints"))
    factor = degree**3 if model == "3d" else 1
    if nodes < 1 or int(piece.get("NumberOfCells")) != cells*factor:
        raise ValueError(f"Wrong mesh in {path}")
    fields = {a.get("Name"): a.text.split() for a in piece.findall("./PointData/DataArray")}
    expected = ({"velocity": 3, "pressure": 1, "momentum_residual": 3} if model == "fluid"
                else {"scalar" if model == "3d" and degree > 1 else "u": 1})
    # Mesh order must match exactly before comparing by position.
    signature = [a.text.split() for a in piece.findall("./Points/DataArray") + piece.findall("./Cells/DataArray")]
    signature.extend((a.get("Name"), a.text.split()) for a in piece.findall("./PointData/DataArray")
                     if a.get("type", "").lower().startswith(("int", "uint")))
    values = {k: list(map(float, fields[k])) for k in expected}
    for k, v in values.items():
        if len(v) != nodes * expected[k] or not all(map(math.isfinite, v)):
            raise ValueError(f"Invalid field {k} in {path}")
    return nodes, signature, values


def record(text, prefix):
    line, = [s for s in text.splitlines() if s.startswith(prefix)]
    return dict(re.findall(r"(\w+)=(\S+)", line))


def analyze(text, model, degree, cells):
    if "status=success" not in text or "step_retry=" in text:
        raise ValueError("Missing successful solve")
    p = record(text, "fe_probe ")
    times = {"solve": float(p["seconds"]), "element": float(p["local"])}
    counts = {"iterations": int(p["iterations"])}
    if model == "fluid":
        r = record(text, "solver_report ")
        e = record(text, "fluid_element_report ")
        step = record(text, "fluid_step=")
        if int(e["local_cells"]) != cells or int(r["ranks"]) != 1 or min(int(r[k]) for k in ("snes_reason", "ksp_reason")) <= 0:
            raise ValueError("Bad fluid solver report")
        times.update(residual_only=times["element"], element=float(e["kernel_seconds"]), assembly=float(r["assembly_seconds"]),
                     linear=float(r["linear_seconds"]), snes=float(r["solve_seconds"]))
        times["with_jacobian"] = times["element"] - times["residual_only"]
        counts.update(iterations=int(step["snes_iterations"]), linear=int(r["linear_iterations"]),
                      jacobian=int(e["jacobian_elements"]), residual=int(e["residual_elements"]))
        d = record(text, "inlet_flow=")
        metrics = {k: float(d[k]) for k in ("velocity_l2_error", "pressure_drop", "divergence_l2", "inlet_flow", "outlet_flow")}
        metrics["residual"] = float(step["residual"])
    else:
        prefix = ("scalar_step=" if degree == 1 else "scalar_p2 ") if model == "2d" else (
            "scalar3d " if degree == 1 else "scalar_hex ")
        d = record(text, prefix)
        metrics = {k: float(d[k]) for k in ("l2_error", "h1_error", "true_residual")}
        if model == "3d" and degree > 1:
            counts["applications"] = int(p["calls"])
            if counts["applications"] < 2 or int(d["iterations"]) != counts["iterations"]:
                raise ValueError("Incomplete partial assembly execution")
            times.update(apply=float(p["apply"]), ksp_and_residual=float(d["solve_seconds_max"]))
    if not all(math.isfinite(t) and t > 0 for t in times.values()) or not all(map(math.isfinite, metrics.values())):
        raise ValueError("Invalid measurement")
    return times, counts, metrics


def study(folder, versions, repeats, model, shape, degree, n):
    case, cells = case_files(folder, model, shape, degree, n)
    results, max_delta, first_counts = [], {}, None
    for pair in range(-1, repeats):
        observations = {}
        for name in (list(versions)[::-1] if pair % 2 else versions):
            label = f"{name}-{pair}"
            output = folder / (label + ".vtu")
            command = [versions[name], "-case", case, "-output", output]
            if model == "fluid":
                command.extend(["-solver_report", "-fluid_element_report"])
            start = time.perf_counter()
            proc = subprocess.run(command, cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                  text=True, timeout=120)
            duration = time.perf_counter()-start
            (folder / (label + ".log")).write_text(proc.stdout)
            if proc.returncode:
                raise RuntimeError(proc.stdout[-2000:])
            times, counts, metrics = analyze(proc.stdout, model, degree, cells)
            times["process"] = duration
            if first_counts is None:
                first_counts = counts
            if counts != first_counts:
                raise ValueError(f"Iteration or application counts changed: {counts} vs {first_counts}")
            observations[name] = read_fields(output, model, degree, cells)
            results.append(dict(pair=pair, version=name, seconds=times, metrics=metrics, counts=counts))
        a, b = observations["base"], observations["new"]
        if a[:2] != b[:2]:
            raise ValueError("Mesh order changed")
        for field, x in a[2].items():
            delta = max(abs(i-j) for i, j in zip(x, b[2][field], strict=True))
            max_delta[field] = max(max_delta.get(field, 0.), delta)
        for k in metrics:
            delta = abs(results[-1]["metrics"][k] - results[-2]["metrics"][k])
            max_delta[k] = max(max_delta.get(k, 0.), delta)
        if max(max_delta.values()) > 1.e-10:
            raise ValueError(f"Field or diagnostic mismatch: {max_delta}")
    summary = {}
    for k in times:
        before, after = [[r["seconds"][k]*1000 for r in results if r["version"] == v and r["pair"] >= 0]
                         for v in ("base", "new")]
        summary[k] = dict(base_ms=median(before), new_ms=median(after),
                          change_pct=100*(median(after)/median(before)-1),
                          faster_pairs=sum(y < x for x, y in zip(before, after)))
    return dict(cells=cells, points=a[0], n=n, mesh_sha256=sha(folder/"mesh.msh"), case=json.loads(case.read_text()),
                max_abs_delta=max_delta, medians=summary, runs=results)


CASES = {
    "scalar3d-hybrid": ("3d", "hybrid", 1, 10),
    "scalar2d-mixed": ("2d", "mixed", 1, 64),
    "scalar2d-p2": ("2d", "tri", 2, 36),
    "hex-q2": ("3d", "hex", 2, 8),
    "hex-q3": ("3d", "hex", 3, 6),
    "fluid-tet": ("fluid", "tet", 1, 8),
    "fluid-hex": ("fluid", "hex", 1, 8),
    "fluid-hybrid": ("fluid", "hybrid", 1, 8),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("instrument", "base", "new", "work"):
        parser.add_argument("--"+key, type=Path)
    parser.add_argument("--pairs", type=int, default=10)
    parser.add_argument("--cpu", type=int)
    parser.add_argument("--cases", nargs="+", choices=list(CASES), default=list(CASES))
    args = parser.parse_args()
    if args.instrument:
        instrument(args.instrument)
        return
    if not all((args.base, args.new, args.work)) or args.pairs < 1:
        parser.error("Supply --base --new --work and a positive pair count")
    cpu = min(os.sched_getaffinity(0)) if args.cpu is None else args.cpu
    os.sched_setaffinity(0, {cpu})
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    versions = dict(base=args.base.resolve(strict=True), new=args.new.resolve(strict=True))
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    result = dict(cpu=cpu, pairs=args.pairs, warmup_pairs=1,
                  sha256={k: sha(v) for k, v in versions.items()}, results={})
    for key in args.cases:
        row = study(work/key, versions, args.pairs, *CASES[key])
        result["results"][key] = row
        (work/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(key, {k: round(x["change_pct"], 2) for k, x in row["medians"].items()},
              "max delta", max(row["max_abs_delta"].values()), flush=True)


if __name__ == "__main__":
    main()
