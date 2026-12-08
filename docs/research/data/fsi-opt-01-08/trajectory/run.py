"""Run assembled direct/FGMRES comparisons on the compact matching-Tet4 fixture."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
sys.path.insert(0, str(ROOT / "cases/fsi"))
sys.path.insert(0, str(ROOT / "tests"))
from generate_domains import generate
from verify_fsi_svfsi_time import FLUID, GRID, WALL, read_states

ARMS = {
    "direct": ["-ksp_type", "preonly", "-pc_type", "lu", "-pc_factor_mat_solver_type", "superlu_dist"],
    "iterative": ["-pc_recipe", "physics", "-pc_plan_schur_approx", "nodal", "-ksp_type", "fgmres",
                  "-ksp_pc_side", "right", "-ksp_norm_type", "unpreconditioned", "-ksp_rtol", "1e-8",
                  "-ksp_atol", "1e-12", "-ksp_max_it", "100"],
}
DT = 1e-4
RTOL, ATOL = 1e-8, 1e-12


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def records(text, prefix):
    return [dict(re.findall(r"(\w+)=([^\s]+)", line)) for line in text.splitlines() if line.startswith(prefix)]


def audit(work, name, count, text, matrix_free=False):
    assert "status=success" in text and "step_retry=" not in text
    steps = records(text, "solver_report ")
    residuals = records(text, "linear_residual ")
    groups = records(text, "field_residual ")
    with (work / (name + ".csv")).open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len(steps) == count and len(groups) == 4 * count
    assert all(g["accepted"] == "1" for g in groups)
    iterations = list(map(int, re.findall(r"Linear solve converged due to \w+ iterations (\d+)", text)))
    assert len(iterations) == len(residuals)
    ratios = [float(r["norm"]) / max(ATOL, RTOL * float(r["rhs_norm"])) for r in residuals]
    assert all(0 <= ratio <= 1 for ratio in ratios)
    data = []
    cursor = 0
    for index, (step, row) in enumerate(zip(steps, rows), 1):
        assert int(row["step"]) == index and int(row["time_order"]) == 2
        assert all(math.isclose(float(row[key]), value, rel_tol=1e-14, abs_tol=1e-18)
                   for key, value in (("time", index * DT), ("accepted_dt", DT),
                                      ("evaluation_time", (index - 1 + 2 / 3) * DT)))
        assert min(float(row[k]) for k in row if k.endswith("_j")) > 0
        assert int(step["snes_reason"]) > 0 and int(step["ksp_reason"]) > 0 and int(step["matrix_free"]) == int(matrix_free)
        end = cursor + int(step["linear_completed"])
        assert end > cursor and sum(iterations[cursor:end]) == int(step["linear_iterations"])
        assert {f["name"] for f in groups[4*(index-1):4*index]} == {"velocity", "pressure", "mesh", "structure"}
        data.append((float(row["time"]), iterations[cursor:end], max(ratios[cursor:end])))
        cursor = end
    assert cursor == len(residuals)
    return data, {
        "dofs": int(steps[0]["dofs"]), "nnz": int(steps[0]["nnz"]), "newton_corrections": len(ratios),
        "linear_iterations": sum(iterations), "max_true_residual_to_gate": max(ratios),
        "outer_iterations_per_correction_range": [min(iterations), max(iterations)],
    }


def domain(work, prefix, step, suffix, fields, ranks=2):
    values = {}
    for rank in range(ranks):
        piece_suffix = f"_rank{rank}" if ranks > 1 else ""
        piece = read_states(work / f"{prefix}_step{step}{suffix}{piece_suffix}.vtu", fields)
        for node, state in piece.items():
            if node in values:
                assert values[node] == state
            values[node] = state
    assert values
    return values


def endpoint_metrics(left_run, right_run, step, ranks):
    """Compare active global node IDs; each run is a (directory, output stem) pair."""
    metrics = {}
    for suffix, fields in (("", FLUID + GRID), ("_solid", WALL)):
        left, right = [domain(directory, stem, step, suffix, fields, ranks)
                       for directory, stem in (left_run, right_run)]
        if left.keys() != right.keys():
            raise ValueError(f"Different node sets at step {step} on domain {suffix or 'fluid'}")
        nodes = sorted(left)
        for index, name in enumerate(fields):
            # The same rank partition is not required for node ordering.
            def components(states):
                return (x for node in nodes for x in states[node][index])
            width = 1 if name == "pressure" else 3
            if any(len(states[node][index]) != width for states in (left, right) for node in nodes):
                raise ValueError(f"Unexpected field width for {name} at step {step}")
            size = len(nodes)*width
            error = math.sqrt(math.fsum((x-y)**2 for x, y in zip(components(left), components(right))))
            norm = math.sqrt(math.fsum(x*x for x in components(left)))
            limit = ATOL*math.sqrt(size) + RTOL*norm
            metrics[("solid." if suffix else "fluid.") + name] = {
                "nodes": len(nodes), "components": size, "error_l2": error, "reference_l2": norm,
                "relative_l2": error/norm if norm else None, "limit_l2": limit,
                "passed": math.isfinite(error) and math.isfinite(limit) and error <= limit}
    return metrics


def compare(work, count, step, ranks=2, arms=("direct", "iterative")):
    left, right = ((work, arm + str(count)) for arm in arms)
    metrics = endpoint_metrics(left, right, step, ranks)
    for field, values in metrics.items():
        if not values["passed"] or values["relative_l2"] is None:
            raise ValueError(f"Step {step} {field}: {values}")
    return {key: v["relative_l2"] for key, v in metrics.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--mpiexec", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    exe, work = args.executable.resolve(), args.work.resolve()
    case = generate(work, n=2)
    shutil.copyfile(HERE / "case.json", case)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    subprocess.run([exe, "-case", case, "-prepare", work/"part", "-parts", "2"], env=env, check=True)
    result = {"scope": "Generated coupled slabs with fixture boundary conditions, 2 local ranks.",
              "binary_sha256": sha(exe), "case_sha256": sha(case),
              "mesh_sha256": {name: sha(work/name) for name in ("fluid.msh", "solid.msh")},
              "solver_options": ARMS, "ladder": []}
    series = []
    for count in (4, 20, 80):
        summary = {"steps": count, "arms": {}, "field_max_relative_l2": {}}
        data = {}
        for arm, flags in ARMS.items():
            prefix = arm + str(count)
            path = work / (prefix + ".log")
            command = [args.mpiexec, "-n", "2", exe, "-case", case, "-partition", work/"part",
                       "-stop_after", str(count), "-output", work/(prefix+".vtu"), "-linear_report",
                       "-solver_report", "-ksp_converged_reason", *flags]
            if arm == "iterative" and count == 4:
                command.append("-ksp_view")
            with path.open("w") as log:
                subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
            text = path.read_text()
            data[arm], summary["arms"][arm] = audit(work, prefix, count, text)
            if "-ksp_view" in command:
                assert "FieldSplit with MULTIPLICATIVE composition" in text
                assert "factorization FULL" in text and "user provided matrix" in text and "restart=30," in text
                prefixes = ("fluid_fieldsplit_velocity", "fluid_fieldsplit_pressure", "solid", "mesh")
                for leaf in prefixes:
                    matches = re.findall(r"PC Object: \(fieldsplit_" + leaf +
                                         r"_\) 2 MPI processes\s+type: gamg\s+type is MULTIPLICATIVE, levels=(\d+)", text)
                    assert matches
                    summary.setdefault("observed_gamg_levels", {})[leaf] = sorted(set(map(int, matches)))
        for step in range(1, count+1):
            direct, iterative = (data[arm][step-1] for arm in ARMS)
            assert direct[0] == iterative[0]
            errors = compare(work, count, step)
            for name, error in errors.items():
                prev = summary["field_max_relative_l2"].get(name)
                if prev is None or error > prev["value"]:
                    summary["field_max_relative_l2"][name] = {"step": step, "value": error}
            if count == 80:
                series.append({"step": step, "time": direct[0], "direct_ksp_iterations": " ".join(map(str,direct[1])),
                               "iterative_ksp_iterations": " ".join(map(str,iterative[1])),
                               "direct_max_residual_to_gate": direct[2], "iterative_max_residual_to_gate": iterative[2],
                               **errors})
        summary["final_time"] = data["iterative"][-1][0]
        result["ladder"].append(summary)
    with (work / "per-step.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=series[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(series)
    (work / "results.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
