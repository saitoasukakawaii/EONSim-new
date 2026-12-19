"""Profile matched direct/FGMRES runs or recover solver costs from the official direct archive."""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import subprocess
import time

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]
# Both drivers are named run.py. Reuse the trajectory residual and field checks.
spec = importlib.util.spec_from_file_location("fsi_trajectory", DATA / "fsi-opt-01-08/trajectory/run.py")
trajectory = importlib.util.module_from_spec(spec)
spec.loader.exec_module(trajectory)

SOLVER_TIMES = ("solve_seconds", "assembly_seconds", "ghost_seconds", "setup_seconds",
                "schur_setup_seconds", "linear_seconds", "linear_diagnostic_seconds", "finalize_seconds")
PHASES = ("before_attempt_seconds", "prepare_seconds", "nonlinear_seconds", "observe_commit_seconds",
          "checkpoint_seconds", "output_report_seconds")
EVENTS = {"summary", "PCSetUp", "PCApply", "MatMult", "VecMDot", "VecDot", "VecNorm", "EonOuterOrthog",
          "FSIFluidAleJac", "FSISolidJac", "FSIInsert"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        hasher = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            hasher.update(block)
        return hasher.hexdigest()


def nonnegative(row, name):
    value = float(row[name])
    require(math.isfinite(value) and value >= 0, f"Invalid measurement {name}={value}")
    return value


def summarize(reports, ranks):
    require(reports and all(int(r["ranks"]) == ranks for r in reports), "Unexpected MPI size")
    require(all(r["dofs"] == reports[0]["dofs"] for r in reports), "DoF count changed")
    return {"steps": len(reports), "ranks": ranks, "dofs": int(reports[0]["dofs"]),
            "newton_corrections": sum(int(r["linear_completed"]) for r in reports),
            "ksp_iterations": sum(int(r["linear_iterations"]) for r in reports),
            "sum_of_step_rank_max_seconds": {key: sum(nonnegative(r, key) for r in reports)
                                             for key in SOLVER_TIMES},
            "maximum_rank_peak_rss_bytes": max(nonnegative(r, "peak_rss_max_bytes") for r in reports),
            "max_step_sum_of_rank_peaks_bytes": max(nonnegative(r, "peak_rss_sum_bytes") for r in reports)}


def archived(directory):
    index = json.loads((directory / "index.json").read_text())
    require(index["state"] == "complete" and len(index["steps"]) == 80, "Incomplete trajectory index")
    rows = []
    for step, item in enumerate(index["steps"], 1):
        require(item["step"] == step and item["state"] == "verified", f"Unverified step {step}")
        log = directory / "steps" / f"step-{step:03}-job-{item['job']}" / "solver.stdout"
        receipt = item["evidence"]["step-evidence.sha256"]
        manifest = directory / receipt["member"]
        require(digest(manifest) == receipt["sha256"], f"Archived manifest mismatch at step {step}")
        stdout_sum, = (line.split()[0] for line in manifest.read_text().splitlines()
                       if line.split()[1] == "./solver.stdout")
        require(digest(log) == stdout_sum, f"Archived stdout mismatch at step {step}")
        text = log.read_text()
        report, = trajectory.records(text, "solver_report ")
        accepted, = trajectory.records(text, "fsi_step=")
        require(int(accepted["fsi_step"]) == step and int(report["linear_completed"]) == item["corrections"]
                and int(report["snes_reason"]) > 0 and int(report["ksp_reason"]) > 0
                and report["ksp"] == "preonly" and report["pc"] == "lu"
                and "status=success" in text, f"Unexpected archived solver result at step {step}")
        rows.append(report)
    return {"origin": "FSI-VAL-01 archived direct solve, restarted per step",
            "source_sha": index["source_sha"], "binary_sha256": index["binary_sha256"],
            "archive_index_sha256": digest(directory / "index.json"), **summarize(rows, 32)}


def petsc_events(path, ranks):
    measurements = {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            event = row["Event Name"]
            if row["Stage Name"] != "Main Stage" or event not in EVENTS:
                continue
            rank = int(row["Rank"])
            group = measurements.setdefault(event, {})
            require(0 <= rank < ranks and rank not in group, f"Duplicate or invalid rank for {event}")
            group[rank] = row
    require({"summary", "MatMult", "PCSetUp"} <= measurements.keys(), "Incomplete PETSc event log")
    result = {}
    for event, rows in measurements.items():
        require(len(rows) == ranks, f"Missing rank data for {event}")
        times = [nonnegative(row, "Time") for row in rows.values()]
        mean_time = math.fsum(times)/ranks
        item = {"max_rank_time_seconds": max(times), "mean_rank_time_seconds": mean_time,
                "max_over_mean_time": max(times)/mean_time if mean_time else None}
        for label, column in (("calls", "Count"), ("messages", "Num Messages"),
                              ("message_bytes", "Message Length"), ("reductions", "Num Reductions")):
            item["max_rank_" + label] = int(max(nonnegative(row, column) for row in rows.values()))
        result[event] = item
    return result


def profile(args):
    work, case, part, exe = (p.resolve() for p in (args.work, args.case, args.partition, args.executable))
    manifest = part / "manifest.yaml"
    ranks = int(re.search(r"^ranks:\s*(\d+)$", manifest.read_text(), re.M)[1])
    work.mkdir(parents=True, exist_ok=False)
    result = {"origin": "paired cold starts", "binary_sha256": digest(exe), "case_sha256": digest(case),
              "partition_sha256": {p.name: digest(p) for p in [manifest, *(part/f"rank_{r}.h5" for r in range(ranks))]},
              "solver_options": trajectory.ARMS, "windows": []}
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for count in args.steps:
        window = {"steps": count, "arms": {}}
        for arm, flags in trajectory.ARMS.items():
            name = arm + str(count)
            event_path = work / (name + "-events.csv")
            command = [args.mpiexec, "-n", str(ranks), exe, "-case", case, "-partition", part, "-output",
                       work/(name+".vtu"), "-checkpoint", work/(name+"-checkpoint"), "-stop_after", str(count),
                       "-ksp_converged_reason", "-linear_report", "-solver_report", "-fsi_step_timing",
                       "-log_view", ":" + str(event_path) + ":ascii_csv", *flags]
            log = work / (name + ".log")
            start = time.perf_counter()
            with log.open("w") as stream:
                subprocess.run(command, env=env, stdout=stream, stderr=subprocess.STDOUT, check=True)
            elapsed = time.perf_counter()-start
            text = log.read_text()
            _, qualification = trajectory.audit(work, name, count, text)
            timings = trajectory.records(text, "fsi_step_timing ")
            require([int(r["step"]) for r in timings] == list(range(1, count+1)), "Missing timing rows")
            for row in timings:
                require(math.isclose(sum(nonnegative(row, key) for key in PHASES), nonnegative(row, "step_seconds"),
                                     abs_tol=1e-10, rel_tol=1e-8), "Rank-zero step phases do not cover the interval")
            window["arms"][arm] = {**qualification, **summarize(trajectory.records(text, "solver_report "), ranks),
                                   "launcher_wall_seconds": elapsed, "events": petsc_events(event_path, ranks),
                                   "sum_rank0_phase_seconds": {k: sum(float(r[k]) for r in timings) for k in PHASES}}
        maxima = {}
        failed = []
        for step in range(1, count+1):
            metrics = trajectory.endpoint_metrics((work, f"direct{count}"), (work, f"iterative{count}"), step, ranks)
            for field, values in metrics.items():
                if not values["passed"]:
                    failed.append({"step": step, "field": field, **values})
                if values["relative_l2"] is not None:
                    maxima[field] = max(maxima.get(field, 0), values["relative_l2"])
        window["max_endpoint_relative_l2_by_field"] = maxima
        window["failed_endpoint_field_checks"] = failed
        result["windows"].append(window)
        (work / "results.json").write_text(json.dumps(result, indent=2) + "\n")
        require(not failed, f"{len(failed)} endpoint field checks failed; see {work / 'results.json'}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    old = modes.add_parser("archive")
    old.add_argument("--trajectory", type=Path, default=DATA/"fsi-validation-01/trajectory")
    new = modes.add_parser("pair")
    for flag in ("executable", "case", "partition", "work"):
        new.add_argument("--" + flag, type=Path, required=True)
    new.add_argument("--mpiexec", default="mpiexec")
    new.add_argument("--steps", type=int, nargs="+", default=[1, 4, 20, 80])
    args = parser.parse_args()
    if args.mode == "archive":
        print(json.dumps(archived(args.trajectory), indent=2))
    else:
        require(__debug__, "Trajectory qualification requires enabled Python assertions")
        require(args.steps == sorted(set(args.steps)) and 1 <= min(args.steps) <= max(args.steps) <= 80,
                "Use ascending unique cold-start lengths in 1..80")
        profile(args)


if __name__ == "__main__":
    main()
