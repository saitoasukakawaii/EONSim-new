"""Compare repeated Krylov correction and adaptive-PC policies against direct endpoint fields."""
import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import time

FIXTURE = Path(__file__).resolve().parents[2] / "fsi-opt-01-08" / "trajectory"
spec = importlib.util.spec_from_file_location("opt_trajectory", FIXTURE / "run.py")
fixture = importlib.util.module_from_spec(spec)
spec.loader.exec_module(fixture)


def field_error(work, arm, steps):
    maximum = 0.
    for step in range(1, steps + 1):
        for suffix, fields in (("", fixture.FLUID + fixture.GRID), ("_solid", fixture.WALL)):
            direct, other = [fixture.domain(work, prefix, step, suffix, fields) for prefix in ("direct", arm)]
            assert direct.keys() == other.keys()
            for index in range(len(fields)):
                pairs = [(x, y) for node in direct for x, y in zip(direct[node][index], other[node][index])]
                error = math.sqrt(math.fsum((x-y)**2 for x, y in pairs))
                norm = math.sqrt(math.fsum(x*x for x, y in pairs))
                assert norm > 0 and error <= fixture.ATOL*math.sqrt(len(pairs)) + fixture.RTOL*norm
                maximum = max(maximum, error/norm)
    return maximum


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--mpiexec", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--steps", type=int, default=20)
    args = parser.parse_args()
    work = args.work.resolve()
    case = fixture.generate(work, n=2)
    shutil.copyfile(FIXTURE / "case.json", case)
    candidate, baseline = args.candidate.resolve(), args.baseline.resolve()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    subprocess.run([candidate, "-case", case, "-prepare", work/"part", "-parts", "2"], env=env, check=True)
    iterative = fixture.ARMS["iterative"] + ["-nonlinear_true_residual", "true"]
    recycle = iterative + ["-nonlinear_krylov_recycle", "4"]
    adaptive = iterative + ["-nonlinear_adaptive_pc", "true", "-nonlinear_pc_max_reuse", "8"]
    arms = {"direct": (candidate, fixture.ARMS["direct"]),
            "old_recycle": (baseline, recycle), "batched_recycle": (candidate, recycle),
            "probe_every_time": (candidate, adaptive),
            "probe_every_four": (candidate, adaptive + ["-nonlinear_pc_probe_interval", "4"])}
    result = {"steps": args.steps, "ranks": 2, "case_sha256": fixture.sha(case),
              "baseline_binary_sha256": fixture.sha(baseline), "candidate_binary_sha256": fixture.sha(candidate),
              "scope": "Generated 99-DoF mixed-alpha FSI. One local run per arm. Timing includes output.",
              "arms": {}}
    for name, (exe, flags) in arms.items():
        command = [args.mpiexec, "-n", "2", exe, "-case", case, "-partition", work/"part",
                   "-stop_after", str(args.steps), "-output", work/(name+".vtu"), "-linear_report",
                   "-solver_report", "-ksp_converged_reason", *flags]
        start = time.perf_counter()
        log = work / (name+".log")
        with log.open("w") as handle:
            subprocess.run(command, env=env, stdout=handle, stderr=subprocess.STDOUT, check=True)
        elapsed = time.perf_counter() - start
        output = log.read_text()
        _, record = fixture.audit(work, name, args.steps, output)
        reports = fixture.records(output, "solver_report ")
        for key in ("recycle_projections", "recycle_dot_batches", "recycle_dot_products",
                    "recycle_vector_creations", "pc_refreshes", "pc_reuses", "pc_matrix_probes",
                    "pc_deferred_probes", "pc_rebuild_retries"):
            if key in reports[0]:
                record[key] = sum(int(row[key]) for row in reports)
        for key in ("recycle_seconds_rank0", "pc_monitor_seconds_rank0"):
            record[key] = sum(float(row[key]) for row in reports)
        record.update(options=flags, wall_seconds=elapsed, max_field_relative_l2=field_error(work, name, args.steps))
        result["arms"][name] = record
    grouped = result["arms"]["batched_recycle"]
    assert grouped["recycle_dot_products"] > grouped["recycle_dot_batches"] > 0
    assert grouped["recycle_vector_creations"] <= 3*4+1 and grouped["recycle_projections"] > 0
    frequent, sparse = (result["arms"][name] for name in ("probe_every_time","probe_every_four"))
    assert sparse["pc_deferred_probes"] > 0 and sparse["pc_matrix_probes"] < frequent["pc_matrix_probes"]
    (work/"results.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
