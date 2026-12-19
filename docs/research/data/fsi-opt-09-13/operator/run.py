"""Compare two exact matrix-free operators against SuperLU_DIST at all 80 fixture endpoints."""
import argparse
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess

PREVIOUS = Path(__file__).resolve().parents[2] / "fsi-opt-01-08/trajectory"
spec = importlib.util.spec_from_file_location("fsi_trajectory", PREVIOUS / "run.py")
trajectory = importlib.util.module_from_spec(spec)
spec.loader.exec_module(trajectory)


def audit_arm(work, name, steps, flags, completed):
    text = (work/(name+".log")).read_text()
    arm = name
    _, summary = trajectory.audit(work, name, steps, text, matrix_free=arm != "direct")
    reports = trajectory.records(text, "solver_report ")
    actions = [int(row["matrix_free_actions"]) for row in reports]
    assert all((count > 0) == (arm != "direct") for count in actions)
    if arm == "cached_reduced":
        assert all(int(row["matrix_free_overlapped_actions"]) == n for row, n in zip(reports, actions))
        assert summary["nnz"] < completed["uncached"]["nnz"]
    if arm != "direct":
        maxima = {}
        for step in range(1, steps + 1):
            metrics = trajectory.endpoint_metrics((work, "direct"), (work, name), step, 2)
            for field, values in metrics.items():
                assert values["passed"] and values["relative_l2"] is not None, (step, field, values)
                maxima[field] = max(maxima.get(field, 0.), values["relative_l2"])
        summary["max_endpoint_relative_l2_by_field"] = maxima
    return dict(summary, matrix_free_actions=sum(actions), solver_options=flags)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--work", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("The physical field and residual gates require enabled Python assertions")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    # Pin one executable for all three independent processes, including during incremental rebuilds.
    exe = work / "eonsim"
    shutil.copy2(args.executable.resolve(), exe)
    case = trajectory.generate(work, n=2)
    shutil.copyfile(PREVIOUS / "case.json", case)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    subprocess.run([exe, "-case", case, "-prepare", work/"part", "-parts", "2"], env=env, check=True)
    common = trajectory.ARMS["iterative"] + ["-fsi_matrix_free", "-nonlinear_true_residual"]
    arms = {"direct": trajectory.ARMS["direct"], "uncached": common, "cached_reduced": common + [
        "-fsi_reduced_pc", "-fsi_partial_assembly", "-fsi_matrix_free_simd", "-fsi_matrix_free_overlap"]}
    steps = 80
    result = {"scope": "Generated coupled slabs with official FSI parameters, two local MPI ranks.",
              "binary_sha256": trajectory.sha(exe), "case_sha256": trajectory.sha(case),
              "steps": steps, "ranks": 2, "arms": {}}
    for arm, flags in arms.items():
        name = arm
        log = work / (name + ".log")
        with log.open("w") as stream:
            subprocess.run([args.mpiexec, "-n", "2", exe, "-case", case, "-partition", work/"part",
                            "-output", work/(name+".vtu"), "-stop_after", str(steps), "-ksp_converged_reason",
                            "-linear_report", "-solver_report", *flags], env=env, check=True,
                           stdout=stream, stderr=subprocess.STDOUT)
        result["arms"][arm] = audit_arm(work, name, steps, flags, result["arms"])
    (work / "results.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
