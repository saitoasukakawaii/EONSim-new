"""Run interleaved, matched pipe_3D controls and candidate configurations."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess


ARMS = {
    "restart60": {"-ksp_gmres_restart": "60"},
    "restart90": {"-ksp_gmres_restart": "90"},
    "preallocate": {"-ksp_gmres_preallocate": "true"},
    "pipefgmres": {"-ksp_type": "pipefgmres"},
    "velocity_coarse_tolerance": {"-fieldsplit_fluid_fieldsplit_velocity_mg_coarse_ksp_rtol": "1e-7"},
    "measured_coarse": {"-pc_plan_measured_coarse": "true"},
    "lsc": {"-pc_plan_schur_approx": "lsc"},
    "bfbt": {"-pc_plan_schur_approx": "bfbt"},
    "pcd": {"-pc_plan_schur_approx": "pcd"},
    "nodal_local_velocity": {"-pc_plan_schur_approx": "nodal_local_velocity"},
    "step_prediction": {"-nonlinear_step_predict_newton": "1"},
}


def assign(command, changes):
    output = list(command)
    for flag, value in changes.items():
        if flag in output:
            output[output.index(flag) + 1] = value
        else:
            output.extend((flag, value))
    return output


def run(command, source, work, environment):
    work.mkdir()
    for file in ("case.yaml", "source.commit", "eonsim.sha256"):
        shutil.copy2(source / file, work / file)
    case_root = Path(command[command.index("-partition") + 1]).resolve().parent
    for mesh in ("lumen.msh", "wall.msh"):
        (work / mesh).symlink_to((case_root / mesh).resolve(strict=True))
    (work / "launch-command.txt").write_text(shlex.join(command) + "\n", encoding="utf-8")
    with (work / "solver.stdout").open("wb") as stdout, (work / "solver.stderr").open("wb") as stderr:
        process = subprocess.run(
            ["/usr/bin/time", "-v", "-o", "time.log", *command], cwd=work,
            env=environment, stdout=stdout, stderr=stderr, check=False,
        )
    (work / "run.exit").write_text(f"{process.returncode}\n", encoding="utf-8")
    return process.returncode


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path, help="Baseline A directory with case.yaml and launch-command.txt")
    parser.add_argument("work", type=Path, help="New output directory in a Slurm allocation")
    parser.add_argument("arms", choices=sorted(ARMS), nargs="+")
    parser.add_argument("--steps", type=int, choices=(4, 20, 80), required=True)
    parser.add_argument("--pairs", type=int, choices=(1, 3, 5), default=1)
    args = parser.parse_args()
    source = args.receipt.resolve(strict=True)
    original = shlex.split((source / "launch-command.txt").read_text(encoding="utf-8"))
    expected_hash, executable = (source / "eonsim.sha256").read_text(encoding="utf-8").strip().split(maxsplit=1)
    if executable not in original:
        raise ValueError("baseline executable differs from the published binary identity")
    digest = hashlib.sha256()
    with Path(executable).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != expected_hash:
        raise ValueError("baseline binary hash differs")
    required = {
        "-pc_recipe": "physics", "-pc_plan_schur_approx": "nodal", "-ksp_type": "fgmres",
        "-ksp_pc_side": "right", "-nonlinear_true_residual": "true",
        "-ksp_rtol": "1e-8", "-ksp_atol": "1e-12", "-ksp_max_it": "100",
    }
    if any(flag not in original or original[original.index(flag) + 1] != value
           for flag, value in required.items()):
        raise ValueError("baseline launch does not match the fixed physics Block PC control")
    if "-restart" in original or "-fsi_matrix_free" in original:
        raise ValueError("baseline must be a cold assembled trajectory")
    control = assign(original, {"-case": "case.yaml", "-stop_after": str(args.steps)})
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
    args.work.mkdir()
    rows = []
    for arm in args.arms:
        candidate = assign(control, ARMS[arm])
        for pair in range(1, args.pairs + 1):
            order = [("A", control), ("B", candidate)]
            if pair % 2 == 0:
                order.reverse()
            for label, command in order:
                work = args.work / f"{arm}-{pair:02d}-{label}"
                status = run(command, source, work, env)
                rows.append({"arm": arm, "pair": pair, "leg": label, "returncode": status, "dir": work.name})
                manifest = args.work / "run-order.json"
                temporary = manifest.with_suffix(".tmp")
                temporary.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
                temporary.replace(manifest)
    return int(any(row["returncode"] for row in rows))


if __name__ == "__main__":
    raise SystemExit(main())
