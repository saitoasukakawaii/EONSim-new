"""Run interleaved, matched pipe_3D controls and candidate configurations."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess


ARMS = {
    "restart60": {"-ksp_gmres_restart": "60"},
    "restart90": {"-ksp_gmres_restart": "90"},
    "preallocate": {"-ksp_gmres_preallocate": "true"},
    "modified_gram_schmidt": {"-ksp_gmres_modifiedgramschmidt": "true"},
    "pipefgmres": {"-ksp_type": "pipefgmres"},
    "velocity_coarse_tolerance": {"-fieldsplit_fluid_fieldsplit_velocity_mg_coarse_ksp_rtol": "1e-7"},
    "measured_coarse": {"-pc_plan_measured_coarse": "true"},
    "adaptive_pc": {"-nonlinear_adaptive_pc": "true"},
    "recycle": {"-nonlinear_krylov_recycle": "4"},
    "deflation": {"-nonlinear_krylov_deflation": "4"},
    "newton_forcing": {"-nonlinear_inexact_newton": "true"},
    "lsc": {"-pc_plan_schur_approx": "lsc"},
    "bfbt": {"-pc_plan_schur_approx": "bfbt"},
    "pcd": {"-pc_plan_schur_approx": "pcd"},
    "nodal_local_velocity": {"-pc_plan_schur_approx": "nodal_local_velocity"},
    "step_prediction": {"-nonlinear_step_predict_newton": "1"},
}
CONTROL_VALUES = {
    "-ksp_gmres_restart": "30", "-ksp_gmres_preallocate": "false",
    "-ksp_gmres_modifiedgramschmidt": "false", "-ksp_type": "fgmres",
    "-fieldsplit_fluid_fieldsplit_velocity_mg_coarse_ksp_rtol": "1e-10",
    "-pc_plan_measured_coarse": "false", "-nonlinear_adaptive_pc": "false",
    "-nonlinear_krylov_recycle": "0", "-nonlinear_krylov_deflation": "0",
    "-nonlinear_inexact_newton": "false", "-pc_plan_schur_approx": "nodal",
    "-nonlinear_step_predict_newton": "0",
}
FLAG = re.compile(r"^-[A-Za-z][\w-]*$")
OUTER_KSP_VIEW = re.compile(r"^KSP Object: [0-9]+ MPI process(?:es)?[ \t]*\n(.*?)(?=^PC Object:)", re.M | re.S)


def parse_options(arguments):
    options = {}
    i = 0
    while i < len(arguments):
        name = arguments[i].lower()
        if not FLAG.fullmatch(name) or name in options:
            raise ValueError(f"Unexpected or repeated solver option {name}")
        if name in ("-prefix_push", "-prefix_pop") or (
            name.startswith("-options_") and name not in ("-options_left", "-options_view")
        ):
            raise ValueError(f"The fixed protocol requires a flat solver option table, got {name}")
        i += 1
        value = None
        if i < len(arguments) and not FLAG.fullmatch(arguments[i]):
            value = arguments[i]
            i += 1
        options[name] = value
    return options


def argv(launcher, options):
    command = list(launcher)
    for name, value in options.items():
        command.append(name)
        if value is not None:
            command.append(value)
    return command


def effective_error(stdout, stderr, options, arm, trial):
    unused = set(re.findall(r"(?mi)^\s*Option left:\s*name:\s*(\S+)", (stdout + "\n" + stderr).lower()))
    ignored = unused.intersection(options)
    if ignored:
        return "Candidate options were unused: " + ", ".join(sorted(ignored))
    if arm == "step_prediction":
        reports = [line for line in stdout.splitlines() if line.startswith("solver_report ")]
        markers = [re.search(r"\bpredict_newton=(\d+)\b", line) for line in reports]
        if not reports or (trial and any(not m or m[1] != "1" for m in markers)) or (not trial and any(markers)):
            return "Solver reports do not verify the intended step prediction setting"
    return None


def outer_ksp_error(stdout, options):
    expected_restart = int(options.get("-ksp_gmres_restart", "30"))
    expected_ksp = options["-ksp_type"]
    views = OUTER_KSP_VIEW.findall(stdout)
    if not views:
        return "The one-step probe did not produce an outer KSP view"
    for view in views:
        kind = re.search(r"(?m)^\s+type:\s*(\S+)", view)
        restart = re.search(r"\brestart\s*=\s*(\d+)", view)
        iterations = re.search(r"maximum iterations\s*=\s*(\d+)", view)
        tolerances = re.search(r"tolerances: relative=([^,]+), absolute=([^,]+),", view)
        if not all((kind, restart, iterations, tolerances)):
            return "The one-step probe did not print the expected effective KSP settings"
        actual = (kind[1], int(restart[1]), int(iterations[1]), float(tolerances[1]), float(tolerances[2]))
        expected = (expected_ksp, expected_restart, 100, 1e-8, 1e-12)
        if actual != expected or "right preconditioning" not in view or "UNPRECONDITIONED norm" not in view:
            return f"Effective outer KSP settings differ from the fixed protocol: {actual}, expected {expected}"
    return None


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


def read_output(work):
    return tuple((work / name).read_text(encoding="utf-8", errors="replace")
                 for name in ("solver.stdout", "solver.stderr"))


def probe(launcher, options, source, work, environment, *, arm=None, changes=None):
    probe_options = {**options, "-stop_after": "1", "-ksp_view": None}
    status = run(argv(launcher, probe_options), source, work, environment)
    stdout, stderr = read_output(work)
    if status:
        return f"One-step KSP probe exit {status}"
    error = outer_ksp_error(stdout, options) or effective_error(stdout, stderr, changes or {}, arm, bool(changes))
    if not error and arm == "nodal_local_velocity" and not any(
        line.strip() == "nodal_local_velocity" for line in stdout.splitlines()
    ):
        return "The candidate did not produce the named velocity shell in its KSP view"
    return error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path, help="Baseline A directory with case.yaml and launch-command.txt")
    parser.add_argument("work", type=Path, help="New output directory in a Slurm allocation")
    parser.add_argument("arms", choices=sorted(ARMS), nargs="+")
    parser.add_argument("--steps", type=int, choices=(4, 20, 80), required=True)
    parser.add_argument("--pairs", type=int, choices=(1, 3, 5), default=1)
    args = parser.parse_args()
    if len(args.arms) != len(set(args.arms)):
        parser.error("each candidate must be specified once")
    source = args.receipt.resolve(strict=True)
    original = shlex.split((source / "launch-command.txt").read_text(encoding="utf-8"))
    expected_hash, executable = (source / "eonsim.sha256").read_text(encoding="utf-8").strip().split(maxsplit=1)
    if original.count(executable) != 1:
        raise ValueError("baseline executable differs from the published binary identity")
    executable_index = original.index(executable)
    launcher = original[:executable_index + 1]
    options = parse_options(original[executable_index + 1:])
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
    if any(options.get(flag) != value for flag, value in required.items()):
        raise ValueError("baseline launch does not match the fixed physics Block PC control")
    if "-restart" in options or "-fsi_matrix_free" in options:
        raise ValueError("baseline must be a cold assembled trajectory")
    for flag, value in CONTROL_VALUES.items():
        if options.get(flag, value) != value:
            raise ValueError(f"Unexpected baseline value for {flag}")
    control = {**options, "-case": "case.yaml", "-stop_after": str(args.steps),
               "-skip_petscrc": None, "-options_left": "true"}
    control.setdefault("-solver_report", None)
    env = os.environ.copy()
    env.pop("PETSC_OPTIONS", None)
    env.pop("PETSC_OPTIONS_YAML", None)
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
    args.work.mkdir()
    error = probe(launcher, control, source, args.work / "control-probe", env)
    if error:
        raise ValueError(f"Invalid control: {error}")
    rows = []
    for arm in args.arms:
        changes = ARMS[arm]
        candidate = {**control, **changes}
        probe_error = probe(launcher, candidate, source, args.work / f"{arm}-probe", env, arm=arm, changes=changes)
        for pair in range(1, args.pairs + 1):
            order = [("A", control), ("B", candidate)]
            if pair % 2 == 0:
                order.reverse()
            for label, leg_options in order:
                work = args.work / f"{arm}-{pair:02d}-{label}"
                if probe_error:
                    status, error = None, probe_error
                else:
                    status = run(argv(launcher, leg_options), source, work, env)
                    stdout, stderr = read_output(work)
                    error = effective_error(stdout, stderr, changes if label == "B" else {}, arm, label == "B")
                row = {"arm": arm, "pair": pair, "leg": label, "returncode": status or int(bool(error)), "dir": work.name}
                if error:
                    row.update(qualification_error=error, process_returncode=status)
                rows.append(row)
                manifest = args.work / "run-order.json"
                temporary = manifest.with_suffix(".tmp")
                temporary.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
                temporary.replace(manifest)
    return int(any(row["returncode"] for row in rows))


if __name__ == "__main__":
    raise SystemExit(main())
