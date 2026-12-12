"""Run matched pipe_3D screens or emit one cold ASYNC leg.

Emit both one-step --probe-only legs and require both in the timed DAG's
needs. Add an independent numerical verifier to timed fragments. Probe
receipts certify settings only and must never release a physical window.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys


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
OUTER_KSP_VIEW = re.compile(r"^KSP Object: (\d+) MPI process(?:es)?[ \t]*\r?\n"
                            r"((?:(?!^(?:KSP|PC) Object:).)*)(?=^PC Object:)", re.M | re.S)
COARSE = "fieldsplit_fluid_fieldsplit_velocity_mg_coarse_"
REPORTS = ("-solver_report", "-linear_report", "-solver_rank_report", "-fsi_step_timing")
FIXED = {
    "-pc_recipe": "physics", "-ksp_pc_side": "right", "-nonlinear_true_residual": "true",
    "-ksp_rtol": "1e-8", "-ksp_atol": "1e-12", "-ksp_max_it": "100",
    "-ksp_norm_type": "unpreconditioned", "-options_left": "true", "-skip_petscrc": None,
}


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
            if value.startswith("-") and not re.fullmatch(r"-(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?", value):
                raise ValueError(f"Malformed option or value after {name}: {value}")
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


def records(stdout, tag):
    return [dict(field.split("=", 1) for field in line.split()[1:] if "=" in field)
            for line in stdout.splitlines() if line.startswith(tag + " ")]


def effective_error(stdout, stderr, options, arm, trial):
    unused = set(re.findall(r"(?mi)Option left:\s*name:\s*(\S+)", (stdout + "\n" + stderr).lower()))
    ignored = unused.intersection(options)
    if ignored:
        return "Requested options were unused: " + ", ".join(sorted(ignored))
    reports = records(stdout, "solver_report")
    if not reports and arm != "step_prediction":
        return "Missing solver report"
    # EONSim omits predict_newton when disabled. A first cold step has no
    # retained direction, so a zero projection count is valid even on B.
    enabled = arm == "step_prediction" and trial
    markers = [re.findall(r"\bpredict_newton=(\S*)", line)
               for line in stdout.splitlines() if line.startswith("solver_report ")]
    allowed = (["1"],) if enabled else ([], ["0"])
    if not reports or any(m not in allowed for m in markers):
        return "Solver reports do not verify the intended step prediction setting"
    for key, expected in (("ksp", options.get("-ksp_type")), ("matrix_free", "0")):
        if expected and any(row.get(key, expected) != expected for row in reports):
            return f"Solver reports disagree with the assembled control: {key}"
    return None


def outer_ksp_error(stdout, options, ranks=None):
    expected_restart = options.get("-ksp_gmres_restart", "30")
    expected_ksp = options.get("-ksp_type")
    views = OUTER_KSP_VIEW.findall(stdout)
    if not views or len(views) != len(re.findall(r"(?m)^KSP Object:", stdout)):
        return "The one-step probe did not produce an outer KSP view"
    for size, view in views:
        if ranks is not None and int(size) != ranks:
            return "Unexpected MPI size in outer KSP view"
        kind = re.search(r"(?m)^\s+type:\s*(\S+)", view)
        restart = re.search(r"\brestart\s*=\s*(\d+)(?=,|\s|$)", view)
        iterations = re.search(r"maximum iterations\s*=\s*(\d+)(?=,|\s|$)", view)
        tolerances = re.search(r"tolerances: relative=([^,]+), absolute=([^,]+),", view)
        if not all((kind, restart, iterations, tolerances)):
            return "The one-step probe did not print the expected effective KSP settings"
        try:
            actual = (kind[1], restart[1], int(iterations[1]), float(tolerances[1]), float(tolerances[2]))
        except ValueError:
            return "Malformed effective KSP tolerances"
        expected = (expected_ksp, expected_restart, 100, 1e-8, 1e-12)
        if actual != expected or "right preconditioning" not in view or "UNPRECONDITIONED norm" not in view:
            return f"Effective outer KSP settings differ from the fixed protocol: {actual}, expected {expected}"
        if "-ksp_gmres_modifiedgramschmidt" in options:
            method = "Modified" if options["-ksp_gmres_modifiedgramschmidt"] == "true" else "Classical"
            if not re.search(rf"\b{method} (?:\(unmodified\) )?Gram-Schmidt\b", view, re.I):
                return f"Outer KSP did not confirm {method} Gram-Schmidt"
    return None


def run(command, source, work, environment):
    work.mkdir()
    for file in ("case.yaml", "source.commit", "eonsim.sha256"):
        shutil.copy2(source / file, work / file)
    case_root = Path(command[command.index("-partition") + 1]).parent
    for mesh in ("lumen.msh", "wall.msh"):
        shutil.copyfile(case_root / mesh, work / mesh)
    (work / "launch-command.txt").write_text(shlex.join(command) + "\n", encoding="utf-8")
    with (work / "solver.stdout").open("wb") as stdout, (work / "solver.stderr").open("wb") as stderr:
        prefix = [] if "-ksp_view" in command else ["/usr/bin/time", "-v", "-o", "time.log"]
        process = subprocess.run([*prefix, *command], cwd=work, env=environment,
                                 stdout=stdout, stderr=stderr, check=False)
    (work / "run.exit").write_text(f"{process.returncode}\n", encoding="utf-8")
    return process.returncode


def read_output(work):
    return tuple((work / name).read_text(encoding="utf-8", errors="replace")
                 for name in ("solver.stdout", "solver.stderr"))


def leg_options(control, arm, leg, probe_only=False):
    """Keep command order and every unrelated option identical on A and B."""
    if leg not in ("A", "B") or arm not in ARMS:
        raise ValueError("expected one named factor and leg A or B")
    if arm == "newton_forcing" and leg == "B" and not probe_only:
        raise ValueError("inexact Newton changes the fixed linear gate; diagnostic probe only")
    ((factor, value),) = ARMS[arm].items()
    opts = {**control, factor: value if leg == "B" else CONTROL_VALUES[factor]}
    if probe_only:
        opts.update({"-stop_after": "1", "-ksp_view": None})
        if arm == "preallocate":
            opts["-options_view"] = None
        if arm in ("lsc", "bfbt", "pcd"):
            opts["-pc_plan_report"] = None
    return opts


def probe_output_error(stdout, stderr, options, *, arm=None, changes=None, ranks=None):
    """Check one successful probe. Explicit changes={} pins the control leg."""
    if arm is not None and arm not in ARMS:
        return "Unknown probe arm"
    if arm and not ARMS[arm].keys() <= options.keys():
        return "Missing explicit factor setting in probe command"
    actual = {k: options[k] for k, v in CONTROL_VALUES.items() if k in options and options[k] != v}
    if changes is None:
        changes = actual
    if actual != changes or (changes and changes != ARMS.get(arm)):
        return "Probe command does not match the single requested factor"
    trial = bool(changes)
    error = (outer_ksp_error(stdout, options, ranks)
             or effective_error(stdout, stderr, options, arm, trial))
    if error:
        return error
    reports = records(stdout, "solver_report")
    if len(reports) != 1:
        return "Expected one solver report for one cold step"
    report = reports[0]
    if ranks is not None:
        pc = "shell" if arm == "deflation" and trial else "fieldsplit"
        if (report.get("ranks") != str(ranks) or report.get("matrix_free") != "0"
                or report.get("ksp") != options["-ksp_type"] or report.get("pc") != pc
                or not re.fullmatch(r"[1-9]\d*", report.get("true_residual_checks", ""))):
            return "Missing or inconsistent assembled solver, rank or true residual report"
    counter = {"adaptive_pc": "pc_matrix_probes", "recycle": "recycle_vectors",
               "newton_forcing": "inexact_linear_solves"}.get(arm)
    if counter:
        value = report.get(counter, "")
        if not value.isdecimal() or (int(value) > 0) != trial:
            return f"Solver did not confirm {counter}"
    if arm == "deflation":
        stats = records(stdout, "deflated_fgmres_stats")
        if bool(stats) != trial or any(s.get("capacity") != "4" for s in stats):
            return "Missing or unexpected flexible deflation capacity"
    named = any(line.strip() == "nodal_local_velocity" for line in stdout.splitlines())
    if named != (trial and arm == "nodal_local_velocity"):
        return "Missing or unexpected named velocity shell in the KSP view"
    schur = records(stdout, "pressure_schur")
    if bool(schur) != (trial and arm in ("lsc", "bfbt", "pcd")) or any(s.get("kind") != arm for s in schur):
        return "Pressure Schur kind differs from the requested approximation"
    if arm == "velocity_coarse_tolerance":
        nodes = [n for n in records(stdout, "solver_node") if n.get("prefix") == COARSE]
        if not nodes or (ranks and sorted(n.get("rank", "") for n in nodes) != sorted(map(str, range(ranks)))):
            return "Incomplete velocity GAMG coarse KSP tree"
        for node in nodes:
            try:
                if node["ksp"] != "gmres" or float(node["rtol"]) != (1e-7 if trial else 1e-10):
                    return "Wrong velocity GAMG coarse KSP or tolerance"
            except (KeyError, ValueError):
                return "Missing velocity GAMG coarse settings"
    if arm == "measured_coarse":
        decisions = records(stdout, "physics_coarse")
        if bool(decisions) != trial or any(d.get("policy") != "measured_single_owner" for d in decisions):
            return "Missing or overridden measured coarse policy"
    if arm == "preallocate":
        # PETSc exposes the option table and unused options, not allocated bytes.
        value = "true" if trial else "false"
        if not re.search(rf"(?mi)^\s*-ksp_gmres_preallocate\s+{value}\s*$", stdout):
            return "PETSc options view did not confirm GMRES preallocation setting"
    return None


def probe(launcher, control, source, work, environment, arm, leg):
    options = leg_options(control, arm, leg, True)
    status = run(argv(launcher, options), source, work, environment)
    if status:
        return f"One-step KSP probe exit {status}"
    return probe_output_error(*read_output(work), options, arm=arm,
                              changes=ARMS[arm] if leg == "B" else {}, ranks=32)


def validate_control(launcher, control):
    mpi, *binding, executable = launcher
    canonical = ["-n", "32", "--map-by", "core", "--bind-to", "core"]
    if Path(mpi).name != "mpirun" or binding not in (canonical, canonical + ["--report-bindings"]):
        raise ValueError("expected the official 32-rank core-bound mpirun launcher")
    if not Path(executable).is_absolute() or (mpi != "mpirun" and not Path(mpi).is_absolute()):
        raise ValueError("binary and explicit launcher paths must be absolute")
    if any(k not in control or control[k] != v for k, v in FIXED.items()):
        raise ValueError("baseline launch does not match the fixed physics Block PC control")
    for flag, value in CONTROL_VALUES.items():
        if control.get(flag, value) != value:
            raise ValueError(f"Unexpected baseline value for {flag}")
    # Only the lightweight official protocol has a known self-contained set
    # of inputs/outputs. Never carry an observer, KSP view or native dump into timing.
    allowed = set(CONTROL_VALUES) | set(FIXED) | set(REPORTS) | {
        "-case", "-partition", "-stop_after", "-checkpoint", "-output", "-pc_plan_coarse_cost_profile",
        "-snes_converged_reason", "-ksp_converged_reason", "-log_view",
    }
    if control.keys() - allowed:
        raise ValueError(f"unsupported timing receipt options: {sorted(control.keys() - allowed)}")
    if control.get("-case") != "case.yaml" or control.get("-output", "eonsim_pipe3d.vtu") != "eonsim_pipe3d.vtu":
        raise ValueError("expected local case.yaml and eonsim_pipe3d.vtu")
    if control.get("-checkpoint") != "checkpoint" or control.get("-log_view") != ":petsc-profile.txt":
        raise ValueError("expected per-step checkpoint output and a local PETSc profile")
    for flag in REPORTS:
        if control.get(flag) not in (None, "true", "1"):
            raise ValueError(f"disabled or invalid required report: {flag}")
    for flag in ("-snes_converged_reason", "-ksp_converged_reason", "-pc_plan_coarse_cost_profile"):
        if control.get(flag) not in (None, "true", "false", "0", "1"):
            raise ValueError(f"unexpected report destination or switch: {flag}")
    part = Path(control.get("-partition") or "")
    if not part.is_absolute() or part.name != "part32":
        raise ValueError("expected a prepared absolute part32 input directory")
    if not part.is_dir() or not any(part.iterdir()):
        raise ValueError("missing or empty part32 input directory")


def async_leg(launcher, control, source, arm, leg, probe_only):
    """Emit a single cold command. ASYNC owns staging, pairing and raw sealing."""
    validate_control(launcher, control)
    mpi, *binding, executable = launcher
    part = Path(control["-partition"])
    inputs = []
    for path in (source / "case.yaml", part.parent / "lumen.msh", part.parent / "wall.msh", part):
        # The planner stages by basename and refuses aliases. Resolve an
        # archived link only if staging the target preserves the deck's name.
        actual = path.resolve(strict=True)
        if actual.name != path.name:
            raise ValueError(f"stage a standalone {path.name} input from {actual}")
        if path != part and not actual.is_file():
            raise ValueError(f"expected input file: {path}")
        if path == part and any(p.is_symlink() for p in actual.rglob("*")):
            raise ValueError("linked entries within part32 cannot be staged by ASYNC")
        inputs.append(str(actual))
    opts = leg_options(control, arm, leg, probe_only)
    opts.update({"-case": "{inputs}/case.yaml", "-partition": "{inputs}/part32",
                 "-output": "{work}/eonsim_pipe3d.vtu", "-checkpoint": "{work}/checkpoint"})
    command = ["env", "-u", "PETSC_OPTIONS", "-u", "PETSC_OPTIONS_YAML"]
    fragment = dict(binary=executable, inputs=inputs, checkpoint="checkpoint",
                    resources=dict(nodes=1, ranks=32, threads=1))
    if not probe_only:
        # A timed case must still supply its independent numerical verifier.
        command.extend(["/usr/bin/time", "-v", "-o", "{work}/time.log"])
    fragment["command"] = argv([*command, mpi, *binding, "{binary}"], opts)
    if probe_only:
        inputs.append(str(Path(__file__).resolve()))
        sha = (source / "eonsim.sha256").read_text(encoding="utf-8").split()[0]
        command_hash = hashlib.sha256(json.dumps(fragment["command"]).encode()).hexdigest()
        fragment["verify"] = dict(kind="external", command=[
            "{python}", "{inputs}/run_pipe_screen.py", "verify-probe", "{work}", "{verdict}",
            arm, leg, sha, command_hash])
    return fragment


def verify_probe(work, verdict, arm, leg, expected_hash, command_hash):
    """ASYNC external verifier. Read sealed raw files and write only the audit receipt."""
    try:
        if (work / "run.exit").read_text(encoding="utf-8").strip() != "0":
            raise ValueError("probe did not exit successfully")
        launch = json.loads((work / "launch.json").read_text(encoding="utf-8"))
        case, command = launch["case"], launch["argv"]
        template = case["command"]
        if (hashlib.sha256(json.dumps(template).encode()).hexdigest() != command_hash
                or command != [a.format(work=work, inputs=Path(__file__).resolve().parent,
                                        binary=case["binary"]) for a in template]):
            raise ValueError("probe command differs from the emitted leg")
        if (case["binary_sha256"] != expected_hash or command.count(case["binary"]) != 1
                or case["resources"]["ranks"] != 32 or case["resources"]["threads"] != 1
                or case["resources"]["nodes"] != 1 or launch["env"]["OMP_NUM_THREADS"] != "1"
                or "pair" in case or "restart_from" in case):
            raise ValueError("probe binary or allocation differs from the requested cold leg")
        options = parse_options(command[command.index(case["binary"]) + 1:])
        if (options.get("-stop_after") != "1" or "-ksp_view" not in options
                or any(k not in options or options[k] != v for k, v in FIXED.items())
                or not {"-ksp_type", "-ksp_gmres_restart", "-pc_plan_schur_approx"} <= options.keys()
                or {"-restart", "-fsi_matrix_free", "-linear_evidence_prefix"} & options.keys()):
            raise ValueError("expected a one-step assembled physics probe")
        error = probe_output_error(*read_output(work), options, arm=arm,
                                   changes=ARMS[arm] if leg == "B" else {}, ranks=32)
        status, reason = ("FAIL", error) if error else ("PASS", f"{arm} {leg}: option probe only")
    except (OSError, KeyError, TypeError, ValueError, AttributeError) as exc:
        status, reason = "BLOCKED", str(exc)
    with verdict.open("x", encoding="utf-8") as stream:
        json.dump(dict(status=status, reason=reason, metrics={}), stream)
    return {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[status]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    if sys.argv[1:2] == ["verify-probe"]:
        parser.add_argument("work", type=Path)
        parser.add_argument("verdict", type=Path)
        parser.add_argument("arm", choices=sorted(ARMS))
        parser.add_argument("leg", choices=("A", "B"))
        parser.add_argument("expected_hash")
        parser.add_argument("command_hash")
        return verify_probe(**vars(parser.parse_args(sys.argv[2:])))
    parser.add_argument("receipt", type=Path, help="Baseline A directory with case.yaml and launch-command.txt")
    parser.add_argument("work", type=Path, help="New run directory, or new JSON file for --emit-async-leg")
    parser.add_argument("arms", choices=sorted(ARMS), nargs="+")
    parser.add_argument("--steps", type=int, choices=(4, 20, 80), required=True)
    parser.add_argument("--pairs", type=int, choices=(1, 3, 5))
    parser.add_argument("--emit-async-leg", choices=("A", "B"), help="Write one ASYNC command without running it")
    parser.add_argument("--probe-only", action="store_true", help="Emit an untimed one-step KSP probe")
    args = parser.parse_args()
    if len(args.arms) != len(set(args.arms)):
        parser.error("each candidate must be specified once")
    if args.emit_async_leg and (len(args.arms) != 1 or args.pairs is not None):
        parser.error("ASYNC owns pairing: specify one arm and omit --pairs")
    if args.probe_only and not args.emit_async_leg:
        parser.error("--probe-only requires --emit-async-leg")
    if "newton_forcing" in args.arms and not args.probe_only:
        parser.error("inexact Newton changes the linear gate; use --probe-only")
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
    if not {"-pc_plan_schur_approx", "-ksp_type"} <= options.keys():
        raise ValueError("baseline launch does not match the fixed physics Block PC control")
    if "-restart" in options or "-fsi_matrix_free" in options:
        raise ValueError("baseline must be a cold assembled trajectory")
    control = {**options, "-stop_after": str(args.steps), "-skip_petscrc": None, "-options_left": "true"}
    control.setdefault("-ksp_norm_type", "unpreconditioned")
    control.setdefault("-ksp_gmres_restart", "30")
    for flag in REPORTS:
        control.setdefault(flag, None)
    if args.emit_async_leg:
        fragment = async_leg(launcher, control, source, args.arms[0], args.emit_async_leg, args.probe_only)
        with args.work.open("x", encoding="utf-8") as stream:
            json.dump(fragment, stream, indent=2)
            stream.write("\n")
        return 0
    validate_control(launcher, control)
    env = os.environ.copy()
    env.pop("PETSC_OPTIONS", None)
    env.pop("PETSC_OPTIONS_YAML", None)
    env.update({"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"})
    args.work.mkdir()
    rows = []
    for arm in args.arms:
        baseline, candidate = (leg_options(control, arm, label) for label in "AB")
        probe_error = (probe(launcher, control, source, args.work / f"{arm}-control-probe", env, arm, "A")
                       or probe(launcher, control, source, args.work / f"{arm}-probe", env, arm, "B"))
        for pair in range(1, (args.pairs or 1) + 1):
            order = [("A", baseline), ("B", candidate)]
            if pair % 2 == 0:
                order.reverse()
            for label, settings in order:
                work = args.work / f"{arm}-{pair:02d}-{label}"
                if probe_error:
                    status, error = None, probe_error
                else:
                    status = run(argv(launcher, settings), source, work, env)
                    stdout, stderr = read_output(work)
                    error = effective_error(stdout, stderr, settings, arm, label == "B")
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
