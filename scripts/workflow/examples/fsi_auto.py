"""Generate ASYNC plans for official pipe_3D qualification and paired prediction tests."""
import argparse
import json
from pathlib import Path

from scripts.workflow.common import ROOT, input_digest, sha256
from scripts.workflow.verify import validate


DECK = "official_pipe3d_validation_01.yaml"
MILESTONES = (1, 4, 20, 80)
ITERATIVE = ["-pc_recipe", "physics", "-pc_plan_schur_approx", "nodal",
             "-ksp_type", "fgmres", "-ksp_pc_side", "right", "-ksp_norm_type", "unpreconditioned",
             "-ksp_rtol", "1e-8", "-ksp_atol", "1e-12", "-ksp_max_it", "100"]
MATRIX_FREE = ["-fsi_matrix_free", "-fsi_partial_assembly", "-fsi_matrix_free_simd",
               "-fsi_matrix_free_overlap", "-fsi_assembly_report"]
ARMS = {
    "R": ["-ksp_type", "preonly", "-pc_type", "lu", "-pc_factor_mat_solver_type", "superlu_dist"],
    "A": ITERATIVE,
    "B": ITERATIVE + MATRIX_FREE,
    "C": ITERATIVE + MATRIX_FREE + ["-fsi_reduced_pc"],
}


def solver_options(arm, *, capture, leg=None):
    cmd = [*ARMS[arm], "-skip_petscrc"]
    # PREONLY/LU has no flexible-GMRES convergence callback. Keep its raw
    # correction capture and independent original-equation checks intact.
    if arm != "R":
        cmd += ["-nonlinear_true_residual", "true"]
    cmd += ["-linear_report", "-solver_report", "-snes_converged_reason", "-ksp_converged_reason", "-options_left"]
    if capture:
        cmd += ["-fsi_power_audit_step", "-1", "-fsi_weak_form_step", "-1", "-linear_evidence_prefix", "{work}/correction",
                "-snes_monitor_solution", "binary:snes-state.petsc",
                "-snes_monitor_residual", "binary:snes-residual.petsc",
                "-snes_monitor_solution_update", "binary:snes-update.petsc"]
    else:
        cmd += ["-log_view", ":petsc-events.txt", "-fsi_step_timing", "-solver_rank_report"]
    if leg is not None:
        if arm != "A" or leg not in ("A", "B") or capture:
            raise ValueError("prediction requires a timed A/B leg on assembled solver A")
        cmd += ["-ksp_gmres_restart", "30", "-nonlinear_step_predict_newton", "1" if leg == "B" else "0"]
    return cmd


def pipe_command(arm, last, *, capture, leg=None):
    return ["env", "-u", "PETSC_OPTIONS", "-u", "PETSC_OPTIONS_YAML", "mpirun", "-n", "{ranks}", "--map-by", "core", "--bind-to", "core", "--report-bindings",
           "{binary}", "-case", "{inputs}/" + DECK, "-partition", "{inputs}/part32",
           "-output", "{work}/pipe.vtu", "-stop_after", str(last), "-checkpoint", "{work}/checkpoint",
           *solver_options(arm, capture=capture, leg=leg)]


def pipe_case(args, name, arm, first, last, *, capture, leg=None):
    inputs = [f"cases/fsi/{DECK}"] + [str(args.directory.resolve() / item)
                                       for item in ("lumen.msh", "wall.msh", "part32")]
    cmd = pipe_command(arm, last, capture=capture, leg=leg)
    variables = {"@run@": name, "@arm@": leg or arm, "@solver_arm@": arm, "@first@": str(first), "@last@": str(last),
                 "@mode@": "capture" if capture else "timed"}
    command = []
    for token in args.verifier["command"]:
        for mark, value in variables.items():
            token = token.replace(mark, value)
        command.append(token)
    audit = dict(args.verifier, command=command, scope=dict(
        case=name, profile="pipe" if capture else "pipe_timing", first=first, last=last))
    if not capture:
        command[4:4] = ["--profile", "pipe_timing"]
    validate(audit)
    return dict(id=name, command=cmd, binary=args.binary, inputs=inputs + args.verifier_input,
                disk_mb=args.disk_mb, checkpoint="checkpoint", verify=audit)


def qualification(args):
    decisions = dict(args.decision)
    if len(decisions) != len(ARMS) or len(args.decision) != len(ARMS) or set(decisions) != set(ARMS):
        raise ValueError("provide exactly one evidence decision for each of R, A, B and C")
    cases = []
    for arm, status in decisions.items():
        if status != "RUN":
            continue
        previous, first = "", 1
        for last in MILESTONES:
            name = f"pipe-{arm.lower()}-{last:02d}"
            case = pipe_case(args, name, arm, first, last, capture=True)
            case["retries"] = args.retries
            if previous:
                case.update(needs=[previous], restart_from=previous)
                case["command"] += ["-restart", "{checkpoint}"]
            cases.append(case)
            previous, first = name, last + 1
    return cases


def prediction_pairs(args):
    if sorted(args.decision) != [("A", "RUN"), ("B", "RUN")]:
        raise ValueError("matched measurement needs two RUN decisions")
    if (args.steps, args.pairs) not in ((4, 1), (20, 1), (80, 3), (80, 5)):
        raise ValueError("prediction screen/confirmation uses one pair; formal 80-step timing uses 3 or 5")
    cases = []
    for index in range(1, args.pairs + 1):
        for arm in "AB" if index % 2 else "BA":
            name = f"predict-{args.steps}-{index}-{arm.lower()}"
            case = pipe_case(args, name, "A", 1, args.steps, capture=False, leg=arm)
            case["pair"] = dict(group=f"predict-{args.steps}", index=index, arm=arm,
                                signature=f"official-pipe3d-nodal-32x1-dt1e-4-steps{args.steps}")
            cases.append(case)
    return cases


def check_request(request, arm, *, timed, steps):
    """Bind every request to its slot, including historical and no-RUN decisions."""
    from scripts.workflow.fsi_evidence import identity, scopes

    lock = identity(request["identity"])
    scopes(request["scopes"])
    physical = "A" if timed else arm
    required = dict(ranks=32, threads=1, binding="core", dt=1e-4, first_step=1,
                    last_step=steps if timed else 80, protocol="FSI-QUAL-01",
                    initial_state="official cold start", case_id="official-pipe3d-" + physical)
    if any(lock[key] != value for key, value in required.items()):
        raise ValueError(f"{arm}: registered arm or window differs from the requested experiment")

    # Archived continuous runs spell boolean flags explicitly and have different
    # logging options. Check the operator here, then compare exact argv for RUN.
    tokens = lock["solver_options"]
    options = {}
    for i, token in enumerate(tokens):
        if not token.startswith("-") or not token[1:2].isalpha():
            continue
        key = token.lower()
        if key in options:
            raise ValueError(f"{arm}: repeated solver option {key}")
        options[key] = tokens[i + 1] if i + 1 < len(tokens) and not tokens[i + 1].startswith("-") else "true"
    base = ARMS["R"] if physical == "R" else ITERATIVE
    expected = dict(zip(base[::2], base[1::2]))
    if timed:
        expected["-nonlinear_step_predict_newton"] = "1" if arm == "B" else "0"
    flags = {"-fsi_matrix_free": physical in ("B", "C"), "-fsi_reduced_pc": physical == "C",
             "-nonlinear_true_residual": physical != "R"}
    if (any(options.get(k) != v for k, v in expected.items())
            or any(options.get(k, "false") != str(v).lower() for k, v in flags.items())
            or (not timed and options.get("-nonlinear_step_predict_newton", "0") != "0")
            or options.get("-ksp_gmres_restart", "30") != "30" or "-restart" in options):
        raise ValueError(f"{arm}: registered solver options disagree with the requested arm")


def registered(args):
    """Classify both accepted controls and new work before constructing a batch."""
    from scripts.workflow.fsi_evidence import classify, read

    registry, requests = read(args.registry), read(args.requests)
    timed = args.experiment == "prediction"
    arms = "AB" if timed else "RABC"
    if set(requests) != set(arms):
        raise ValueError(f"expected one registry request per arm in {arms}")
    for arm in arms:
        check_request(requests[arm], arm, timed=timed, steps=args.steps)
    decisions = {arm: classify(registry, requests[arm]) for arm in arms}
    for arm, decision in decisions.items():
        if decision["decision"] != "RUN":
            continue
        lock = requests[arm]["identity"]
        required = dict(solver_options=solver_options("A" if timed else arm, capture=not timed,
                                                      leg=arm if timed else None),
                        binary_sha256=sha256(ROOT / args.binary), yaml_sha256=sha256(ROOT / "cases/fsi" / DECK),
                        mesh_sha256={name: sha256(args.directory / name) for name in ("lumen.msh", "wall.msh")},
                        partition_sha256=sha256(args.directory / "part32/manifest.yaml"))
        if (any(lock[key] != value for key, value in required.items())
                or lock["dependencies"].get("partition_tree") != input_digest(args.directory / "part32")):
            raise ValueError(f"{arm}: registered inputs, solver or window differ from the planned run")
    with args.decisions.open("x", encoding="utf-8") as out:
        json.dump(decisions, out, indent=2, allow_nan=False)
    args.decision = [(arm, entry["decision"]) for arm, entry in decisions.items()]
    if not timed and any(item["decision"] == "RUN" for item in decisions.values()):
        from scripts.workflow.fsi_limits import MASS_LIMITS
        if ("FSI-QUAL-01", sha256(ROOT / "cases/fsi" / DECK), 1e-4) not in MASS_LIMITS:
            raise ValueError("no pre-registered pipe mass limits, qualification plan blocked")
    spec = generate(args)
    if timed:
        from scripts.workflow.fsi_timing import registered_specs
        registered_specs(spec["cases"], args.verifier_input, requests)
    for case in spec["cases"]:
        arm = case["pair"]["arm"] if timed else case["id"].split("-")[1].upper()
        lock = requests[arm]["identity"]
        case["expected_binary_sha256"] = lock["binary_sha256"]
        case["expected_inputs"] = {
            DECK: lock["yaml_sha256"], **lock["mesh_sha256"],
            "part32": lock["dependencies"]["partition_tree"],
            **{Path(f).name: input_digest(ROOT / f) for f in args.verifier_input},
        }
    return spec


def generate(args):
    validate(args.verifier)
    if args.verifier["kind"] != "external" or "scope" in args.verifier:
        raise ValueError("official qualification and performance require an independent external verifier")
    cases = qualification(args) if args.experiment == "qualification" else prediction_pairs(args)
    if not cases:
        raise ValueError("no RUN decision; there is no physical workload to submit")
    return dict(version=1, partition=args.partition, max_parallel=args.max_parallel,
                defaults=dict(nodes=1, ranks=32, threads=1, mem_mb=args.mem_mb, minutes=args.minutes), cases=cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("experiment", choices=("qualification", "prediction"))
    parser.add_argument("directory", type=Path, help="audited lumen.msh, wall.msh and part32")
    parser.add_argument("--partition", required=True)
    parser.add_argument("--binary", required=True)
    parser.add_argument("--mem-mb", type=int, required=True)
    parser.add_argument("--minutes", type=int, required=True, help="per allocation, including verification")
    parser.add_argument("--disk-mb", type=int, required=True, help="per case attempt including raw evidence")
    parser.add_argument("--max-parallel", type=int, default=1)
    parser.add_argument("--retries", type=int, choices=range(4), default=0,
                        help="bounded infrastructure retries for qualification")
    parser.add_argument("--registry", required=True, type=Path)
    parser.add_argument("--requests", required=True, type=Path, help="R/A/B/C or prediction A/B requests")
    parser.add_argument("--decisions", required=True, type=Path, help="fresh output, also written for no RUN")
    parser.add_argument("--steps", type=int, choices=(4, 20, 80), default=4)
    parser.add_argument("--pairs", type=int, choices=(1, 3, 5), default=1)
    parser.add_argument("--verifier", type=Path, required=True,
                        help="external verifier JSON with @run@, @arm@ (experiment leg), @solver_arm@ "
                             "(physical solver), @first@, @last@ and @mode@ args")
    parser.add_argument("--verifier-input", action="append", default=[], help="extra input to seal in ASYNC")
    args = parser.parse_args()
    try:
        args.verifier = json.loads(args.verifier.read_text(encoding="utf-8"))
        spec = registered(args)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.error(str(exc))
    print(json.dumps(spec, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
