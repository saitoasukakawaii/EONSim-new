"""Generate ASYNC plans for official pipe_3D qualification and paired prediction tests."""
import argparse
import json
from pathlib import Path

from scripts.workflow.verify import validate


DECK = "official_pipe3d_validation_01.yaml"
MILESTONES = (1, 4, 20, 80)
DECISIONS = ("REUSE", "REVERIFY", "RUN", "BLOCKED")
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


def pipe_case(args, name, arm, first, last, *, capture, prediction=None):
    inputs = [f"cases/fsi/{DECK}"] + [str(args.directory.resolve() / item)
                                       for item in ("lumen.msh", "wall.msh", "part32")]
    cmd = ["mpirun", "-n", "{ranks}", "--map-by", "core", "--bind-to", "core", "--report-bindings",
           "{binary}", "-case", "{inputs}/" + DECK, "-partition", "{inputs}/part32",
           "-output", "{work}/pipe.vtu", "-stop_after", str(last), "-checkpoint", "{work}/checkpoint",
           *ARMS[arm], "-nonlinear_true_residual", "true", "-linear_report", "-solver_report",
           "-snes_converged_reason", "-ksp_converged_reason", "-options_left"]
    if capture:
        cmd += ["-linear_evidence_prefix", "{work}/correction",
                "-snes_monitor_solution", "binary:snes-state.petsc",
                "-snes_monitor_residual", "binary:snes-residual.petsc",
                "-snes_monitor_solution_update", "binary:snes-update.petsc"]
    else:
        cmd += ["-log_view", ":petsc-events.txt", "-fsi_step_timing", "-solver_rank_report"]
    if prediction is not None:
        cmd += ["-ksp_gmres_restart", "30", "-nonlinear_step_predict_newton", str(prediction)]
    variables = {"@run@": name, "@arm@": arm, "@first@": str(first), "@last@": str(last),
                 "@mode@": "capture" if capture else "timed"}
    audit = {**args.verifier, "command": [variables.get(arg, arg) for arg in args.verifier["command"]]}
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
    if (args.steps, args.pairs) not in ((4, 1), (20, 1), (80, 3), (80, 5)):
        raise ValueError("prediction screen/confirmation uses one pair; formal 80-step timing uses 3 or 5")
    cases = []
    for index in range(1, args.pairs + 1):
        for arm in "AB" if index % 2 else "BA":
            name = f"predict-{args.steps}-{index}-{arm.lower()}"
            case = pipe_case(args, name, "A", 1, args.steps, capture=False, prediction=int(arm == "B"))
            case["pair"] = dict(group=f"predict-{args.steps}", index=index, arm=arm,
                                signature=f"official-pipe3d-nodal-32x1-dt1e-4-steps{args.steps}")
            cases.append(case)
    return cases


def decision(value):
    arm, _, status = value.partition("=")
    if arm not in ARMS or status not in DECISIONS:
        raise argparse.ArgumentTypeError("expected ARM=REUSE|REVERIFY|RUN|BLOCKED")
    return arm, status


def generate(args):
    validate(args.verifier)
    if args.verifier["kind"] != "external":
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
    parser.add_argument("--decision", type=decision, action="append", default=[])
    parser.add_argument("--steps", type=int, choices=(4, 20, 80), default=4)
    parser.add_argument("--pairs", type=int, choices=(1, 3, 5), default=1)
    parser.add_argument("--verifier", type=Path, required=True,
                        help="external verifier JSON with optional @run@, @arm@, @first@, @last@ and @mode@ args")
    parser.add_argument("--verifier-input", action="append", default=[], help="extra input to seal in ASYNC")
    args = parser.parse_args()
    try:
        args.verifier = json.loads(args.verifier.read_text(encoding="utf-8"))
        spec = generate(args)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(spec, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
