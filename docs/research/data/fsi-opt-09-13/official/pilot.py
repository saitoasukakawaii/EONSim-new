"""Run one assembled official pipe trajectory, capturing original-operator and per-field checks."""
import argparse
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import signal
import subprocess
import time

from audit import audit

GIB = 1024**3
FLAGS = ["-pc_recipe", "physics", "-pc_plan_schur_approx", "nodal", "-ksp_type", "fgmres",
         "-ksp_pc_side", "right", "-ksp_norm_type", "unpreconditioned", "-ksp_rtol", "1e-8",
         "-ksp_atol", "1e-12", "-ksp_max_it", "100", "-nonlinear_true_residual", "true",
         "-ksp_converged_reason", "-solver_report", "-solver_rank_report", "-linear_report", "-fsi_step_timing"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def available():
    for line in Path("/proc/meminfo").read_text().splitlines():
        if line.startswith("MemAvailable:"):
            return int(line.split()[1])*1024
    raise RuntimeError("MemAvailable unavailable")


def run(command, log, reserve):
    minimum = available() if reserve is not None else None
    if reserve is not None and minimum < reserve:
        log.write_text("Process start deferred by the requested host memory reserve\n")
        return {"exit_code":None,"memory_guard_stopped":True,"wall_seconds":0,
                "min_host_mem_available_bytes":minimum,"stdout_sha256":sha(log)}
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    start = time.perf_counter()
    stopped = False
    with log.open("w") as out:
        try:
            p = subprocess.Popen(command, stdout=out, stderr=subprocess.STDOUT, env=env, start_new_session=True)
        except OSError as error:
            out.write(str(error)+"\n")
            out.flush()
            return {"exit_code":None, "memory_guard_stopped":False, "wall_seconds":time.perf_counter()-start,
                    "min_host_mem_available_bytes":minimum, "stdout_sha256":sha(log)}
        try:
            while p.poll() is None:
                if reserve is not None:
                    minimum = min(minimum, available())
                if reserve is not None and minimum < reserve:
                    stopped = True
                    os.killpg(p.pid, signal.SIGTERM)
                    try:
                        p.wait(timeout=2)
                    except subprocess.TimeoutExpired:
                        os.killpg(p.pid, signal.SIGKILL)
                    break
                time.sleep(.12)
        finally:
            if p.poll() is None:
                os.killpg(p.pid, signal.SIGKILL)
            p.wait()
    return {"exit_code": p.returncode, "memory_guard_stopped": stopped, "wall_seconds": time.perf_counter()-start,
            "min_host_mem_available_bytes": minimum, "stdout_sha256": sha(log)}


def compare_reference(work, reference, count, result):
    prior = json.loads((reference/"result.json").read_text())
    for key in ("binary_sha256", "ranks", "input_sha256", "partition_sha256"):
        if prior[key] != result[key]:
            raise ValueError(f"Reference {key} differs")
    if prior["options"] != FLAGS or prior["trajectory"]["exit_code"] != 0 or prior["requested_steps"] < count:
        raise ValueError("Reference must be a successful baseline trajectory covering the selected prefix")
    path = Path(__file__).resolve().parents[2]/"fsi-opt-01-08/trajectory/run.py"
    spec = importlib.util.spec_from_file_location("trajectory", path)
    trajectory = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(trajectory)
    endpoints = {}
    for step in range(1,count+1):
        endpoints[step] = trajectory.endpoint_metrics((reference,"pipe"),(work,"pipe"),step,result["ranks"])
    passed = all(field["passed"] for metrics in endpoints.values() for field in metrics.values())
    (work/"field-comparison.json").write_text(json.dumps({"mixed_absolute":trajectory.ATOL,
        "mixed_relative":trajectory.RTOL, "reference_stdout_sha256":prior["trajectory"]["stdout_sha256"],
        "passed":passed, "endpoints":endpoints},indent=2)+"\n")
    if not passed:
        raise ValueError("A field exceeded the screening tolerance; see field-comparison.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--mpiexec", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--ranks", type=int, default=8)
    parser.add_argument("--steps", type=int, default=1)
    parser.add_argument("--partition", type=Path, help="Reuse the named partitions, e.g. for a same-partition comparison")
    parser.add_argument("--tuned", action="store_true", help="Use four retained corrections and probe PC drift every fourth opportunity")
    parser.add_argument("--reference", type=Path, help="Compare all nine native fields to a matched baseline run directory")
    parser.add_argument("--reserve-gib", type=float, help="Optional local Linux MemAvailable guard in GiB")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without Python -O so the original-equation checks execute")
    if args.ranks < 1 or not 1 <= args.steps <= 80:
        parser.error("Use positive ranks and 1 to 80 fixed steps for this official case")
    if args.reserve_gib is not None and (not math.isfinite(args.reserve_gib) or args.reserve_gib <= 0):
        parser.error("--reserve-gib must be finite and positive")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("Work directory must be empty to preserve existing run artifacts")
    exe, case = args.exe.resolve(), args.case.resolve()
    meshes = {p.name: sha(p) for p in (case, case.parent/"lumen.msh", case.parent/"wall.msh")}
    flags = list(FLAGS)
    if args.tuned:
        flags.extend(["-nonlinear_krylov_recycle", "4", "-nonlinear_adaptive_pc", "true",
                      "-nonlinear_pc_probe_interval", "4", "-nonlinear_pc_max_reuse", "8"])
    protocol = {"ranks": args.ranks, "requested_steps": args.steps, "input_sha256": meshes, "options": flags}
    token = hashlib.sha256(json.dumps(protocol, sort_keys=True).encode()).hexdigest()
    result = dict(protocol, protocol_sha256=token, binary_sha256=sha(exe),
                  reserve_bytes=int(args.reserve_gib*GIB) if args.reserve_gib is not None else None,
                  mpiexec_sha256=sha(args.mpiexec.resolve()),
                  scope="Assembled current Jacobian. Native VTU every endpoint. No checkpoint prefix supplied.")
    part = args.partition.resolve() if args.partition else work/"part"
    if args.partition:
        if not (part/"manifest.yaml").is_file() or any(not (part/f"rank_{i}.h5").is_file() for i in range(args.ranks)):
            parser.error("The specified partition lacks a manifest or a requested rank file")
        result["prepare"] = {"reused":True}
    else:
        result["prepare"] = run([exe, "-case", case, "-prepare", part, "-parts", str(args.ranks)],
                            work/"prepare.log", result["reserve_bytes"])
    if result["prepare"].get("reused") or result["prepare"]["exit_code"] == 0:
        result["partition_sha256"] = {p.name: sha(p) for p in sorted(part.iterdir()) if p.is_file()}
        command = [args.mpiexec, "-n", str(args.ranks), exe, "-case", case, "-partition", part,
                   "-stop_after", str(args.steps), "-output", work/"pipe.vtu", "-linear_protocol_hash", token, *flags]
        result["trajectory"] = run(command, work/"trajectory.log", result["reserve_bytes"])
    receipt = work/"result.json"
    receipt.write_text(json.dumps(result, indent=2)+"\n")
    if result.get("trajectory",{}).get("exit_code") != 0:
        raise SystemExit("Official trajectory failed; see result.json and logs")
    summary = audit(work,work/"audit",args.steps,True,args.tuned)
    if args.reference:
        compare_reference(work, args.reference.resolve(), args.steps, result)
    print(json.dumps(summary),flush=True)


if __name__ == "__main__":
    main()
