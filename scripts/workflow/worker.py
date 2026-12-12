"""Worker for one Slurm allocation or array element. No scheduling credentials needed."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

from . import archive, recovery, verify
from .common import ROOT, input_digest, input_root, load_plan, read, sha256, source, write
from .resources import available_memory_mib


def check_files(batch: Path, plan: dict, case: dict):
    if str(ROOT) != plan["root"] or source() != plan["source_sha"]:
        raise ValueError("checkout changed")
    if case.get("binary") and sha256(Path(case["binary"])) != case["binary_sha256"]:
        raise ValueError("binary changed")
    if case.get("expected_inputs", case["input_sha256"]) != case["input_sha256"]:
        raise ValueError("staged data differs from the registered input inventory")
    if {p.name for p in input_root(batch, case).iterdir()} != set(case["input_sha256"]):
        raise ValueError("input set changed")
    for name, digest in case["input_sha256"].items():
        if input_digest(input_root(batch, case) / name) != digest:
            raise ValueError(f"changed input {name}")


def execute(batch: Path, item: dict, plan: dict, job_id: str, token: str) -> int:
    case = next(c for c in plan["cases"] if c["id"] == item["id"])
    resource = case["resources"]
    attempt = batch / "cases" / case["id"] / str(item["attempt"])
    work = attempt / "raw"
    work.mkdir(parents=True, exist_ok=False)
    result = dict(id=case["id"], attempt=item["attempt"], sequence=item["sequence"],
                  job_id=job_id, source_sha=plan["source_sha"], metrics={},
                  **{k: resource[k] for k in ("ranks", "threads", "nodes")})
    try:
        allocation = {"SLURM_JOB_NAME": token, "SLURM_JOB_PARTITION": plan["partition"],
                      "SLURM_JOB_NUM_NODES": str(resource["nodes"]),
                      "SLURM_NTASKS": str(resource["ranks"]),
                      "SLURM_CPUS_PER_TASK": str(resource["threads"])}
        for key, expected in allocation.items():
            if os.environ.get(key) != expected:
                raise ValueError(f"{key} differs from plan: {os.environ.get(key)!r} != {expected}")
        memory = {}
        if (whole_node := plan["inventory"].get("whole_node")):
            available = available_memory_mib()
            if os.environ.get("SLURM_JOB_NODELIST") != whole_node or available < resource["mem_mb"]:
                raise ValueError("allocated node or available memory does not match the whole-node budget")
            memory = dict(memory=dict(budget_mib=resource["mem_mb"], available_mib=available,
                                      slurm_request="0"))
        check_files(batch, plan, case)
        if case["verify"].get("scope", {}).get("profile") == "pipe" and "-fsi_weak_form_step" in case["command"]:
            from .fsi_limits import MASS_LIMITS
            deck = case["input_sha256"].get("official_pipe3d_validation_01.yaml")
            if ("FSI-QUAL-01", deck, 1e-4) not in MASS_LIMITS:
                raise ValueError("no pre-registered pipe mass limits, solver not launched")
        parent = recovery.restore(batch, case, plan, item.get("previous", {}))
        tokens = dict(root=str(ROOT), work=str(work), python=sys.executable,
                      inputs=str(input_root(batch, case)), binary=case.get("binary", ""),
                      ranks=str(resource["ranks"]), threads=str(resource["threads"]),
                      checkpoint=parent)
        argv = [arg.format_map(tokens) for arg in case["command"]]
        if shutil.disk_usage(batch).free < case["disk_mb"] * 1024**2:
            raise ValueError("insufficient disk at launch")
        env = dict(os.environ, OMP_NUM_THREADS=tokens["threads"], OPENBLAS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1")
        keys = (*allocation, "SLURM_JOB_ID", "SLURM_ARRAY_JOB_ID", "SLURM_ARRAY_TASK_ID",
                "SLURM_JOB_NODELIST",
                "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
        write(work / "launch.json", dict(argv=argv, case=case, source_sha=plan["source_sha"], previous=item.get("previous"),
                                         env={k: env[k] for k in keys if k in env}, **memory))
        with (work / "solver.stdout").open("xb") as out, (work / "solver.stderr").open("xb") as err:
            start = time.monotonic()
            rc = subprocess.run(argv, cwd=work, env=env, stdout=out, stderr=err,
                                stdin=subprocess.DEVNULL).returncode
            result["elapsed_s"] = time.monotonic() - start
        write(work / "run.exit", rc)
        scope = case["verify"].get("scope", {})
        if rc == 0 and scope.get("profile") == "pipe" and "-fsi_weak_form_step" in argv:
            try:
                from .fsi_capture_index import publish
                publish(work, scope, resource["ranks"])
            except (ValueError, OSError, ImportError, ArithmeticError, KeyError, IndexError, TypeError) as error:
                # Preserve partial evidence. It cannot release this stage.
                result["manifest_sha256"] = archive.seal(work)
                raise ValueError(f"pipe evidence packaging failed: {error}") from error
        result["manifest_sha256"] = archive.seal(work)
        if rc != 0:
            result.update(status="FAIL", reason=f"solver exit {rc}")
        else:
            check_files(batch, plan, case)
            if case.get("checkpoint"):
                recovery.checkpoint(work, case)
            write(attempt / "verifying.json", {"job_id": job_id})
            verdict = verify.verify(case["verify"], work, tokens)
            archive.check(work, result["manifest_sha256"])
            check_files(batch, plan, case)
            if parent:
                recovery.restore(batch, case, plan, item["previous"])
            result.update({k: verdict[k] for k in ("status", "reason", "metrics", "audit") if k in verdict})
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as exc:
        result.update(status="BLOCKED", reason=str(exc))
    write(attempt / "result.json", result)
    return {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[result["status"]]


def run(batch: Path, token: str, digest: str) -> int:
    path = batch / "dispatch" / f"{token}.json"
    if sha256(path) != digest:
        raise ValueError("dispatch changed")
    dispatch = read(path)
    plan = load_plan(batch, dispatch["plan_sha256"])
    items = dispatch["items"]
    if len(items) > 1:
        index = int(os.environ["SLURM_ARRAY_TASK_ID"])
        job_id = f"{os.environ['SLURM_ARRAY_JOB_ID']}_{index}"
        if not 0 <= index < len(items):
            raise ValueError("array index out of range")
    else:
        job_id, index = os.environ["SLURM_JOB_ID"], 0
    return execute(batch, items[index], plan, job_id, token)
