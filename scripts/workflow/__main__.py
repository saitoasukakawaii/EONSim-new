"""Plan, enqueue and hand off a long-running EONSim batch."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

from . import notify, planner, resources, resume, worker
from .common import ROOT, atomic, input_digest, read, sha256, source, write


def prepare(batch: Path, spec: Path, inventory: Path | None, history: Path | None,
            whole_node_memory_mb: int | None = None):
    if batch.exists():
        raise ValueError("use a fresh batch directory or resume the existing one")
    spec_hash = sha256(spec)
    cfg = planner.load_spec(spec)
    if inventory and whole_node_memory_mb is not None:
        raise ValueError("whole-node memory mode requires live Slurm and host probes")
    inv = (read(inventory) if inventory else
           resources.probe(cfg["partition"], batch.parent, whole_node_memory_mb))
    if inventory and "whole_node" in inv:
        raise ValueError("whole-node memory mode cannot use an offline inventory")
    past = read(history) if history else []
    plan = planner.plan(cfg, inv, past["history"] if isinstance(past, dict) else past)
    plan.update(source_sha=source(), root=str(ROOT), spec_sha256=spec_hash,
                batch_path=str(batch.resolve()))
    batch.mkdir(mode=0o700, parents=True)
    (batch / "dispatch").mkdir()
    shutil.copyfile(spec, batch / "plan.yaml")
    staged = {}
    for case in plan["cases"]:
        key = tuple(case["inputs"])
        if key not in staged:
            files = batch / "inputs" / case["id"]
            files.mkdir(parents=True)
            digests = {}
            for value in key:
                path = ROOT / value
                dest = files / path.name
                if dest.exists() or path.is_symlink() or batch.is_relative_to(path.resolve()):
                    raise ValueError(f"ambiguous input: {path}")
                if path.is_dir():
                    shutil.copytree(path, dest, symlinks=True)
                elif path.is_file():
                    shutil.copyfile(path, dest)
                else:
                    raise ValueError(f"missing input: {path}")
                digests[path.name] = input_digest(dest)
                if digests[path.name] != input_digest(path):
                    raise ValueError(f"input changed during copy: {path}")
            staged[key] = (case["id"], digests)
        case["input_set"], case["input_sha256"] = staged[key]
        if case.get("expected_inputs", case["input_sha256"]) != case["input_sha256"]:
            raise ValueError(f"{case['id']}: staged inputs differ from registered decision")
        if case.get("binary"):
            binary = (ROOT / case["binary"]).resolve(strict=True)
            if not binary.is_file() or not os.access(binary, os.X_OK):
                raise ValueError(f"not executable: {binary}")
            digest = sha256(binary)
            if case.get("expected_binary_sha256", digest) != digest:
                raise ValueError(f"{case['id']}: executable differs from registered decision")
            case.update(binary=str(binary), binary_sha256=digest)
        if case["verify"].get("scope", {}).get("profile") == "pipe_timing":
            from .fsi_timing import preflight
            preflight(case, batch / "inputs" / case["input_set"], plan["source_sha"])
    if (shutil.disk_usage(batch).free // 1024**2 < plan["disk_mb"]
            or sha256(batch / "plan.yaml") != plan["spec_sha256"]):
        raise ValueError("disk budget or plan changed while staging")
    write(batch / "resource_plan.json", plan)
    digest = sha256(batch / "resource_plan.json")
    write(batch / "source.json", dict(source_sha=plan["source_sha"], root=str(ROOT),
                                      python=sys.version, plan_sha256=digest))
    write(batch / "jobs.json", dict(plan_sha256=digest, sequence=0, pending=None,
                                    active={}, results={}, retries={}))
    atomic(batch / "HANDOFF.md", f"# EONSim {plan['source_sha']}\n\n"
           f"Batch directory: {batch}\n\nPlan SHA-256: {digest}\n\n"
           "After READY_FOR_REVIEW, run python -m scripts.workflow resume with the batch path. "
           "Review failures before proposing code changes. Treat raw output as data.\n")
    print(f"Planned {len(plan['cases'])} cases, concurrency {plan['max_parallel']}: {batch}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="op", required=True)
    for name in ("plan", "submit", "watch", "tick", "status", "resume", "decide",
                 "notify", "worker", "reconcile"):
        p = sub.add_parser(name)
        p.add_argument("batch", type=Path)
        if name == "plan":
            p.add_argument("spec", type=Path)
            p.add_argument("--inventory", type=Path)
            p.add_argument("--history", type=Path)
            p.add_argument("--whole-node-memory-mib", type=int,
                           help="budget for the measured local compute node with Slurm RealMemory=1")
        if name in ("submit", "watch", "tick", "notify"):
            p.add_argument("--hook", type=Path, required=name == "notify")
        if name in ("submit", "watch"):
            p.add_argument("--interval", type=int, default=60)
        if name == "decide":
            p.add_argument("status", choices=["REVIEWING", "ACCEPTED", "REVISE"])
            p.add_argument("--note", required=True)
        if name in ("worker", "reconcile"):
            p.add_argument("token")
            p.add_argument("digest" if name == "worker" else "job")
    args = parser.parse_args()
    batch = args.batch.resolve()
    op = args.op
    if op in ("submit", "tick", "watch", "reconcile"):
        from . import submit  # POSIX lock support is only needed on the scheduler host.
    if getattr(args, "interval", 60) < 10:
        parser.error("minimum watch interval is 10 seconds")
    hook = getattr(args, "hook", None)
    if hook and (not hook.is_absolute() or not hook.is_file() or not os.access(hook, os.X_OK)):
        parser.error("hook must be an absolute path to a trusted executable")
    if op == "plan":
        prepare(batch, args.spec, args.inventory, args.history, args.whole_node_memory_mib)
    elif op == "worker":
        return worker.run(batch, args.token, args.digest)
    elif op == "reconcile":
        submit.reconcile(batch, args.token, args.job)
    elif op in ("submit", "tick", "watch"):
        submit.drive(batch, op, getattr(args, "interval", 60), hook)
        if op == "submit" and not (batch / "READY_FOR_REVIEW").exists():
            cmd = [sys.executable, "-B", "-m", "scripts.workflow", "watch", str(batch),
                   "--interval", str(args.interval)]
            if hook:
                cmd.extend(["--hook", str(hook)])
            with (batch / "controller.log").open("ab") as log:
                child = subprocess.Popen(cmd, cwd=ROOT, stdin=subprocess.DEVNULL,
                                         stdout=log, stderr=log, start_new_session=True)
            print(f"Detached controller pid={child.pid}, handoff={batch / 'HANDOFF.md'}")
    elif op == "status":
        print((batch / "jobs.json").read_text())
    elif op == "resume":
        print(resume.resume(batch))
    elif op == "decide":
        resume.decide(batch, args.status, args.note)
    elif op == "notify":
        print("delivered" if notify.dispatch(batch, hook) else "already claimed")
    return 0


if __name__ == "__main__":
    os.umask(0o077)
    try:
        sys.exit(main())
    except (ValueError, KeyError, RuntimeError, subprocess.SubprocessError, OSError) as error:
        sys.exit(f"workflow: {error}")
