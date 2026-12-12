"""Restartable, single-writer Slurm controller. An agent never has to poll the queue."""
from collections import defaultdict
from contextlib import contextmanager
import fcntl
import math
from pathlib import Path
import secrets
import shutil
import subprocess
import sys
import time

from . import notify, recovery, report, scheduler
from .common import ROOT, load_plan, read, sha256, source, write


@contextmanager
def locked(batch: Path):
    with (batch / "controller.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError("controller already running") from exc
        yield


def _save(batch, state):
    write(batch / "jobs.json", state)


def _record(batch, state, job):
    pending = state["pending"]
    for i, item in enumerate(pending["items"]):
        state["active"][item["id"]] = {
            **item, "token": pending["token"],
            "job_id": f"{job}_{i}" if len(pending["items"]) > 1 else job,
            "state": "SUBMITTED",
        }
    state["pending"] = None
    _save(batch, state)


def reconcile(batch: Path, token: str, job: str):
    """Operator recovery after lost sbatch response. Never blindly resubmit."""
    with locked(batch):
        state = read(batch / "jobs.json")
        pending = state.get("pending")
        if not pending or token != pending["token"]:
            raise ValueError("no matching uncertain submission")
        if job == "abandon":
            for item in pending["items"]:
                state["results"][item["id"]] = dict(
                    **item, status="BLOCKED", reason=f"operator abandoned submission {token}")
            state["pending"] = None
            _save(batch, state)
            return
        accounting = scheduler.account([job])
        ids = [job] if len(pending["items"]) == 1 else [
            f"{job}_{i}" for i in range(len(pending["items"]))]
        if not job.isdecimal() or any(accounting.get(j, {}).get("name") != token for j in ids):
            raise ValueError("sacct has not confirmed matching job name and array elements")
        _record(batch, state, job)


def _launch(batch, state, plan, group, limit):
    for command in ("sbatch", "sacct"):
        if not shutil.which(command):
            raise ValueError(f"missing {command} on submission host")
    node = None
    if group[0].get("pair"):
        name = group[0]["pair"]["group"]
        node = next((state["results"][c["id"]]["nodelist"] for c in plan["cases"]
                     if c.get("pair", {}).get("group") == name and c["id"] in state["results"]), None)
    token = "eon-" + secrets.token_hex(8)
    items = []
    for case in group:
        cid = case["id"]
        state["sequence"] += 1
        item = dict(id=cid, attempt=1 + len(state["retries"].get(cid, [])),
                    sequence=state["sequence"])
        if case.get("restart_from"):
            item["previous"] = {k: state["results"][case["restart_from"]][k]
                                for k in ("id", "attempt", "manifest_sha256", "result_sha256", "status")}
        items.append(item)
    state["pending"] = dict(token=token, items=items, plan_sha256=state["plan_sha256"])
    path = batch / "dispatch" / f"{token}.json"
    write(path, state["pending"])
    _save(batch, state)  # Write ahead of any side effect in Slurm.
    job = scheduler.submit(batch, token, sha256(path), plan, group[0]["resources"],
                           len(items), limit, node)
    _record(batch, state, job)


def _finish(batch, state, plan, case, item, info):
    cid = item["id"]
    attempt = batch / "cases" / cid / str(item["attempt"])
    outcome = dict(**item, **{k: v for k, v in info.items() if k != "state"},
                   slurm_state=info["state"], status="BLOCKED",
                   reason=f"Slurm {info['state']} ({info['exit_code']})")
    outcome.pop("state")
    path = attempt / "result.json"
    if path.exists():
        try:
            digest = sha256(path)
            result = read(path)
            for key in ("id", "job_id", "sequence", "attempt"):
                if result[key] != item[key]:
                    raise ValueError(f"receipt mismatch: {key}")
            if result["source_sha"] != plan["source_sha"] or sha256(path) != digest:
                raise ValueError("worker receipt or source changed")
            if result["status"] not in {"PASS", "BLOCKED", "FAIL"}:
                raise ValueError("unknown worker status")
            if not isinstance(result["reason"], str) or not isinstance(result["metrics"], dict):
                raise ValueError("invalid receipt reason or metrics")
            if any(type(x) not in (int, float) or not math.isfinite(x)
                   for x in result["metrics"].values()):
                raise ValueError("invalid metrics")
            for key in ("nodes", "ranks", "threads"):
                if result[key] != case["resources"][key]:
                    raise ValueError(f"resource mismatch: {key}")
            if "elapsed_s" in result or result["status"] == "PASS":
                if not math.isfinite(result["elapsed_s"]) or result["elapsed_s"] <= 0:
                    raise ValueError("invalid elapsed time")
            if result["status"] == "PASS":
                report.check_audit(attempt, case, result)
                if case.get("pair") and info["nodelist"] in ("", "unknown", "(null)", "None assigned", "N/A"):
                    raise ValueError("missing paired host")
                if info["state"] != "COMPLETED" or info["exit_code"] != "0:0":
                    raise ValueError("Slurm failed after worker PASS")
                if (read(attempt / "raw" / "run.exit") != 0 or
                        sha256(attempt / "manifest.json") != result["manifest_sha256"]):
                    raise ValueError("solver exit or manifest mismatch")
            fields = ("source_sha", "nodes", "ranks", "threads", "metrics", "elapsed_s",
                      "reason", "status", "manifest_sha256", "audit")
            outcome.update({k: result[k] for k in fields if k in result}, result_sha256=digest)
        except (OSError, KeyError, ValueError, TypeError, OverflowError) as exc:
            outcome.update(status="BLOCKED", reason=str(exc))
    elif info["state"] in recovery.TRANSIENT and item["attempt"] <= case["retries"]:
        # Retry the failed segment only, never read its partially written checkpoint.
        state["retries"].setdefault(cid, []).append(outcome)
        del state["active"][cid]
        return
    else:
        outcome["reason"] += ", missing worker receipt"
    del state["active"][cid]
    state["results"][cid] = outcome


def tick(batch: Path, state: dict, plan: dict) -> bool:
    """Run one accounting, gate, and submission cycle under the controller lock."""
    if state["pending"]:
        raise RuntimeError(f"uncertain submission {state['pending']['token']}, use reconcile")
    cases = {c["id"]: c for c in plan["cases"]}
    active, results = state["active"], state["results"]
    info = scheduler.account([item["job_id"] for item in active.values()])
    # Validate the whole accounting snapshot before committing any result.
    # Watch retries an ambiguous name through its existing bounded I/O path.
    for item in active.values():
        row = info.get(item["job_id"])
        if row and row["name"] != item["token"]:
            mismatch = dict(job_id=item["job_id"], expected=item["token"],
                            observed=row["name"][:128], state=row["state"], at=time.time())
            write(batch / f"accounting-conflict-{time.time_ns()}.json", mismatch)
            raise OSError(f"unexpected Slurm job name for {item['job_id']}")
    for cid, item in list(active.items()):
        receipt = info.get(item["job_id"])
        if not receipt:
            continue  # accounting lag is not a terminal result
        if receipt["state"] in scheduler.TERMINAL:
            _finish(batch, state, plan, cases[cid], item, receipt)
        else:
            verifying = batch / "cases" / cid / str(item["attempt"]) / "verifying.json"
            item["state"] = ("VERIFYING" if receipt["state"] == "RUNNING" and verifying.exists()
                             else receipt["state"])
    ready = []
    for cid, case in cases.items():
        if cid in active or cid in results:
            continue
        bad = [dep for dep in case["needs"] if dep in results and results[dep]["status"] != "PASS"]
        if bad:
            results[cid] = dict(id=cid, status="BLOCKED", reason="failed dependency: " + ", ".join(bad))
        elif all(dep in results for dep in case["needs"]):
            ready.append(case)
    _save(batch, state)
    if len(results) == len(cases):
        report.finalize(batch, plan, results)
        return True
    if not ready or any(cases[cid].get("pair") for cid in active):
        return False
    if source() != plan["source_sha"] or str(ROOT) != plan["root"]:
        raise ValueError("restore the pinned source checkout before submitting")
    # Time paired arms in isolation. Never compete with another job in the same batch.
    if ready[0].get("pair"):
        if not active:
            _launch(batch, state, plan, ready[:1], 1)
        return False
    groups = defaultdict(list)
    for case in ready:
        if not case.get("pair"):
            groups[tuple(sorted(case["resources"].items()))].append(case)
    # Count outstanding elements conservatively across arrays. Excess elements in
    # one array queue inside Slurm, with %limit set to this batch's spare capacity.
    slots = plan["max_parallel"] - len(active)
    for group in groups.values():
        if slots <= 0:
            break
        group = group[:256]
        _launch(batch, state, plan, group, min(slots, len(group)))
        slots -= len(group)
    return False


def drive(batch: Path, mode: str, interval: int, hook: Path | None) -> None:
    """submit returns after first dispatch. watch can be restarted by a service manager."""
    with locked(batch):
        errors = 0
        while not (batch / "READY_FOR_REVIEW").exists():
            state = read(batch / "jobs.json")
            plan = load_plan(batch, state["plan_sha256"])
            try:
                if tick(batch, state, plan):
                    break
                errors = 0
            except (OSError, subprocess.SubprocessError) as exc:
                errors += 1
                if mode != "watch" or state["pending"] or errors >= 3:
                    # A broken scheduler command is not a physics verdict.
                    # Leave the journal intact for tick/watch or reconcile.
                    write(batch / "controller-error.json",
                          dict(reason=str(exc), consecutive_errors=errors,
                               pending=state["pending"], active=state["active"]))
                    raise
                print(f"controller will retry accounting: {exc}", file=sys.stderr, flush=True)
            if mode != "watch":
                return
            time.sleep(interval)
    if hook:
        notify.dispatch(batch, hook)
