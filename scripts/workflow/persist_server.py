"""Server-only spool. Run daemon on a site-approved host, never call a model.

Only small, typed review receipts leave this process. Solver logs, checkpoints,
vectors, input manifests and independent verifier originals stay in runs/.
"""
import argparse
import contextlib
import fcntl
import getpass
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

from .common import read, write, sha256
from .persist_state import ID, SHA, DIGEST, canonical, digest, relative, MAX_RECEIPT
from .persist_snapshot import source
from . import resume

REQUEST = {"schema", "task", "token", "commit", "archive", "spec", "spec_sha256",
           "protected", "site_sha256", "cpu_hours", "disk_mib"}
JOB = re.compile(r"[0-9]+(?:_[0-9]+)?\Z")
METRIC = re.compile(r"[A-Za-z][A-Za-z0-9_.-]{0,79}\Z")


def checked_request(q):
    if not isinstance(q, dict) or set(q) != REQUEST or q["schema"] != 1:
        raise ValueError("invalid request schema")
    if not ID.fullmatch(q["task"]) or not SHA.fullmatch(q["commit"]):
        raise ValueError("invalid task/source")
    for k in ("token", "archive", "spec_sha256", "site_sha256"):
        if not DIGEST.fullmatch(q[k]):
            raise ValueError("invalid " + k)
    relative(q["spec"])
    if not isinstance(q["protected"], dict) or q["protected"].get(q["spec"]) != q["spec_sha256"]:
        raise ValueError("unprotected plan")
    for p, h in q["protected"].items():
        relative(p)
        if not DIGEST.fullmatch(h):
            raise ValueError("invalid protected hash")
    if (type(q["cpu_hours"]) not in (int, float) or not math.isfinite(q["cpu_hours"])
            or q["cpu_hours"] <= 0 or type(q["disk_mib"]) is not int or q["disk_mib"] <= 0):
        raise ValueError("invalid reservation")
    return q


def check_token(token):
    if not DIGEST.fullmatch(token):
        raise ValueError("invalid token")
    return token


def enqueue(root, q):
    q = checked_request(q)
    requests = root/"requests"
    requests.mkdir(parents=True, exist_ok=True, mode=0o700)
    dst = requests/q["token"]
    if not dst.exists():
        with tempfile.TemporaryDirectory(dir=requests, prefix=".enqueue-") as p:
            tmp = Path(p)/"request"
            tmp.mkdir()
            write(tmp/"request.json", q)
            try:
                tmp.rename(dst)
            except OSError:
                if not dst.is_dir():
                    raise
    if read(dst/"request.json") != q:
        raise ValueError("token conflicts with another immutable request")
    return {"token": q["token"], "request_sha256": digest(q), "status": "QUEUED"}


def category(reason):
    s = str(reason).lower()
    for key, words in (
        ("UNCERTAIN_SUBMISSION", ("pending submission", "uncertain submission")),
        ("DISK", ("disk", "no space left")),
        ("MEMORY", ("out of memory", "oom", "memory")),
        ("TIMEOUT", ("timeout", "time limit", "timed out")),
        ("MPI", ("mpi_", "mpi error", "collective", "rank")),
        ("INPUT_IDENTITY", ("digest", "identity", "changed", "mismatch")),
        ("NUMERICS", ("residual", "jacobian", "power", "convergence", "mass")),
        ("MISSING_EVIDENCE", ("missing", "evidence", "not found")),
        ("SOLVER_EXIT", ("solver exit",)),
    ):
        if any(w in s for w in words):
            return key
    return "OTHER"


def status(root, token):
    req = root/"requests"/check_token(token)
    if not req.is_dir():
        return {"token": token, "status": "ABSENT"}
    q = checked_request(read(req/"request.json"))
    if q["token"] != token:
        raise ValueError("request identity mismatch")
    if (req/"review.json").is_file():
        result = read(req/"review.json")
        if result["token"] != token or result["request_sha256"] != digest(q):
            raise ValueError("receipt identity mismatch")
        return result
    batch = root/"runs"/token
    jobs = read(batch/"jobs.json") if (batch/"jobs.json").is_file() else {}
    state = "UNKNOWN" if jobs.get("pending") else "RUNNING" if jobs else "QUEUED"
    ids = sorted({str(x.get("job_id")) for x in jobs.get("active", {}).values()
                  if JOB.fullmatch(str(x.get("job_id")))})
    return {"token": token, "request_sha256": digest(q), "commit": q["commit"],
            "status": state, "jobs": ids[:256]}


def site_config(path):
    s = read(path)
    required = {"schema", "python", "build", "build_timeout_s", "max_active_batches",
                "max_cpu_hours", "max_disk_mib", "metric_keys", "allow_screening",
                "whole_node_memory_mib"}
    if set(s) != required or s["schema"] != 1 or not Path(s["python"]).is_absolute():
        raise ValueError("invalid site config")
    if (not isinstance(s["build"], list) or not all(isinstance(cmd, list) and cmd
            and all(isinstance(x, str) and x for x in cmd) for cmd in s["build"])
            or type(s["allow_screening"]) is not bool
            or not isinstance(s["metric_keys"], list)
            or not all(isinstance(x, str) and METRIC.fullmatch(x) for x in s["metric_keys"])):
        raise ValueError("invalid site command/metrics")
    for k in ("build_timeout_s", "max_active_batches", "max_disk_mib"):
        if type(s[k]) is not int or s[k] < 1:
            raise ValueError("invalid site limit")
    if (type(s["max_cpu_hours"]) not in (int, float) or not math.isfinite(s["max_cpu_hours"])
            or s["max_cpu_hours"] <= 0):
        raise ValueError("invalid site CPU limit")
    if s["whole_node_memory_mib"] is not None and (type(s["whole_node_memory_mib"]) is not int
                                                  or s["whole_node_memory_mib"] <= 0):
        raise ValueError("invalid whole-node memory limit")
    return s


def publish(req, q, state, code, **fields):
    receipt = dict(schema=1, token=q["token"], task=q["task"], commit=q["commit"],
                   archive=q["archive"], spec_sha256=q["spec_sha256"],
                   request_sha256=digest(q), status=state, code=code, **fields)
    if len(canonical(receipt).encode()) > MAX_RECEIPT:
        raise ValueError("review receipt too large")
    # Only the server daemon owns publication.
    if (req/"review.json").exists():
        raise ValueError("terminal receipt already published")
    write(req/"review.json", receipt)


def command(argv, cwd, log, timeout, fd):
    # Inherit the service lock: a killed controller cannot restart while the
    # existing direct child is still executing. No shell, no model credentials.
    with log.open("ab") as out:
        return subprocess.run(argv, cwd=cwd, stdout=out, stderr=out,
                              stdin=subprocess.DEVNULL, timeout=timeout,
                              env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
                              pass_fds=(fd,)).returncode


def render(value, replacements):
    if isinstance(value, str):
        for a, b in replacements.items():
            value = value.replace(a, b)
        return value
    if isinstance(value, list):
        return [render(x, replacements) for x in value]
    if isinstance(value, dict):
        return {k: render(v, replacements) for k, v in value.items()}
    return value


def inspect_plan(spec, q, s):
    for case in spec["cases"]:
        v = case["verify"]
        if v["kind"] != "external":
            if not s["allow_screening"]:
                raise ValueError("production requests require independent external verification")
            continue
        cmd = v["command"]
        if len(cmd) < 2 or cmd[0] != "{python}" or not cmd[1].startswith("{root}/"):
            raise ValueError("independent verifier must be a protected snapshot script")
        rel = cmd[1][len("{root}/"):]
        if rel not in q["protected"]:
            raise ValueError("external verifier is not pinned")


def collect(root, req, q, s):
    batch = root/"runs"/q["token"]
    summary = resume.checked(batch)
    if summary["source_sha"] != q["commit"]:
        raise ValueError("summary source mismatch")
    if summary["status"] == "PASS":
        resume._check_acceptance(batch, summary)  # raw rehash ON SERVER only
    plan = read(batch/"resource_plan.json")
    inspect_plan(plan, q, s)
    cases = {case["id"]: case for case in plan["cases"]}
    results = []
    for name, result in sorted(summary["results"].items()):
        if not ID.fullmatch(name):
            raise ValueError("invalid case identity")
        row = {"id": name, "status": result["status"],
               "code": category(result.get("reason")) if result["status"] != "PASS" else "OK"}
        for k in ("job_id", "manifest_sha256", "result_sha256"):
            v = result.get(k)
            if isinstance(v, str) and (JOB if k == "job_id" else DIGEST).fullmatch(v):
                row[k] = v
        for k in ("elapsed_s", "max_rss_mb", "ranks", "nodes", "threads", "attempt"):
            v = result.get(k)
            if type(v) in (int, float) and math.isfinite(v):
                row[k] = v
        spec = cases[name]["verify"]
        row["verification_level"] = "SCREENING"
        if spec["kind"] == "external":
            profile = spec.get("scope", {}).get("profile")
            row["verification_level"] = {"pipe": "SCOPED_EXTERNAL",
                                         "pipe_timing": "TIMING_EXTERNAL"}.get(profile, "EXTERNAL")
            audit = result.get("audit")
            if audit:
                from .report import manifest
                attempt = manifest(batch, result).parent
                verdict = attempt / relative(audit["verdict"])
                if (verdict.parent.parent != attempt or verdict.name != "verdict.json"
                        or verdict.resolve() != verdict.absolute() or verdict.stat().st_nlink != 1
                        or sha256(verdict) != audit["verdict_sha256"]
                        or read(verdict)["status"] != result["status"]):
                    raise ValueError("external decision changed")
                row["verdict_sha256"] = audit["verdict_sha256"]
            elif result["status"] == "PASS":
                raise ValueError("missing external decision")
            else:
                row["verification_level"] = "UNVERIFIED"
        row["metrics"] = {k: v for k, v in result.get("metrics", {}).items()
                          if k in s["metric_keys"] and type(v) in (int, float) and math.isfinite(v)}
        results.append(row)
    publish(req, q, summary["status"], "VERIFIED" if summary["status"] == "PASS" else "GATE",
            event_sha256=sha256(batch/"event.json"), plan_sha256=sha256(batch/"resource_plan.json"),
            results=results, counts=summary["counts"], raw_transferred=False,
            evidence_sha256=digest(results))


def reconcile_pending(batch, python, src, log, fd):
    pending = read(batch/"jobs.json").get("pending")
    if not pending:
        return True
    name = pending["token"]
    if not re.fullmatch(r"eon-[0-9a-f]{16}", name):
        raise ValueError("invalid Slurm dispatch identity")
    # Positive unique match only. An empty/ambiguous response is NOT permission
    # to submit again. Existing ASYNC reconcile performs sacct array checks.
    candidates = set()
    for args in (["squeue", "-h", "-u", getpass.getuser(), "-n", name, "-o", "%A|%j"],
                 ["sacct", "-X", "-n", "-P", "-u", getpass.getuser(), "-S", "now-7days",
                  "--name", name, "-o", "JobIDRaw,JobName"],
                 ["sacct", "-n", "-P", "-u", getpass.getuser(), "-S", "now-7days",
                  "-o", "JobID,JobName"]):
        try:
            out = subprocess.check_output(args, text=True, timeout=20, stderr=subprocess.DEVNULL)
        except (OSError, subprocess.SubprocessError):
            continue
        for line in out.splitlines():
            parts = line.strip().split("|")
            if len(parts) >= 2 and parts[1] == name and parts[0].split("_")[0].isdecimal():
                candidates.add(parts[0].split("_")[0])
    if len(candidates) != 1:
        return False
    return command([python, "-B", "-m", "scripts.workflow", "reconcile", str(batch),
                    name, candidates.pop()], src, log, 60, fd) == 0


def tick_request(root, req, site_path, s, fd):
    q = checked_request(read(req/"request.json"))
    if req.name != q["token"] or sha256(site_path) != q["site_sha256"]:
        raise ValueError("site or request identity changed")
    if q["cpu_hours"] > s["max_cpu_hours"] or q["disk_mib"] > s["max_disk_mib"]:
        publish(req, q, "BLOCKED", "SITE_BUDGET")
        return
    src = root/"sources"/q["commit"]
    if source(src, q["archive"]) != q["commit"]:
        raise ValueError("snapshot identity mismatch")
    for rel, h in q["protected"].items():
        if sha256(src/relative(rel)) != h:
            raise ValueError("approved plan/verifier changed")
    log = req/"controller.log"
    batch = root/"runs"/q["token"]
    if (batch/"READY_FOR_REVIEW").is_file():
        try:
            collect(root, req, q, s)
        except (ValueError, OSError, KeyError, TypeError) as exc:
            # READY is terminal, but corrupt evidence is not scientific PASS.
            # Preserve all original files and never resubmit this request.
            if not (req/"review.json").exists():
                publish(req, q, "BLOCKED", "MISSING_EVIDENCE")
        return
    python = s["python"]
    build = root/"builds"/q["token"]
    built = req/"built.json"
    if not built.exists():
        if build.exists():
            # A previous build died without a durable receipt. Do not overwrite
            # unknown output or start a solver from a partial build.
            publish(req, q, "BLOCKED", "INCOMPLETE_BUILD")
            return
        if shutil.disk_usage(root).free < q["disk_mib"]*1024*1024:
            publish(req, q, "BLOCKED", "DISK")
            return
        build.mkdir(parents=True)
        variables = {"source": str(src), "build": str(build), "python": python}
        for argv in s["build"]:
            if command([a.format_map(variables) for a in argv], build, log,
                       s["build_timeout_s"], fd):
                publish(req, q, "FAIL", "BUILD")
                return
        write(built, {"commit": q["commit"], "site_sha256": q["site_sha256"]})
    if read(built) != {"commit": q["commit"], "site_sha256": q["site_sha256"]}:
        raise ValueError("build receipt identity mismatch")
    if not (batch/"jobs.json").exists():
        if batch.exists():
            publish(req, q, "BLOCKED", "INCOMPLETE_PLAN")
            return
        spec = render(read(src/relative(q["spec"])),
                      {"@BUILD@": str(build), "@SOURCE@": str(src)})
        inspect_plan(spec, q, s)
        spec_path = req/"rendered.json"
        write(spec_path, spec)
        argv = [python, "-B", "-m", "scripts.workflow", "plan", str(batch), str(spec_path)]
        if s["whole_node_memory_mib"] is not None:
            argv += ["--whole-node-memory-mib", str(s["whole_node_memory_mib"])]
        if command(argv, src, log, 300, fd):
            publish(req, q, "BLOCKED", "PLAN")
            return
    plan = read(batch/"resource_plan.json")
    if plan["source_sha"] != q["commit"]:
        raise ValueError("planned source mismatch")
    limits = plan["upper_bounds"]
    if (limits["reserved_cpu_hours"] > q["cpu_hours"]
            or limits["attempts_disk_mib"] > q["disk_mib"]):
        publish(req, q, "BLOCKED", "PLAN_BUDGET")
        return
    if not reconcile_pending(batch, python, src, log, fd):
        return
    # tick does not spawn a new detached controller. The service is the owner.
    command([python, "-B", "-m", "scripts.workflow", "tick", str(batch)],
            src, log, 120, fd)
    # Collect on the next tick through the single fail-closed terminal path.


@contextlib.contextmanager
def service_lock(root):
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    with (root/"persist-server.lock").open("a") as f:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield f.fileno()


def service_tick(root, site_path, fd):
    s = site_config(site_path)
    root.joinpath("runs").mkdir(exist_ok=True)
    requests = root/"requests"
    requests.mkdir(exist_ok=True)
    pending = [p for p in sorted(requests.iterdir()) if p.is_dir()
               and DIGEST.fullmatch(p.name) and not (p/"review.json").exists()]
    active = [p for p in pending if (root/"runs"/p.name/"jobs.json").exists()]
    # Continue every already-active batch; new requests cannot starve it.
    queued = [p for p in pending if p not in active]
    for req in active + queued[:max(0, s["max_active_batches"]-len(active))]:
        try:
            tick_request(root, req, site_path, s, fd)
        except (ValueError, OSError, KeyError, TypeError, subprocess.SubprocessError) as exc:
            with (req/"controller.log").open("a") as out:
                print(type(exc).__name__, str(exc), file=out)
            # With possible Slurm side effects, retain the ASYNC journal and poll.
            # Never create a replacement batch. A pre-launch failure is terminal.
            if not (root/"runs"/req.name/"jobs.json").exists() and not (req/"review.json").exists():
                try:
                    q = checked_request(read(req/"request.json"))
                    publish(req, q, "BLOCKED", category(exc))
                except (ValueError, OSError, KeyError, TypeError):
                    pass


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", required=True, type=Path)
    p.add_argument("--site", type=Path)
    p.add_argument("--interval", type=int, default=60)
    p.add_argument("action", choices=["enqueue", "status", "tick", "daemon"])
    p.add_argument("token", nargs="?")
    a = p.parse_args()
    root = a.root.resolve()
    os.umask(0o077)
    if a.action == "enqueue":
        payload = sys.stdin.buffer.read(MAX_RECEIPT+1)
        if len(payload) > MAX_RECEIPT:
            raise ValueError("oversized request")
        print(canonical(enqueue(root, json.loads(payload))))
    elif a.action == "status":
        print(canonical(status(root, a.token)))
    else:
        if not a.site or a.interval < 10:
            p.error("site config required; interval at least 10 seconds")
        with service_lock(root) as fd:
            while True:
                service_tick(root, a.site.resolve(), fd)
                if a.action == "tick":
                    break
                time.sleep(a.interval)


if __name__ == "__main__":
    main()
