"""Narrow Slurm CLI surface. Keep submission uncertainty distinct from job failure."""
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

from .common import ROOT

TERMINAL = {"BOOT_FAIL", "CANCELLED", "COMPLETED", "DEADLINE", "FAILED", "NODE_FAIL",
            "OUT_OF_MEMORY", "PREEMPTED", "REVOKED", "TIMEOUT"}


def submit(batch: Path, token: str, digest: str, plan: dict, resource: dict,
           count: int, limit: int, nodelist: str | None = None) -> str:
    memory = f"{resource['mem_mb']}M"
    whole_node = plan["inventory"].get("whole_node")
    if whole_node:
        if (not resource["exclusive"] or limit != 1 or resource["nodes"] != 1 or
                nodelist not in (None, whole_node)):
            raise ValueError("whole-node memory mode requires a single exclusive node")
        memory, nodelist = "0", whole_node
    args = ["sbatch", "--parsable", "--no-requeue", "--job-name=" + token,
            "--partition=" + plan["partition"], "--chdir=" + str(ROOT),
            "--output=" + str(batch / "dispatch" / (token + "-%j.log")),
            f"--nodes={resource['nodes']}", f"--ntasks={resource['ranks']}",
            f"--ntasks-per-node={math.ceil(resource['ranks'] / resource['nodes'])}",
            f"--cpus-per-task={resource['threads']}", f"--mem={memory}",
            f"--time={resource['minutes']}"]
    if resource["exclusive"]:
        args.append("--exclusive")
    if nodelist:
        args.append("--nodelist=" + nodelist)
    if count > 1:
        args.append(f"--array=0-{count - 1}%{limit}")
    cmd = [sys.executable, "-B", "-m", "scripts.workflow", "worker", str(batch), token, digest]
    # sbatch interprets #SBATCH directives. Keep user argv entirely out of the script.
    script = "#!/bin/sh\nexec " + shlex.join(cmd) + "\n"
    env = {k: v for k, v in os.environ.items() if not k.startswith("SBATCH_")}
    out = subprocess.run(args, input=script, text=True, stdout=subprocess.PIPE,
                         env=env, check=True, timeout=90).stdout.strip()
    if not re.fullmatch(r"[0-9]+(?:;[a-zA-Z0-9_.-]+)?", out):
        raise ValueError(f"unknown sbatch reply {out!r} for {token}")
    return out.split(";")[0]


def account(job_ids) -> dict:
    """Read parent/array states and per-step peak task RSS, never use a .batch exit as parent."""
    parents = sorted({j.split("_")[0] for j in job_ids})
    if not parents:
        return {}
    if not all(re.fullmatch(r"[0-9]+", parent) for parent in parents):
        raise ValueError("invalid Slurm job ID")
    # Slurm 20.02 rejects --array. Completed elements have individual IDs
    # without it, too. Never map a collapsed pending range onto its children.
    args = ["sacct", "-nP", "--units=M", "-j", ",".join(parents),
            "-o", "JobID,State,ExitCode,NodeList,MaxRSS,ElapsedRaw,JobName"]
    rows = subprocess.check_output(args, text=True, timeout=60)
    records, peak = {}, {}
    for line in rows.splitlines():
        job, state, code, nodes, rss, elapsed, name = line.split("|")
        parent = job.split(".")[0]
        if not re.fullmatch(r"[0-9]+(?:_[0-9]+)?", parent):
            continue
        if re.fullmatch(r"[0-9]+(?:\.[0-9]+)?M?", rss):
            peak[parent] = max(peak.get(parent, 0), math.ceil(float(rss.rstrip("M"))))
        if job == parent:
            records[job] = dict(state=state.split()[0].rstrip("+"), exit_code=code,
                                nodelist=nodes, allocation_s=int(elapsed or 0), name=name)
    for job, record in records.items():
        if job in peak:
            record["max_rss_mb"] = peak[job]
    return records
