"""Conservative Slurm capacity snapshots and per-allocation estimates.

Slurm still controls admission. Inventory describes schedulable node capacity,
not an immediate reservation. Memory/disk inputs use MiB, time requests minutes.
"""
import math
from pathlib import Path
import re
import shutil
import subprocess


def number(value, label, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError(f"{label} must be an integer >= {minimum}")
    return value


def partition_name(value):
    if not isinstance(value, str) or not re.fullmatch(r"[a-zA-Z0-9_][a-zA-Z0-9_.-]*", value):
        raise ValueError(f"invalid partition: {value!r}")
    return value


def _minutes(limit):
    if limit.lower() in {"infinite", "unlimited"}:
        return None
    days, _, clock = limit.rpartition("-")
    parts = clock.split(":")
    if len(parts) not in (2, 3) or not all(p.isdigit() for p in parts):
        raise ValueError(f"unsupported Slurm limit: {limit!r}")
    # Slurm prints [days-]hours:minutes:seconds or minutes:seconds.
    hours, minutes, _ = map(int, ["0"] * (3 - len(parts)) + parts)
    return number(int(days or 0) * 1440 + hours * 60 + minutes, "time limit")


def probe(partition: str, root: Path) -> dict:
    """Use minima across the partition so any eligible node can fit the job."""
    args = ["sinfo", "-N", "-h", "-p", partition_name(partition), "-o", "%N|%c|%m|%l|%T"]
    lines = subprocess.check_output(args, text=True, timeout=30).splitlines()
    rows = {}
    for line in lines:
        if not line.strip():
            continue
        name, cpus, mem, limit, state = (col.strip() for col in line.split("|"))
        # Include busy nodes: batch jobs can queue behind existing allocations.
        if state.lower() in {"idle", "allocated", "mixed", "completing"}:
            rows[name] = (int(cpus), int(mem), _minutes(limit))
    if not rows:
        raise ValueError(f"no usable nodes reported for {partition}")
    path = root.resolve()
    while not path.exists():
        path = path.parent
    return {
        "partition": partition, "nodes": len(rows),
        "cpus_per_node": min(row[0] for row in rows.values()),
        "mem_mb": min(row[1] for row in rows.values()),
        "max_minutes": min((row[2] for row in rows.values() if row[2] is not None), default=None),
        "free_disk_mb": shutil.disk_usage(path).free // (1024 * 1024),
    }


def _positive(value):
    return type(value) in (int, float) and math.isfinite(value) and value > 0


def estimate(case_id, requested, inv, history):
    """Prefer fastest median historical rank count and size for the worst sample."""
    from statistics import median

    nodes = number(requested.get("nodes", 1), "nodes")
    threads = number(requested.get("threads", 1), "threads")
    exclusive = requested.get("exclusive", False)
    if type(exclusive) is not bool:
        raise ValueError("exclusive must be boolean")
    capacity = inv["cpus_per_node"] // threads * nodes
    if nodes > inv["nodes"] or capacity < nodes:
        raise ValueError(f"{case_id}: nodes/threads exceed partition capacity")

    samples = {}
    for row in history:
        if not isinstance(row, dict):
            raise ValueError("history entries must be objects")
        ranks = row.get("ranks")
        if (row.get("id") == case_id and row.get("status") == "PASS"
                and row.get("threads", 1) == threads and row.get("nodes", 1) == nodes
                and type(ranks) is int and nodes <= ranks <= capacity
                and _positive(row.get("elapsed_s"))):
            samples.setdefault(ranks, []).append(row)
    ranks = requested.get("ranks", "auto")
    if ranks == "auto":
        ranks = min(samples, key=lambda n: (median(x["elapsed_s"] for x in samples[n]), n),
                    default=nodes)
    if number(ranks, "ranks", nodes) > capacity:
        raise ValueError(f"{case_id}: MPI ranks × threads exceed allocation")
    rows = samples.get(ranks, [])
    max_rss = max((row["max_rss_mb"] for row in rows if _positive(row.get("max_rss_mb"))),
                  default=0)
    # sacct MaxRSS is a per-task maximum. Assume all local ranks can reach it.
    per_node = math.ceil(ranks / nodes)
    memory = math.ceil(max_rss * per_node * 1.25) if max_rss else min(inv["mem_mb"], 2048 * per_node)
    seconds = max((row["elapsed_s"] for row in rows), default=0)
    minutes = math.ceil(seconds * 1.5 / 60) if seconds else min(inv.get("max_minutes") or 60, 60)
    memory = number(requested.get("mem_mb", memory), "mem_mb")
    minutes = number(requested.get("minutes", minutes), "minutes")
    if memory > inv["mem_mb"] or (inv.get("max_minutes") and minutes > inv["max_minutes"]):
        raise ValueError(f"{case_id}: memory/time exceeds partition limit")
    return {"nodes": nodes, "ranks": ranks, "threads": threads, "mem_mb": memory,
            "minutes": minutes, "exclusive": exclusive}


def parallel_limit(cases, inventory, requested):
    """Bound concurrent jobs by the largest regular job, excluding isolated pairs."""
    limits = [requested, len(cases)]
    for case in cases:
        res = case["resources"]
        if case.get("pair"):
            continue
        sharing = 1 if res["exclusive"] else min(
            inventory["cpus_per_node"] // (res["threads"] * math.ceil(res["ranks"] / res["nodes"])),
            inventory["mem_mb"] // res["mem_mb"])
        limits.append(inventory["nodes"] // res["nodes"] * sharing)
    return min(limits)
