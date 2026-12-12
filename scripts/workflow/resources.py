"""Conservative Slurm capacity snapshots and per-allocation estimates.

Slurm still controls admission. Inventory describes schedulable node capacity,
not an immediate reservation. Memory/disk inputs use MiB, time requests minutes.
"""
import math
from pathlib import Path
import re
import shutil
import socket
from statistics import median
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


def available_memory_mib() -> int:
    info = Path("/proc/meminfo").read_text(encoding="ascii")
    entry = re.search(r"^MemAvailable:\s+(\d+) kB$", info, re.M)
    if entry is None:
        raise ValueError("Linux MemAvailable is unavailable")
    return int(entry[1]) // 1024


def probe(partition: str, root: Path, whole_node_memory_mb: int | None = None) -> dict:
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
    inventory = {
        "partition": partition, "nodes": len(rows),
        "cpus_per_node": min(row[0] for row in rows.values()),
        "mem_mb": min(row[1] for row in rows.values()),
        "max_minutes": min((row[2] for row in rows.values() if row[2] is not None), default=None),
        "free_disk_mb": shutil.disk_usage(path).free // (1024 * 1024),
    }
    if whole_node_memory_mb is not None:
        budget = number(whole_node_memory_mb, "whole-node memory budget")
        host = socket.gethostname().split(".")[0]
        if set(rows) != {host} or inventory["mem_mb"] != 1:
            raise ValueError("whole-node memory mode requires the local compute node and Slurm RealMemory=1")
        available = available_memory_mib()
        if not 1 < budget <= available:
            raise ValueError(f"whole-node budget {budget} MiB exceeds available {available} MiB or is too small")
        inventory.update(mem_mb=budget, slurm_mem_mb=1, whole_node=host, host_available_mb=available)
    return inventory


def _positive(value):
    # Comparisons also filter NaN, infinity, bool and integers larger than binary64.
    return type(value) in (int, float) and 0 < value <= 1.7976931348623157e308


def _budget(rows, ranks, nodes, requested, inv):
    # sacct MaxRSS is per task. Assume all local ranks can reach it simultaneously.
    per_node = math.ceil(ranks / nodes)
    peak = max((row["max_rss_mb"] for row in rows if _positive(row.get("max_rss_mb"))),
               default=0)
    memory = (peak * per_node * 1.25 if peak else min(inv["mem_mb"], 2048 * per_node))
    # Rank choice uses solver time, but the Slurm allocation must also cover
    # validation, checkpoint digests and other work before exit.
    seconds = max((row[key] for row in rows for key in ("elapsed_s", "allocation_s")
                   if _positive(row.get(key))), default=0)
    time = seconds / 60 * 1.5 if seconds else min(inv.get("max_minutes") or 60, 60)
    memory = requested.get("mem_mb", memory)
    time = requested.get("minutes", time)
    if (memory > inv["mem_mb"] or not _positive(time)
            or (inv.get("max_minutes") and time > inv["max_minutes"])):
        return None
    return math.ceil(memory), math.ceil(time)


def estimate(case_id, requested, inv, history):
    """Prefer fastest feasible median rank count and size for the worst sample."""
    nodes = number(requested.get("nodes", 1), "nodes")
    threads = number(requested.get("threads", 1), "threads")
    for key in ("mem_mb", "minutes"):
        if key in requested:
            number(requested[key], key)
    exclusive = requested.get("exclusive", False)
    if type(exclusive) is not bool:
        raise ValueError("exclusive must be boolean")
    capacity = inv["cpus_per_node"] // threads * nodes
    if nodes > inv["nodes"] or capacity < nodes:
        raise ValueError(f"{case_id}: nodes/threads exceed partition capacity")

    samples = {}
    for row in history:
        ranks = row.get("ranks")
        if (row.get("status") == "PASS" and row.get("threads", 1) == threads
                and row.get("nodes", 1) == nodes and type(ranks) is int and nodes <= ranks <= capacity
                and _positive(row.get("elapsed_s"))):
            samples.setdefault(ranks, []).append(row)
    ranks = requested.get("ranks", "auto")
    if ranks == "auto":
        choices = sorted(samples, key=lambda n: (median(x["elapsed_s"] for x in samples[n]), n))
        if not choices:
            choices = [nodes]
    elif number(ranks, "ranks", nodes) > capacity:
        raise ValueError(f"{case_id}: MPI ranks × threads exceed allocation")
    else:
        choices = [ranks]
    for ranks in choices:
        budget = _budget(samples.get(ranks, []), ranks, nodes, requested, inv)
        if budget is not None:
            memory, minutes = budget
            return {"nodes": nodes, "ranks": ranks, "threads": threads, "mem_mb": memory,
                    "minutes": minutes, "exclusive": exclusive}
    raise ValueError(f"{case_id}: memory/time exceeds partition limit")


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
