"""Only published checkpoints of a verified predecessor may enter another attempt."""
import math
from pathlib import Path
import re

from . import archive

TRANSIENT = {"NODE_FAIL", "BOOT_FAIL", "PREEMPTED"}


def checkpoint(raw: Path, case: dict) -> Path:
    """Single-file wrapper or EONSim v3 directory. Solver validates HDF5 signatures."""
    path = raw / case["checkpoint"]
    if not path.resolve().is_relative_to(raw.resolve()):
        raise ValueError("checkpoint escapes raw archive")
    if path.is_file() and path.stat().st_size:
        return path
    version, name = (path / "current").read_text().split()
    if version != "EONSim_checkpoint_v3" or not re.fullmatch(r"generation_[0-9]+", name):
        raise ValueError("invalid current checkpoint generation")
    generation = path / name
    fmt, n, step, t, dt = (generation / "manifest").read_text().split()
    if (fmt != version or int(n) != case["resources"]["ranks"] or int(step) < 0
            or not math.isfinite(float(t) + float(dt)) or float(t) < 0 or float(dt) <= 0):
        raise ValueError("invalid checkpoint manifest")
    gate = case["verify"]
    if gate["kind"] == "fsi":
        end = gate["start_time"] + (gate["last_step"] - gate["first_step"] + 1) * gate["dt"]
        if (int(step) != gate["last_step"] or not math.isfinite(end)
                or abs(float(t) - end) > min(1e-11 * abs(end), gate["dt"] / 4)):
            raise ValueError("checkpoint does not cover verified window")
    for rank in range(int(n)):
        state = generation / f"state_rank{rank}.h5"
        if not state.is_file() or not state.stat().st_size:
            raise ValueError(f"missing checkpoint for rank {rank}")
    return generation


def restore(batch: Path, case: dict, plan: dict, previous: dict) -> str:
    if not case.get("restart_from"):
        return ""
    parent = next(c for c in plan["cases"] if c["id"] == case["restart_from"])
    if (previous["status"] != "PASS" or previous["id"] != parent["id"]
            or case["resources"]["ranks"] != parent["resources"]["ranks"]):
        raise ValueError("incompatible predecessor")
    raw = batch / "cases" / parent["id"] / str(previous["attempt"]) / "raw"
    archive.check(raw, previous["manifest_sha256"])
    return str(checkpoint(raw, parent))
