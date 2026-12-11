"""At-most-once delivery to an explicitly selected local event consumer."""

import os
import subprocess
from pathlib import Path

from .common import sha256, write
from .resume import checked


def dispatch(batch: Path, hook: Path) -> bool:
    """Run HOOK EVENT_JSON. A crash after claiming requires manual reconciliation."""
    batch = batch.resolve()
    checked(batch)
    if not hook.is_absolute() or not hook.is_file() or not os.access(hook, os.X_OK):
        raise ValueError("hook must be an absolute executable file")
    event = batch / "event.json"
    try:
        # O_EXCL is the durable at-most-once boundary, including lost replies.
        with (batch / "notification.claim").open("x") as claim:
            claim.write(sha256(event) + "\n")
            claim.flush()
            os.fsync(claim.fileno())
    except FileExistsError:
        return False
    receipt = dict(hook=str(hook), event_sha256=sha256(event))
    try:
        completed = subprocess.run([str(hook), str(event)], stdin=subprocess.DEVNULL,
                                   timeout=60, check=False)
    except (OSError, subprocess.TimeoutExpired) as exc:
        write(batch / "notification.json", dict(receipt, status="UNKNOWN", error=str(exc)))
        raise RuntimeError("hook outcome unknown, check notification.json") from exc
    ok = completed.returncode == 0
    write(batch / "notification.json", dict(receipt, status="DELIVERED" if ok else "FAILED",
                                             exit_code=completed.returncode))
    if not ok:
        raise RuntimeError("hook exited unsuccessfully, check notification.json")
    return True
