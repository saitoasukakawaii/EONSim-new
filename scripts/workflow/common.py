"""Single-filesystem publication of batch state, shared by controller and workers."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]


def atomic(path: Path, text: str) -> None:
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                     delete=False) as stream:
        tmp = Path(stream.name)
        try:
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
            os.replace(tmp, path)
        finally:
            tmp.unlink(missing_ok=True)


def read(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write(path: Path, value) -> None:
    atomic(path, json.dumps(value, allow_nan=False, ensure_ascii=False,
                            indent=2, sort_keys=True) + "\n")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def source() -> str:
    """Only plan or launch from the pinned, clean checkout on shared storage."""
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()
    if git("status", "--porcelain", "--untracked-files=no"):
        raise ValueError("tracked worktree changed, use a clean worktree for the batch")
    return git("rev-parse", "HEAD")


def load_plan(batch: Path, expected: str) -> dict:
    path = batch / "resource_plan.json"
    if sha256(path) != expected:
        raise ValueError("resource_plan.json changed since planning")
    return read(path)
