"""Single-filesystem publication of batch state, shared by controller and workers."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]


def atomic(path: Path, text: str) -> None:
    # Windows disallows replacing an open NamedTemporaryFile.
    stream = tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         newline="\n", delete=False)
    tmp = Path(stream.name)
    try:
        with stream:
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
    # A PERSIST server uses a verified immutable archive, not a Git checkout.
    # Keep the existing clean-Git contract for legacy ASYNC users.
    from .persist_snapshot import MARKER, source as snapshot_source
    if (ROOT / MARKER).exists():
        if (ROOT / ".git").exists():
            raise ValueError("snapshot receipt cannot replace a real Git identity")
        return snapshot_source(ROOT)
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


def input_digest(path: Path) -> str:
    """Include the layout and contents of a staged partition directory."""
    if path.is_symlink():
        raise ValueError(f"linked input: {path}")
    if path.is_file():
        return sha256(path)
    if not path.is_dir():
        raise ValueError(f"invalid input: {path}")
    entries = [[part.name, input_digest(part)] for part in sorted(path.iterdir())]
    if not entries:
        raise ValueError(f"empty input directory: {path}")
    return hashlib.sha256(json.dumps(entries).encode()).hexdigest()


def input_root(batch: Path, case: dict) -> Path:
    return batch / "inputs" / case["input_set"]
