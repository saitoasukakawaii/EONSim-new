"""In-place, content-addressed inventory of one completed attempt's raw evidence."""

import hashlib
import json
import os
from pathlib import Path
import stat
import tempfile


def _digest(path: Path) -> tuple[int, str]:
    # Refuse aliases and special devices before opening (a FIFO can block indefinitely).
    info = path.lstat()
    if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
        raise ValueError(f"not a standalone regular file: {path}")
    sha = hashlib.sha256()
    def open_file(name, flags):
        return os.open(name, flags | os.O_NOFOLLOW | os.O_NONBLOCK)

    with open(path, "rb", opener=open_file) as src:
        if not os.path.samestat(info, os.fstat(src.fileno())):
            raise ValueError(f"file changed before hashing: {path}")
        for block in iter(lambda: src.read(1024 * 1024), b""):
            sha.update(block)
        after = os.fstat(src.fileno())
    # st_atime can change solely because this function read the file.
    if (info.st_ino, info.st_dev, info.st_size, info.st_mtime_ns, info.st_ctime_ns) != (
            after.st_ino, after.st_dev, after.st_size, after.st_mtime_ns, after.st_ctime_ns
    ) or not os.path.samestat(after, path.lstat()):
        raise ValueError(f"file changed during hashing: {path}")
    return info.st_size, sha.hexdigest()


def _inventory(work: Path) -> bytes:
    if not work.is_dir() or work.resolve(strict=True) != work.absolute():
        raise ValueError("raw directory must be a real, canonical directory")
    files = {}
    directories = []

    def raise_error(error):
        raise error

    for root, dirs, names in os.walk(work, onerror=raise_error, followlinks=False):
        parent = Path(root)
        for name in dirs:
            path = parent / name
            if not stat.S_ISDIR(path.lstat().st_mode):
                raise ValueError(f"linked directory: {path}")
            directories.append(path.relative_to(work).as_posix())
        for name in names:
            path = parent / name
            size, digest = _digest(path)
            files[path.relative_to(work).as_posix()] = {"bytes": size, "sha256": digest}
    if not files:
        raise ValueError("no raw evidence")
    result = {"schema": 1, "files": files, "directories": sorted(directories)}
    return (json.dumps(result, sort_keys=True, indent=2) + "\n").encode()


def seal(work: Path) -> str:
    """Publish exactly one manifest without overwriting another attempt's record."""
    data = _inventory(work)
    with tempfile.NamedTemporaryFile(dir=work.parent, delete=False) as tmp:
        try:
            tmp.write(data)
            tmp.flush()
            os.fsync(tmp.fileno())
            os.link(tmp.name, work.parent / "manifest.json")
        finally:
            os.unlink(tmp.name)
    return hashlib.sha256(data).hexdigest()


def check(work: Path, digest: str) -> None:
    """Recreate the inventory from disk; never follow paths from a receipt."""
    if _digest(work.parent / "manifest.json")[1] != digest:
        raise ValueError("manifest digest mismatch")
    if hashlib.sha256(_inventory(work)).hexdigest() != digest:
        raise ValueError("raw inventory digest mismatch")
