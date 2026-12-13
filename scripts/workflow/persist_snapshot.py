"""Git-free immutable source snapshot transport; standalone server bootstrap."""
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import sys
import tarfile
import tempfile

MARKER = "EONSIM_SOURCE.json"
SHA = re.compile(r"[0-9a-f]{40}\Z")
HASH = re.compile(r"[0-9a-f]{64}\Z")


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def safe(name):
    p = PurePosixPath(name)
    if not name or p.is_absolute() or "\\" in name or any(
            x in ("", ".", "..", ".git", MARKER) for x in name.split("/")):
        raise ValueError("unsafe snapshot member")
    return p


def inventory(root):
    rows = {}
    for parent, dirs, files in os.walk(root, followlinks=False):
        for n in dirs + files:
            p = Path(parent)/n
            mode = p.lstat().st_mode
            if stat.S_ISLNK(mode) or not (stat.S_ISDIR(mode) or stat.S_ISREG(mode)):
                raise ValueError("linked or special snapshot entry")
            if p == root/MARKER:
                if not stat.S_ISREG(mode):
                    raise ValueError("invalid snapshot marker")
                continue
            rel = p.relative_to(root).as_posix()
            safe(rel)
            if stat.S_ISDIR(mode):
                continue
            rows[rel] = [p.stat().st_size, sha(p), bool(mode & stat.S_IXUSR)]
    return rows


def source(root, expected=None):
    root = Path(root)
    marker = root/MARKER
    if marker.is_symlink() or not marker.is_file() or marker.stat().st_size > 32*1024*1024:
        raise ValueError("missing snapshot receipt")
    data = json.loads(marker.read_text())
    if (set(data) != {"schema", "commit", "archive", "files"} or data["schema"] != 1
            or not SHA.fullmatch(data["commit"]) or not HASH.fullmatch(data["archive"])
            or (expected is not None and data["archive"] != expected)
            or inventory(root) != data["files"]):
        raise ValueError("snapshot identity or contents changed")
    return data["commit"]


def install(root, commit, expected, stream, max_mib):
    """Only regular files/directories; verify before atomic publication.
    A trusted authenticated SSH client supplies the expected archive digest.
    No authenticity claim against an attacker with the same server UID.
    """
    root = Path(root).resolve()
    if not SHA.fullmatch(commit) or not HASH.fullmatch(expected) or max_mib <= 0:
        raise ValueError("invalid snapshot identity/budget")
    root.mkdir(parents=True, exist_ok=True, mode=0o700)
    final = root/commit
    if final.is_symlink():
        raise ValueError("linked snapshot destination")
    if final.exists():
        if source(final, expected) != commit:
            raise ValueError("snapshot commit mismatch")
        # Consume stdin so a repeated upload cannot fail with a broken pipe.
        total = 0
        for block in iter(lambda: stream.read(1024*1024), b""):
            total += len(block)
            if total > max_mib*1024*1024:
                raise ValueError("snapshot transfer budget exceeded")
        return final
    with tempfile.TemporaryDirectory(dir=root, prefix=".receive-") as tmp:
        tmp = Path(tmp)
        archive = tmp/"archive.tar.gz"
        limit = max_mib*1024*1024
        total = 0
        with archive.open("xb") as out:
            for block in iter(lambda: stream.read(1024*1024), b""):
                total += len(block)
                if total > limit:
                    raise ValueError("snapshot transfer budget exceeded")
                out.write(block)
        if sha(archive) != expected:
            raise ValueError("archive digest mismatch")
        dest = tmp/"source"
        dest.mkdir()
        seen, expanded = set(), 0
        with tarfile.open(archive, "r:gz") as tf:
            for m in tf:
                p = safe(m.name.rstrip("/"))
                name = p.as_posix()
                if name in seen or len(seen) >= 100000:
                    raise ValueError("duplicate or excessive archive members")
                seen.add(name)
                target = dest.joinpath(*p.parts)
                if m.isdir():
                    target.mkdir(parents=True, exist_ok=True)
                    continue
                if not m.isfile() or m.size < 0:
                    raise ValueError("unsupported archive member")
                expanded += m.size
                if expanded > limit:
                    raise ValueError("expanded snapshot budget exceeded")
                target.parent.mkdir(parents=True, exist_ok=True)
                with tf.extractfile(m) as inp, target.open("xb") as out:
                    shutil.copyfileobj(inp, out)
                target.chmod(0o555 if m.mode & 0o111 else 0o444)
                if target.stat().st_size < 1024 and target.read_bytes().startswith(
                        b"version https://git-lfs.github.com/spec/v1\n"):
                    raise ValueError("unresolved Git LFS pointer")
        files = inventory(dest)
        if not files:
            raise ValueError("empty snapshot")
        (dest/MARKER).write_text(json.dumps(dict(schema=1, commit=commit,
                                                 archive=expected, files=files),
                                            sort_keys=True, allow_nan=False)+"\n")
        (dest/MARKER).chmod(0o444)
        try:
            dest.rename(final)
        except OSError:
            if not final.is_dir() or source(final, expected) != commit:
                raise
        if source(final, expected) != commit:
            raise ValueError("published snapshot mismatch")
    return final


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("commit")
    parser.add_argument("digest")
    parser.add_argument("max_mib", type=int)
    parser.add_argument("--probe", action="store_true")
    args = parser.parse_args()
    os.umask(0o077)
    if args.probe:
        if not SHA.fullmatch(args.commit) or not HASH.fullmatch(args.digest):
            raise ValueError("invalid snapshot identity")
        final = args.root/args.commit
        if final.is_symlink():
            raise ValueError("linked snapshot")
        present = final.exists()
        if present and source(final, args.digest) != args.commit:
            raise ValueError("snapshot identity mismatch")
        print(json.dumps({"commit": args.commit, "archive": args.digest, "present": present}))
        sys.exit(0)
    install(args.root, args.commit, args.digest, sys.stdin.buffer, args.max_mib)
    print(json.dumps({"commit": args.commit, "archive": args.digest}))
