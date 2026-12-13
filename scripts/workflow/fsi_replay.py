"""Audit serial PETSc real64/int32 captures. No reconstruction of P or x0."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


def check(ok, message):
    if not ok:
        raise ValueError(message)


def replay(folder, n, count, expected, fields=None):
    check(n > 0 and count > 0, "empty trajectory")
    streams = [(folder / (key + ".bin")).read_bytes() for key in "Jbd"]
    check([sha256(s).hexdigest() for s in streams] == list(expected), "capture digest")
    pos = [0] * 3
    if fields is not None:
        check(sorted(i for group in fields.values() for i in group) == list(range(n)),
              "field partition")

    def take(k, length, dtype=">i4"):
        end = pos[k] + length * np.dtype(dtype).itemsize
        check(0 <= length and end <= len(streams[k]), "truncated record")
        data = np.frombuffer(streams[k], dtype, length, pos[k])
        pos[k] = end
        return data

    def real(k, length):
        values = take(k, length, ">f8").astype(np.longdouble)
        check(np.isfinite(values).all(), "nonfinite scalar")
        return values

    def vec(k):
        check(tuple(take(k, 2)) == (1211214, n), "vector header")
        return real(k, n)

    results = []
    for ordinal in range(1, count + 1):
        start = pos.copy()
        code, rows, cols, nz = map(int, take(0, 4))
        check((code, rows, cols) == (1211216, n, n) and n <= nz <= n*n, "matrix header")
        lengths = take(0, n)
        check((lengths > 0).all() and lengths.sum() == nz, "row lengths")
        offsets = np.r_[0, np.cumsum(lengths)]
        j = take(0, nz)
        check((j >= 0).all() and (j < n).all(), "column range")
        for a, b in zip(offsets[:-1], offsets[1:]):
            check(np.unique(j[a:b]).size == b-a, "duplicate column")
        values = real(0, nz)
        rhs, delta = vec(1), vec(2)
        residual = np.add.reduceat(values * delta[j], offsets[:-1]) - rhs
        norm = np.linalg.norm
        ratio = float(norm(residual) / max(np.longdouble("1e-23"), np.longdouble("1e-10") * norm(rhs)))
        check(np.isfinite(ratio), "nonfinite residual")
        hashes = [sha256(s[a:b]).hexdigest() for s, a, b in zip(streams, start, pos)]
        results.append(dict(ordinal=ordinal, hashes=hashes, ratio=ratio, passed=ratio <= 1,
                            residual=float(norm(residual)), rhs=float(norm(rhs)),
                            fields={k: float(norm(residual[v])) for k, v in (fields or {}).items()}))
    check(pos == list(map(len, streams)), "extra records")
    return results


def historical(root):
    failed = replay(root / "1075", 1027, 1, [
        "c3244e19296e1b6d062b7f316d6a6b607618f735f80f156e13ddbe77f6f0a77c",
        "2522686c8435c047c871d92372700705c5441f4d17b995f10620f686be193e0f",
        "7be7f33f88f3a9850346fd072769c58b326ff85b0b9e9f5fec5019ced651ab66"])
    lu = replay(root / "1106/solid", 1027, 8, [
        "6827500c276d37039f5f05f74c6dc0fbeb49d14cf56285384462fdd3974fef8b",
        "34f85ce119723b5cb0a6bb4e5b5ad3d17ac42d0bc5bf8be0e561bc5c4d0c8531",
        "b6e1abda1094583ff0cbc682a1801bcd4195cb87843e20775e478b4bcc655049"])
    check(failed[0]["hashes"][:2] == lu[0]["hashes"][:2], "first equation mismatch")
    check(not failed[0]["passed"] and all(r["passed"] for r in lu), "unexpected verdict")
    return {"1075": failed, "1106": lu}


if __name__ == "__main__":
    print(json.dumps(historical(Path(sys.argv[1])), allow_nan=False))
