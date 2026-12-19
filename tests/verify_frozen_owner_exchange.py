"""Synthetic, process-count independent oracle for the frozen pressure RAS replay."""

import argparse
from array import array
import math
from pathlib import Path
import subprocess
import tempfile


N = 154
STEPS = 8
LOWER, UPPER = -.75, .25


def patches():
    for k in range(4):
        start, stop = k*N//4, (k+1)*N//4
        yield range(start, stop), range(max(0, start-1), min(N, stop+1))


def ownership(ranks):
    # Interleaved owners force both gather and restricted scatter across ranks.
    owner = [i % ranks for i in range(N)]
    entries = owner.copy()
    remote, returned = 0, 0
    for k, (inner, outer) in enumerate(patches()):
        host = k*ranks//4
        # Reverse the factorization order while retaining the natural output order.
        entries.extend((len(outer), len(inner), *reversed(outer), *inner))
        remote += sum(owner[i] != host for i in outer)
        returned += sum(owner[i] != host for i in inner)
    return entries, remote, returned


def reference(diagonal, rhs):
    # Solve each tridiagonal restriction in physical order by Thomas elimination,
    # independently of the dense column-major LAPACK solve and MPI exchange.
    target = [math.nan]*N
    for inner, outer in patches():
        d = diagonal[outer.start:outer.stop]
        x = rhs[outer.start:outer.stop]
        for i in range(1, len(outer)):
            multiplier = LOWER/d[i-1]
            d[i] -= multiplier*UPPER
            x[i] -= multiplier*x[i-1]
        x[-1] /= d[-1]
        for i in range(len(outer)-2, -1, -1):
            x[i] = (x[i] - UPPER*x[i+1])/d[i]
        for i in inner:
            target[i] = x[i-outer.start]
    return target


def samples():
    frozen = array("d")
    for step in range(STEPS):
        diagonal = [3 + (step + i % 13)/16 for i in range(N)]
        rhs = [((step+3)*(i+7) % 29 - 14)/16 for i in range(N)]
        matrix = array("d", [0.]) * (N*N)
        for i in range(N):
            matrix[i*N+i] = diagonal[i]
            if i:
                matrix[i*N+i-1] = LOWER
                matrix[(i-1)*N+i] = UPPER
        frozen.extend(matrix)
        frozen.extend(rhs)
        frozen.extend(reference(diagonal, rhs))
    return frozen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ranks", type=int, choices=(1, 2, 4), required=True)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    if len(args.command) < 2 or args.command[0] != "--":
        parser.error("Expected -- followed by an MPI launcher command")

    with tempfile.TemporaryDirectory() as tmp:
        def run(rejection=None):
            result = subprocess.run(args.command[1:], cwd=tmp, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, timeout=20)
            if rejection:
                if result.returncode == 0 or rejection not in result.stdout:
                    raise RuntimeError(f"Expected rejection {rejection!r}\n{result.stdout}")
            elif result.returncode:
                raise RuntimeError(f"Frozen replay failed\n{result.stdout}")
            return result.stdout

        entries, remote, returned = ownership(args.ranks)
        map_file = Path(tmp) / f"map{args.ranks}"
        map_file.write_text(" ".join(map(str, entries))+"\n", encoding="ascii")
        frozen = samples()
        binary = Path(tmp) / "frozen"
        binary.write_bytes(frozen.tobytes())
        output = run()
        lines = [s for s in output.splitlines() if s.startswith(f"{args.ranks},")]
        if len(lines) != STEPS:
            raise RuntimeError(f"Missing replay steps\n{output}")
        for step, line in enumerate(lines, 1):
            *counts, gap = line.split(",")
            if list(map(int, counts)) != [args.ranks, step, remote, returned] or not 0 <= float(gap) < 1e-11:
                raise RuntimeError(f"Wrong ownership counts or solve: {line}")
            print(line)

        if args.ranks == 1:
            corrupted = frozen[:]
            corrupted[-1] += 1
            binary.write_bytes(corrupted.tobytes())
            run("target mismatch")
            binary.write_bytes(frozen.tobytes()[:-1])
            run("truncated frozen data")
            binary.write_bytes(frozen.tobytes())
            entries[-1] = entries[-2]
            map_file.write_text(" ".join(map(str, entries))+"\n", encoding="ascii")
            run("invalid inner row")


if __name__ == "__main__":
    main()
