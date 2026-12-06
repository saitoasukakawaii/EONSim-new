"""Extract one accepted Newton correction from PETSc int32/real-double binary streams."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import struct
import tempfile


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            result.update(chunk)
    return result.hexdigest()


def objects(path, matrix):
    size = path.stat().st_size
    spans = []
    with path.open("rb") as source:
        while source.tell() < size:
            start = source.tell()
            fmt = ">4i" if matrix else ">2i"
            header = source.read(struct.calcsize(fmt))
            if len(header) != struct.calcsize(fmt):
                raise ValueError(f"partial header in {path} at {start}")
            kind, rows, *tail = struct.unpack(fmt, header)
            if rows <= 0 or kind != (1211216 if matrix else 1211214):
                raise ValueError(f"unexpected PETSc object in {path} at {start}")
            if matrix:
                cols, nz = tail
                if cols != rows or nz <= 0:
                    raise ValueError(f"invalid AIJ dimensions in {path} at {start}")
                length = 4 * rows + 12 * nz
            else:
                length = 8 * rows
            end = source.tell() + length
            if end > size:
                raise ValueError(f"truncated payload in {path} at {start}")
            spans.append((start, end, rows))
            source.seek(end)
    return spans


def fields(line):
    return dict(token.split("=", 1) for token in line.split() if "=" in token)


def accepted_solves(log):
    """Only claim unambiguous no-retry trajectories, with raw outer solves in order."""
    accepted, linear = [], []
    report = None
    for line in log.splitlines():
        if line.startswith("linear_residual "):
            linear.append(line)
        elif line.startswith("solver_report "):
            if report is not None:
                raise ValueError("multiple solver reports before step acceptance")
            report = line
        elif line.startswith("fsi_step="):
            step = fields(line)
            data = fields(report or "")
            n = int(step["snes_iterations"])
            if (int(step["fsi_step"]) != len(accepted) + 1 or n != len(linear)
                    or int(data["linear_started"]) != n or int(data["linear_completed"]) != n
                    or int(data["snes_reason"]) <= 0 or int(data["ksp_reason"]) <= 0
                    or int(data["pc_rebuild_retries"]) != 0 or data["ksp"] != "preonly"
                    or data["pc"] != "lu"
                    or [int(fields(row)["solve"]) for row in linear] != list(range(1, n + 1))):
                raise ValueError("ambiguous capture or unsuccessful direct Newton solve")
            accepted.append((line, report, linear))
            report, linear = None, []
    if not accepted or report or linear:
        raise ValueError("missing final acceptance")
    return accepted


STREAMS = {
    "operator.petsc": "operators.petsc",
    "rhs.petsc": "rhs-stream.petsc",
    "direct.petsc": "direct-stream.petsc",
}


def extract(run, case, partition, destination, step, correction):
    if (run / "run.exit").read_text().strip() != "0":
        raise ValueError("capture job did not exit successfully")
    accepted = accepted_solves((run / "solver.stdout").read_text())
    if not 1 <= step <= len(accepted) or not 1 <= correction <= len(accepted[step-1][2]):
        raise ValueError("correction outside the accepted trajectory")
    index = sum(len(item[2]) for item in accepted[:step-1]) + correction - 1
    total = sum(len(item[2]) for item in accepted)
    spans = {name: objects(run / stream, name == "operator.petsc")
             for name, stream in STREAMS.items()}
    dimensions = [[obj[2] for obj in data] for data in spans.values()]
    if any(len(dims) != total or dims != dimensions[0] for dims in dimensions):
        raise ValueError("PETSc streams do not align with accepted Newton counts")
    if destination.exists():
        raise FileExistsError(destination)
    line, report, linear = accepted[step-1]
    inputs = [run / name for name in (*STREAMS.values(), "solver.stdout", "run.exit")]
    partition_hashes = {p.relative_to(partition).as_posix(): digest(p)
                        for p in sorted(partition.rglob("*")) if p.is_file()}
    if "manifest.yaml" not in partition_hashes:
        raise ValueError("missing captured partition manifest")
    receipt = dict(schema=1, step=step, correction=correction, ordinal=index+1,
                   rows=dimensions[0][index], total_corrections=total,
                   accepted_line=line, solver_line=report, linear_line=linear[correction-1],
                   run=str(run.resolve()), case=str(case.resolve()), partition=str(partition.resolve()),
                   partition_sha256=partition_hashes,
                   sha256={p.name: digest(p) for p in [*inputs, case]}, objects={})
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        out = Path(tmp) / "selected"
        out.mkdir()
        for name, stream in STREAMS.items():
            start, end, _ = spans[name][index]
            with (run / stream).open("rb") as source, (out / name).open("xb") as target:
                source.seek(start)
                remaining = end - start
                while remaining:
                    data = source.read(min(1 << 20, remaining))
                    if not data:
                        raise ValueError("capture stream changed during extraction")
                    target.write(data)
                    remaining -= len(data)
            receipt["sha256"][name] = digest(out / name)
            receipt["objects"][name] = dict(stream=stream, offset=start, bytes=end-start)
        shutil.copyfile(case, out / case.name)
        (out / "capture.json").write_text(json.dumps(receipt, indent=2) + "\n")
        out.rename(destination)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run", "case", "partition", "destination"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--step", type=int, default=1)
    parser.add_argument("--correction", type=int, default=1)
    args = parser.parse_args()
    extract(args.run, args.case, args.partition, args.destination, args.step, args.correction)
