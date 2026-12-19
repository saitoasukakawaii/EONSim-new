"""Extract one accepted Newton correction from PETSc int32/real-double binary streams."""

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import struct
import subprocess
import tempfile
import uuid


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


def accepted_solves(log, protocol):
    """Only claim unambiguous no-retry trajectories, with raw outer solves in order."""
    accepted, linear = [], []
    report = None
    for line in log.splitlines():
        if "step_retry=" in line:
            raise ValueError("step_retry in capture")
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
            identity = [fields(row) for row in linear]
            if not all(math.isfinite(float(d[k])) and float(d[k]) >= 0
                       for d in identity for k in ("norm", "rhs_norm")):
                raise ValueError("invalid residual norm in capture")
            if (any(d.get("protocol_hash") != protocol or d.get("identity_mode") != "capture"
                    or int(d["step"]) != int(step["fsi_step"]) or int(d["attempt"]) != 1
                    for d in [data, *identity])
                    or any(int(d["pc_attempt"]) != 1 or int(d["newton"]) != i or int(d["ksp_reason"]) <= 0
                           for i, d in enumerate(identity, 1))):
                raise ValueError("missing or inconsistent capture-only identity")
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


def extract(run, destination, step, correction):
    start, finish = read_run(run)
    case = Path(start["case"])
    if (run / "run.exit").read_text().strip() != "0":
        raise ValueError("capture job did not exit successfully")
    accepted = accepted_solves((run / "solver.stdout").read_text(), finish["start_sha256"])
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
    receipt = dict(schema=2, step=step, attempt=1, correction=correction, ordinal=index+1,
                   rows=dimensions[0][index], total_corrections=total,
                   accepted_line=line, solver_line=report, linear_line=linear[correction-1],
                   run=str(run.resolve()), case=str(case), partition=start["partition"],
                   job_id=start["job_id"], start_sha256=finish["start_sha256"],
                   finish_sha256=digest(run/"capture-finish.json"),
                   partition_sha256=start["inputs"]["partition_sha256"],
                   sha256={**finish["sha256"], case.name: start["inputs"]["case_sha256"]}, objects={})
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        out = Path(tmp) / "selected"
        out.mkdir()
        for name, stream in STREAMS.items():
            begin, end, _ = spans[name][index]
            with (run / stream).open("rb") as source, (out / name).open("xb") as target:
                source.seek(begin)
                remaining = end - begin
                while remaining:
                    data = source.read(min(1 << 20, remaining))
                    if not data:
                        raise ValueError("capture stream changed during extraction")
                    target.write(data)
                    remaining -= len(data)
            receipt["sha256"][name] = digest(out / name)
            receipt["objects"][name] = dict(stream=stream, offset=begin, bytes=end-begin)
        shutil.copyfile(case, out / case.name)
        if digest(out / case.name) != start["inputs"]["case_sha256"]:
            raise ValueError("case changed after capture")
        (out / "capture.json").write_text(json.dumps(receipt, indent=2) + "\n")
        out.rename(destination)



def write_json(path, obj):
    with path.open("x") as dest:
        json.dump(obj, dest, indent=2, allow_nan=False)
        dest.write("\n")


def hashes(directory):
    return {p.relative_to(directory).as_posix(): digest(p)
            for p in sorted(directory.rglob("*")) if p.is_file()}


def inputs(exe, case, partition):
    parts = hashes(partition)
    if "manifest.yaml" not in parts:
        raise ValueError("missing partition manifest")
    return dict(exe_sha256=digest(exe), case_sha256=digest(case), partition_sha256=parts)


def launcher(mpiexec, ranks):
    binary = shutil.which(str(mpiexec))
    if not binary or ranks < 1:
        raise ValueError("missing MPI launcher or invalid rank count")
    return [str(Path(binary).resolve()), "-n", str(ranks), "--map-by", "core", "--bind-to", "core", "--report-bindings"]


def launch(argv, cwd, logs):
    if os.environ.get("PETSC_OPTIONS"):
        raise ValueError("capture/replay requires a clean PETSC_OPTIONS")
    with (logs / "solver.stdout").open("xb") as stdout, (logs / "solver.stderr").open("xb") as stderr:
        proc = subprocess.run(argv, cwd=cwd, stdout=stdout, stderr=stderr)
    (logs / "run.exit").write_text(f"{proc.returncode}\n")
    if proc.returncode:
        raise RuntimeError(f"MPI exit {proc.returncode}, see {logs}")


def capture_argv(start, protocol):
    return [*start["mpi"], start["exe"], "-case", start["case"], "-partition", start["partition"],
            "-output", str(Path(start["run"]) / "pipe.vtu"), "-stop_after", "1",
            "-ksp_type", "preonly", "-pc_type", "lu", "-pc_factor_mat_solver_type", "superlu_dist",
            "-solver_report", "-linear_report", "-linear_capture_only", "true",
            "-linear_protocol_hash", protocol, "-snes_monitor", "-snes_linesearch_monitor",
            "-snes_converged_reason", "-ksp_converged_reason",
            "-ksp_view_mat", "binary:operators.petsc::append",
            "-ksp_view_rhs", "binary:rhs-stream.petsc::append",
            "-ksp_view_solution", "binary:direct-stream.petsc::append", "-options_left"]


RUN_FILES = (*STREAMS.values(), "solver.stdout", "solver.stderr", "run.exit")


def capture(exe, case, part, run, ranks, mpiexec):
    exe, case, part = [path.resolve(strict=True) for path in (exe, case, part)]
    run = run.resolve()
    run.mkdir()  # Sole writer, also excludes stale append streams.
    initial = inputs(exe, case, part)
    start = dict(schema=2, uuid=uuid.uuid4().hex, run=str(run), exe=str(exe), case=str(case),
                 partition=str(part), job_id=os.getenv("SLURM_JOB_ID"), ranks=ranks,
                 mpi=launcher(mpiexec, ranks), inputs=initial)
    write_json(run / "capture-start.json", start)
    protocol = digest(run / "capture-start.json")
    argv = capture_argv(start, protocol)
    launch(argv, run, run)
    if inputs(exe, case, part) != initial:
        raise ValueError("capture inputs changed during the run")
    accepted_solves((run / "solver.stdout").read_text(), protocol)
    finish = dict(schema=2, start_sha256=protocol, argv=argv,
                  sha256={name: digest(run / name) for name in RUN_FILES})
    write_json(run / "capture-finish.tmp", finish)
    (run / "capture-finish.tmp").rename(run / "capture-finish.json")


def read_run(run):
    start = json.loads((run / "capture-start.json").read_text())
    finish = json.loads((run / "capture-finish.json").read_text())
    protocol = digest(run / "capture-start.json")
    if (start["schema"] != 2 or finish["schema"] != 2 or finish["start_sha256"] != protocol
            or finish["argv"] != capture_argv(start, protocol)
            or Path(start["run"]) != run.resolve()
            or finish["sha256"] != {name: digest(run / name) for name in RUN_FILES}
            or (run / "run.exit").read_text().strip() != "0"):
        raise ValueError("original capture receipt or files differ")
    return start, finish


def verify_snapshot(snap, part):
    """Re-derive the accepted ordinal and match the selected bytes to their original stream."""
    rec = json.loads((snap / "capture.json").read_text())
    run = Path(rec["run"])
    start, finish = read_run(run)
    if (rec["schema"] != 2 or rec["start_sha256"] != finish["start_sha256"]
            or rec["finish_sha256"] != digest(run / "capture-finish.json")
            or rec["attempt"] != 1 or rec["job_id"] != start["job_id"]
            or rec["case"] != start["case"] or rec["partition"] != start["partition"]):
        raise ValueError("capture identity or attempt differs")
    accepted = accepted_solves((run / "solver.stdout").read_text(), finish["start_sha256"])
    step, correction = rec["step"], rec["correction"]
    if not 1 <= step <= len(accepted) or not 1 <= correction <= len(accepted[step-1][2]):
        raise ValueError("unaccepted correction")
    line, report, linear = accepted[step-1]
    ordinal = sum(len(v[2]) for v in accepted[:step-1]) + correction
    count = sum(len(v[2]) for v in accepted)
    if ((line, report, linear[correction-1]) != (rec["accepted_line"], rec["solver_line"], rec["linear_line"])
            or ordinal != rec["ordinal"] or count != rec["total_corrections"]):
        raise ValueError("selected correction and original acceptance differ")
    case = snap / Path(start["case"]).name
    expected = dict(finish["sha256"])
    expected[case.name] = digest(case)
    partition_hashes = hashes(part)
    if (expected[case.name] != start["inputs"]["case_sha256"]
            or rec["partition_sha256"] != partition_hashes
            or partition_hashes != start["inputs"]["partition_sha256"]):
        raise ValueError("actual replay case or partition differs from capture")
    for name, stream in STREAMS.items():
        spans = objects(run / stream, name == "operator.petsc")
        if len(spans) != count:
            raise ValueError("capture stream count differs")
        begin, end, rows = spans[ordinal-1]
        if (rows != rec["rows"] or rec["objects"][name] != dict(stream=stream, offset=begin, bytes=end-begin)
                or (snap / name).stat().st_size != end-begin):
            raise ValueError("capture stream offsets or dimensions differ")
        h = hashlib.sha256()
        with (run / stream).open("rb") as source:
            source.seek(begin)
            remaining = end-begin
            while remaining:
                chunk = source.read(min(remaining, 1 << 20))
                if not chunk:
                    raise ValueError("truncated original stream")
                h.update(chunk)
                remaining -= len(chunk)
        expected[name] = digest(snap / name)
        if h.hexdigest() != expected[name]:
            raise ValueError(f"selected {name} differs from raw stream ordinal {ordinal}")
    if expected != rec["sha256"]:
        raise ValueError("selected snapshot hashes differ")
    return rec, case, {**{name: expected[name] for name in STREAMS}, "case.yaml": expected[case.name]}


def replay(exe, snap, part, dest, approx, mpiexec):
    exe, snap, part = [p.resolve(strict=True) for p in (exe, snap, part)]
    dest = dest.resolve()
    # The stable staging name excludes concurrent writers for the same arm.
    # Preserve unfinished work for diagnosis; only the final rename publishes it.
    if dest.exists():
        raise FileExistsError(dest)
    stage = dest.with_name(dest.name + ".partial")
    stage.mkdir()
    caphash = digest(snap / "capture.json")
    rec, case, checked = verify_snapshot(snap, part)
    exe_hash = digest(exe)
    ranks = int(fields(rec["solver_line"])["ranks"])
    arm = stage / "arm"
    argv = [*launcher(mpiexec, ranks), str(exe), str(snap), str(case), str(part), str(arm),
            "-pc_plan_schur_approx", approx, "-ksp_type", "fgmres", "-ksp_pc_side", "right",
            "-ksp_norm_type", "unpreconditioned", "-ksp_rtol", "1e-8", "-ksp_atol", "1e-12",
            "-ksp_max_it", "100", "-log_view", ":" + str(stage / "petsc-profile.txt")]
    launch(argv, stage, stage)
    for name in ("solver.stdout", "solver.stderr", "run.exit", "petsc-profile.txt"):
        (stage / name).rename(arm / name)
    actual = {name: digest(snap / name) for name in STREAMS}
    actual["case.yaml"] = digest(case)
    if (actual != checked or hashes(part) != rec["partition_sha256"] or digest(exe) != exe_hash
            or digest(snap / "capture.json") != caphash):
        raise ValueError("replay inputs changed during the run")
    metrics = json.loads((arm / "metrics.json").read_text())
    if metrics["approx"] != approx or metrics["ranks"] != ranks or sum(metrics["probe_velocity_calls"]) != 3:
        raise ValueError("incomplete replay or unexpected pressure probe calls")
    receipt = dict(schema=2, approx=approx, job_id=os.getenv("SLURM_JOB_ID"), argv=argv,
                   step=rec["step"], attempt=rec["attempt"], ordinal=rec["ordinal"],
                   correction=rec["correction"], capture_sha256=caphash, input_sha256=actual,
                   partition_sha256=rec["partition_sha256"], exe_sha256=exe_hash,
                   output_sha256=hashes(arm))
    write_json(arm / "arm-receipt.json", receipt)
    arm.rename(dest)
    stage.rmdir()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="mode", required=True)
    cap = subs.add_parser("run")
    ext = subs.add_parser("extract")
    arm = subs.add_parser("replay")
    for sub, names in [(cap, ("exe", "case", "part", "run")), (ext, ("run", "destination")),
                       (arm, ("exe", "snap", "part", "dest"))]:
        for name in names:
            sub.add_argument(name, type=Path)
    for sub in (arm, cap):
        sub.add_argument("--mpiexec", default="mpirun")
    cap.add_argument("--ranks", type=int, default=32)
    ext.add_argument("--step", type=int, default=1)
    ext.add_argument("--correction", type=int, default=1)
    arm.add_argument("approx", choices=("diagonal", "nodal"))
    args = vars(parser.parse_args())
    {"run": capture, "extract": extract, "replay": replay}[args.pop("mode")](**args)
