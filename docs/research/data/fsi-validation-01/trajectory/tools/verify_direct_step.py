"""Audit all PETSc corrections of a sealed official pipe_3D step."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys

import numpy as np
from scipy.sparse import csr_matrix


LINEAR_FILES = ("correction-matrix.dat", "correction-rhs.dat", "correction-solution.dat")
SNES_FILES = ("snes-residual.dat", "snes-state.dat", "snes-update.dat")
STAGE_LINEAR = ("operators.petsc", "rhs-stream.petsc", "direct-stream.petsc")
STAGE_SNES = ("snes-residual.petsc", "snes-state.petsc", "snes-update.petsc")
RECEIPT_FILES = (
    "solver.stdout", "solver.stderr", "launch-command.txt",
    "official_pipe3d_comparison.yaml",
)
FIELDS = {"mesh", "pressure", "structure", "velocity"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


class NativeStream:
    def __init__(self, source):
        self.source = source
        self.digest = hashlib.sha256()

    @property
    def name(self):
        return self.source.name

    def tell(self):
        return self.source.tell()

    def read(self, size):
        data = self.source.read(size)
        self.digest.update(data)
        return data


def values(stream, dtype, count):
    length = count * np.dtype(dtype).itemsize
    require(0 <= length <= 2**31, f"{stream.name} has an invalid object size at byte {stream.tell()}")
    data = stream.read(length)
    require(len(data) == length, f"{stream.name} has an incomplete object at byte {stream.tell()}")
    return np.frombuffer(data, dtype=dtype, count=count)


def read_vector(stream, rows):
    start = stream.tell()
    require(tuple(values(stream, ">i4", 2)) == (1211214, rows),
            f"{stream.name} has an invalid Vec at byte {start}")
    vector = values(stream, ">f8", rows).astype(np.float64)
    require(np.isfinite(vector).all(), f"{stream.name} has a nonfinite Vec at byte {start}")
    return vector, [start, stream.tell()]


def read_matrix(stream, rows):
    start = stream.tell()
    kind, nrow, ncol, nnz = map(int, values(stream, ">i4", 4))
    require(kind == 1211216 and nrow == rows == ncol and nnz > 0,
            f"{stream.name} has an invalid AIJ header at byte {start}")
    lengths = values(stream, ">i4", rows)
    require(np.all(lengths >= 0) and lengths.sum() == nnz, f"Invalid row lengths at byte {start}")
    columns = values(stream, ">i4", nnz).astype(np.int32)
    entries = values(stream, ">f8", nnz).astype(np.float64)
    require(columns.min() >= 0 and columns.max() < rows and np.isfinite(entries).all(),
            f"Invalid AIJ columns or values at byte {start}")
    offsets = np.empty(rows + 1, dtype=np.int32)
    offsets[0] = 0
    np.cumsum(lengths, out=offsets[1:])
    operator = csr_matrix((entries, columns, offsets), shape=(rows, rows))
    require(operator.has_canonical_format or operator.sorted_indices().has_canonical_format,
            f"Duplicate assembled AIJ column at byte {start}")
    return operator, [start, stream.tell()]


def read_history(path, rows, count):
    with path.open("rb") as stream:
        records = [read_vector(stream, rows)[0] for _ in range(count)]
        require(not stream.read(1), f"Unexpected extra vector in {path}")
    return records


def keys(line):
    return dict(token.split("=", 1) for token in line.split() if "=" in token)


def norm(vector):
    result = float(np.sqrt(np.dot(vector, vector)))
    require(math.isfinite(result), "Nonfinite norm")
    return result


def entries(path):
    result = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        checksum, name = line.split(maxsplit=1)
        name = name.removeprefix("./")
        require(re.fullmatch(r"[0-9a-f]{64}", checksum) and name not in result,
                f"Invalid or duplicate manifest member {name}")
        result[name] = checksum
    return result


def capture_path(run, filename, archive):
    path = run / filename
    if not path.is_file() and archive is not None and filename.endswith(".petsc.gz"):
        require(Path(filename).name == filename, "Invalid archived stream name")
        return archive / filename
    return path


def output_stem(number):
    return "eonsim_pipe3d" if number == 1 else f"eonsim_pipe3d_restart{number - 1}"


def check_manifest(run, expected, manifest, required, archive=None, all_files=False):
    manifest = run / manifest
    digest = sha256(manifest)
    if expected:
        require(digest == expected, "Raw-output manifest SHA-256 differs from the pinned run")
    listed = entries(manifest)
    require(set(required) <= listed.keys(), "Required capture files are absent from the sealed manifest")
    actual = {}
    parent = run.resolve()
    for name in listed if all_files else required:
        require((run / name).resolve().is_relative_to(parent), f"Manifest file escapes sealed directory: {name}")
        file = capture_path(run, name, archive)
        actual[name] = sha256(file)
        require(listed[name] == actual[name], f"Run manifest does not authenticate {name}")
    actual[manifest.name] = digest
    return actual


def parse_log(run, number, dt, af, atol, rtol):
    lines = (run / "solver.stdout").read_text(encoding="utf-8").splitlines()
    report, = [keys(line) for line in lines if line.startswith("solver_report ")]
    step, = [keys(line) for line in lines if line.startswith("fsi_step=")]
    solves = [keys(line) for line in lines if line.startswith("linear_residual ")]
    fields = [keys(line) for line in lines if line.startswith("field_residual ")]
    full_steps = sum("Line search: Using full step" in line for line in lines)
    monitor = [match.groups() for line in lines
               if (match := re.fullmatch(r"\s*(\d+) SNES Function norm (\S+)\s*", line))]
    rows, count = int(report["dofs"]), len(solves)
    require((run / "run.exit").read_text().strip() == "0", "The solver returned a failure")
    require(not any("step_retry=" in line or line.startswith(("linear_residual_unavailable ",
                                                            "linear_iteration_limit_residual "))
                    for line in lines), "The BE first step retried or has an unavailable correction")
    require(count > 0 and count == int(step["snes_iterations"])
            == int(report["linear_started"]) == int(report["linear_completed"]), "Correction count mismatch")
    require([int(s["solve"]) for s in solves] == list(range(1, count + 1)), "Correction ordinal mismatch")
    require(sum("Linear solve converged due to CONVERGED_ITS" in line for line in lines) == count,
            "Missing or unsuccessful direct KSP return")
    reason = int(report["snes_reason"])
    require(report["ksp"] == "preonly" and report["pc"] == "lu" and reason in (2, 3)
            and int(report["domain_rejections"]) == 0, "Unexpected solver or nonlinear stopping reason")
    require([int(index) for index, _ in monitor] == list(range(count + 1)),
            "SNES monitor ordinals differ from the correction count")
    trace = [float(value) for _, value in monitor]
    endpoint = number * dt
    stage = ((number - 1) + af) * dt
    require(int(step["fsi_step"]) == number and int(step["time_order"]) == (1 if af == 1 else 2)
            and all(math.isclose(float(step[k]), target, rel_tol=0, abs_tol=8e-18)
                    for k, target in (("time", endpoint), ("accepted_dt", dt), ("evaluation_time", stage))),
            f"Unexpected fixed-step clock or stage at step {number}")
    with (run / f"{output_stem(number)}.csv").open(newline="") as stream:
        csv_step, = list(csv.DictReader(stream))
    require(int(csv_step["step"]) == number and all(float(step[k]) == float(csv_step[k])
            for k in ("time", "accepted_dt", "evaluation_time", "snes_iterations", "residual",
                      "endpoint_min_fluid_j", "endpoint_min_solid_j")), "Accepted log and CSV differ")
    require(len(fields) == len(FIELDS) and {field["name"] for field in fields} == FIELDS
            and sum(int(x["equation_rows"]) for x in fields) == rows, "Inconsistent field-record coverage")
    for field in fields:
        limit = float(field["limit"])
        # The producer separately prints each operand and the limit at 16 significant digits.
        require(math.isclose(limit, atol + rtol * float(field["initial_rms"]), rel_tol=2e-15),
                f'{field["name"]}: printed field limit differs from the configured formula')
        require(field["accepted"] == "1" and field["constraint_rows"] == "0"
                and float(field["residual_scale"]) == 1 and float(field["constraint_scale"]) == 1
                and 0 <= float(field["rms"]) <= limit
                and 0 <= float(field["constraint_max"]) <= float(field["constraint_limit"]),
                f'{field["name"]} failed its reported stopping test')
    return rows, solves, trace, step, fields, reason, full_steps


def residual_metrics(operator, rhs, update):
    residual = operator @ update - rhs
    wide = np.empty(len(rhs), dtype=np.longdouble)
    wide_update = update.astype(np.longdouble)
    scale = np.empty(len(rhs))
    abs_update = abs(update)
    for start in range(0, len(rhs), 8192):
        end = min(len(rhs), start + 8192)
        block = operator[start:end]
        wide[start:end] = block.astype(np.longdouble) @ wide_update - rhs[start:end].astype(np.longdouble)
        scale[start:end] = abs(block) @ abs_update + abs(rhs[start:end])
    require(np.isfinite(scale).all() and np.all(wide[scale == 0] == 0), "Invalid row rounding scale")
    ratio = np.divide(abs(wide), scale, out=np.zeros_like(wide), where=scale != 0)
    worst = int(np.argmax(abs(wide)))
    # Covers changes in summation order between the two FP64 sparse matvecs.
    roundoff = float((2 * np.diff(operator.indptr).max() + 4) * np.finfo(float).eps * norm(scale))
    return dict(fp64_l2=norm(residual), wide_l2=norm(wide), accumulation_allowance=roundoff,
                max_componentwise_backward_error=float(ratio.max()), top_row=worst,
                top_signed_wide_residual=float(wide[worst]))


def audit(run, manifest=None, number=1, dt=1e-4, af=1., atol=1e-12, rtol=1e-8,
          linear_limit=1e-10, archive=None, packed_sha256=None):
    archived = (run / "step-evidence.sha256").exists()
    manifest_name = "step-evidence.sha256" if archived else "raw-outputs.sha256"
    linear = tuple(f"{name}.gz" for name in STAGE_LINEAR) if archived else LINEAR_FILES
    snes = STAGE_SNES if archived else SNES_FILES
    needed = (*snes, *RECEIPT_FILES, f"{output_stem(number)}.csv")
    if not packed_sha256:
        needed += linear
    if archived:
        needed += ("run.exit", "native-streams.sha256")
    hashes = check_manifest(run, manifest, manifest_name, needed, archive=archive, all_files=archived)
    if packed_sha256:
        require(set(packed_sha256) == set(linear), "Incomplete published packed-stream checksums")
        for name, expected in packed_sha256.items():
            observed = hashes.get(name) or sha256(capture_path(run, name, archive))
            require(observed == expected, f"Packed stream changed: {name}")
            hashes[name] = observed
    rows, solves, trace, step, fields, reason, full_steps = parse_log(run, number, dt, af, atol, rtol)
    count = len(solves)
    residuals, states, updates = (read_history(run / f, rows, count + 1) for f in snes)
    nonlinear = [norm(vector) for vector in residuals]
    require(all(math.isclose(a, b, rel_tol=8e-13) for a, b in zip(nonlinear, trace))
            and math.isclose(nonlinear[-1], float(step["residual"]), rel_tol=1e-13),
            "Reconstructed SNES norms differ from the monitor or accepted log")
    require((nonlinear[-1] <= atol if reason == 2 else nonlinear[-1] <= rtol * nonlinear[0]),
            "Reconstructed residual fails the applicable SNES stopping test")
    field_norm = math.sqrt(math.fsum(int(x["equation_rows"]) * float(x["rms"])**2 for x in fields))
    require(math.isclose(nonlinear[-1], field_norm, rel_tol=1e-13), "Final field norms do not close")
    corrections = []
    a_file, b_file, x_file = (capture_path(run, f, archive) for f in linear)
    open_stream = gzip.open if archived else open
    with open_stream(a_file, "rb") as a, open_stream(b_file, "rb") as b, open_stream(x_file, "rb") as x:
        matrices, right_sides, solutions = map(NativeStream, (a, b, x))
        for i, logged in enumerate(solves):
            operator, a_span = read_matrix(matrices, rows)
            rhs, b_span = read_vector(right_sides, rows)
            update, x_span = read_vector(solutions, rows)
            require(np.array_equal(rhs, residuals[i]), f"RHS differs from SNES residual before correction {i + 1}")
            factor = 1.
            if not np.array_equal(states[i] - update, states[i + 1]):
                pivot = int(np.argmax(abs(update)))
                require(update[pivot] != 0, f"State changed despite a zero correction {i + 1}")
                factor = float((states[i][pivot] - states[i + 1][pivot]) / update[pivot])
            difference = states[i] - factor * update - states[i + 1]
            rounding = 16 * np.finfo(float).eps
            require(0 < factor <= 1 + rounding
                    and np.all(abs(difference) <= rounding * (abs(states[i]) + abs(update) + abs(states[i + 1])))
                    and (np.array_equal(update, updates[i + 1])
                         or np.all(abs(factor * update - updates[i + 1]) <= rounding * abs(update))),
                    f"Correction {i + 1} differs from the signed SNES state change")
            metrics = residual_metrics(operator, rhs, update)
            rhs_norm, reported = norm(rhs), float(logged["norm"])
            require(math.isclose(rhs_norm, float(logged["rhs_norm"]), rel_tol=2e-13)
                    and abs(metrics["fp64_l2"] - reported) <= metrics["accumulation_allowance"],
                    f"Linear true residual disagrees with stdout for correction {i + 1}")
            require(max(metrics["fp64_l2"], metrics["wide_l2"]) <= linear_limit * rhs_norm,
                    f"Correction {i + 1} exceeds the archived linear limit at row {metrics['top_row']}")
            corrections.append(dict(step=number, attempt=1, newton=i + 1, nnz=int(operator.nnz),
                                    offsets=dict(zip(linear, (a_span, b_span, x_span))),
                                    rhs_l2=rhs_norm, logged_l2=reported,
                                    line_search_factor=factor, state_linf=float(abs(difference).max()),
                                    fp64_relative=metrics["fp64_l2"] / rhs_norm if rhs_norm else 0.,
                                    wide_relative=metrics["wide_l2"] / rhs_norm if rhs_norm else 0., **metrics))
            del operator
        require(not any(stream.read(1) for stream in (matrices, right_sides, solutions)),
                "Unexpected extra correction object")
        native = {file: stream.digest.hexdigest()
                  for file, stream in zip(STAGE_LINEAR, (matrices, right_sides, solutions))}
    if archived:
        require(native == entries(run / "native-streams.sha256"),
                "Decoded PETSc stream digests differ from the native manifest")
    require(sum(math.isclose(x["line_search_factor"], 1., rel_tol=4e-15)
                for x in corrections) >= full_steps, "A full line-search record disagrees with the raw state")
    return dict(n=rows, raw_member_sha256=hashes, decoded_native_sha256=native if archived else {},
                stream_paths={name: str(capture_path(run, name, archive).resolve()) for name in linear},
                wide_mantissa_bits=int(np.finfo(np.longdouble).nmant + 1),
                newton_residual_l2=nonlinear, relative_snes_limit=rtol * nonlinear[0],
                stopping_tolerances=dict(atol=atol, rtol=rtol),
                step=step, field_log=fields, corrections=corrections, snes_reason=reason)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--manifest-sha256")
    parser.add_argument("--step", type=int, default=1)
    parser.add_argument("--alpha-f", type=float, default=1.)
    parser.add_argument("--dt", type=float, default=1e-4)
    parser.add_argument("--atol", type=float, default=1e-12)
    parser.add_argument("--rtol", type=float, default=1e-8)
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error("Run the verifier with Python optimization disabled")
    report = audit(args.run, args.manifest_sha256, number=args.step, dt=args.dt, af=args.alpha_f,
                   atol=args.atol, rtol=args.rtol)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
