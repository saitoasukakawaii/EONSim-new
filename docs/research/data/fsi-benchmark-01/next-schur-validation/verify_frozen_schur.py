#!/usr/bin/env python3
"""Independent audit of a frozen official pipe_3D Newton correction."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import sys

import numpy as np
import scipy
from scipy import sparse
from scipy.sparse.linalg import splu
import yaml


MAT = 1211216
VEC = 1211214
INT = np.dtype(">i4")
SCALAR = np.dtype(">f8")
EPS = float(np.finfo(np.float64).eps)
ROUND_OFF = 4096 * EPS
LEAVES = ("velocity", "pressure", "solid", "mesh")
PROBES = ("dense1", "dense2", "interface")
STREAMS = {
    "operator.petsc": ("operators.petsc", MAT),
    "rhs.petsc": ("rhs-stream.petsc", VEC),
    "direct.petsc": ("direct-stream.petsc", VEC),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def array(file, count, dtype):
    values = np.fromfile(file, dtype=dtype, count=count)
    require(values.size == count, f"short record in {file.name}")
    return values


def records(path, kind):
    """Return offsets of all records without loading matrix bodies."""
    offsets = []
    total = path.stat().st_size
    with path.open("rb") as file:
        while file.tell() < total:
            start = file.tell()
            klass, rows = array(file, 2, INT)
            require(klass == kind and rows > 0, f"unexpected header at {path}:{start}")
            columns = None
            if kind == MAT:
                columns, nnz = array(file, 2, INT)
                require(columns > 0 and nnz >= 0, f"invalid AIJ header at {path}:{start}")
                file.seek(4 * int(rows) + 12 * int(nnz), 1)
            else:
                file.seek(8 * int(rows), 1)
            end = file.tell()
            require(end <= total, f"truncated PETSc record at {path}:{start}")
            offsets.append((start, end - start, int(rows), columns))
    return offsets


def sha256(path, offset=0, length=None):
    digest = hashlib.sha256()
    remaining = path.stat().st_size - offset if length is None else length
    with path.open("rb") as file:
        file.seek(offset)
        while remaining:
            chunk = file.read(min(remaining, 8 * 1024 * 1024))
            require(bool(chunk), f"{path} ended while hashing")
            digest.update(chunk)
            remaining -= len(chunk)
    return digest.hexdigest()


def read_json(path):
    def unique_pairs(pairs):
        data = dict(pairs)
        require(len(data) == len(pairs), f"duplicate JSON key in {path}")
        return data

    return json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique_pairs)


def checked_path(root, relative):
    name = PurePosixPath(relative)
    require(not name.is_absolute() and ".." not in name.parts and "\\" not in relative,
            f"non-relative artifact path {relative!r}")
    path = root / name
    require(path.resolve().is_relative_to(root.resolve()), f"artifact escapes directory: {path}")
    return path


def verify_hash_map(root, expected, mandatory, *, exact=False):
    require(set(mandatory) <= expected.keys(), f"hash inventory omits mandatory files in {root}")
    if exact:
        actual = {path.relative_to(root).as_posix() for path in root.rglob("*") if path.is_file()}
        require(actual == expected.keys(), f"hash inventory and files differ in {root}")
    for name, fingerprint in expected.items():
        require(sha256(checked_path(root, name)) == fingerprint, f"SHA-256 mismatch: {root / name}")


def log_fields(line):
    pairs = [token.split("=", 1) for token in line.split() if "=" in token]
    values = dict(pairs)
    require(len(values) == len(pairs), f"duplicate field in tagged solver log: {line!r}")
    return values


def argument(argv, flag):
    require(argv.count(flag) == 1 and argv.index(flag) + 1 < len(argv),
            f"missing or repeated argument {flag}")
    return argv[argv.index(flag) + 1]


def capture_protocol(capture, raw, partition, case, steps, reports, linear, lines):
    """Verify the launch-time commitment echoed by the assembled direct SNES."""
    start_file, finish_file = raw / "capture-start.json", raw / "capture-finish.json"
    start, finish = read_json(start_file), read_json(finish_file)
    start_hash, finish_hash = sha256(start_file), sha256(finish_file)
    require(start["schema"] == finish["schema"] == 2
            and capture["start_sha256"] == start_hash == finish["start_sha256"]
            and capture["finish_sha256"] == finish_hash,
            "capture launch and finish commitments differ")
    raw_names = {"solver.stdout", "solver.stderr", "run.exit", *(v[0] for v in STREAMS.values())}
    require(finish["sha256"].keys() == raw_names and
            all(capture["sha256"][name] == finish["sha256"][name] for name in raw_names),
            "capture extraction receipt disagrees with finish hashes")
    identity = start["inputs"]
    files = {"exe": Path(start["exe"]), "case": Path(start["case"]),
             "partition": Path(start["partition"])}
    require(all(path.is_absolute() for path in files.values()) and start["ranks"] == 32
            and str(start["job_id"]).isdigit() and start["job_id"] == capture["job_id"]
            and start["run"] == capture["run"] and Path(start["run"]).resolve() == raw.resolve()
            and start["case"] == capture["case"] and start["partition"] == capture["partition"],
            "capture launch lacks valid absolute inputs or matching job identity")
    require(sha256(files["exe"]) == identity["exe_sha256"]
            and sha256(files["case"]) == identity["case_sha256"] == sha256(case),
            "captured executable or actual case fails launch SHA-256 verification")
    require(partition is not None and partition.resolve() == files["partition"].resolve()
            and identity["partition_sha256"] == capture["partition_sha256"],
            "partition is not the capture process input")
    verify_hash_map(partition, identity["partition_sha256"], {"manifest.yaml"}, exact=True)

    argv = finish["argv"]
    executable = str(files["exe"])
    require(argv.count(executable) == 1 and argv[argv.index(executable) + 1] == "-case"
            and argv[:argv.index(executable)] == start["mpi"]
            and Path(argument(argv, "-case")).resolve() == files["case"].resolve()
            and Path(argument(argv, "-partition")).resolve() == files["partition"].resolve()
            and argument(argv, "-n") == str(start["ranks"])
            and argument(argv, "--map-by") == argument(argv, "--bind-to") == "core"
            and "--report-bindings" in argv and argument(argv, "-stop_after") == "1"
            and argument(argv, "-linear_protocol_hash") == start_hash
            and argument(argv, "-linear_capture_only") == "true"
            and argument(argv, "-ksp_type") == "preonly" and argument(argv, "-pc_type") == "lu"
            and argument(argv, "-pc_factor_mat_solver_type") == "superlu_dist",
            "capture process argv conflicts with launch inputs or solver protocol")
    for name, flag in (("operators.petsc", "-ksp_view_mat"), ("rhs-stream.petsc", "-ksp_view_rhs"),
                       ("direct-stream.petsc", "-ksp_view_solution")):
        require(argument(argv, flag) == f"binary:{name}::append",
                f"capture process did not write the expected {name}")

    require(not any(re.search(r"^\s*(step_retry|fsi_step_reject)\b", line) for line in lines),
            "capture contains a rejected time-step attempt")
    require(capture["attempt"] == 1, "only the first time-step attempt is supported")
    solver, step = log_fields(reports[0]), log_fields(steps[0])
    expected = {"protocol_hash": start_hash, "step": "1", "attempt": "1", "identity_mode": "capture"}
    require(all(solver.get(key) == value for key, value in expected.items())
            and solver["ksp"] == "preonly" and solver["pc"] == "lu"
            and int(solver["ranks"]) == start["ranks"] and int(solver["dofs"]) == capture["rows"]
            and int(solver["linear_started"]) == int(solver["linear_completed"])
            == len(linear) == int(step["snes_iterations"])
            and int(solver["snes_reason"]) > 0 and int(solver["ksp_reason"]) > 0
            and int(solver["pc_rebuild_retries"]) == 0,
            "accepted step or solver report conflicts with tagged no-retry capture")
    for ordinal, line in enumerate(linear, start=1):
        solve = log_fields(line)
        require(all(solve.get(key) == value for key, value in expected.items())
                and int(solve["solve"]) == int(solve["newton"]) == ordinal
                and int(solve["pc_attempt"]) == 1 and int(solve["ksp_reason"]) > 0,
                f"linear correction {ordinal} lacks matching capture identity")
    require(capture["total_corrections"] == len(linear), "receipt correction count disagrees with log")
    return {"attempt": 1, "capture_job": start["job_id"], "capture_start_sha256": start_hash,
            "capture_finish_sha256": finish_hash, "capture_argv": argv,
            "capture_exe_sha256": identity["exe_sha256"],
            "actual_case_sha256": identity["case_sha256"]}


def arm_receipt(directory, arm, frozen, partition, source):
    file = directory / "arm-receipt.json"
    receipt = read_json(file)
    capture = read_json(frozen / "capture.json")
    identity = ("step", "attempt", "ordinal", "correction")
    require(receipt["schema"] == 2 and receipt["approx"] == arm and str(receipt["job_id"]).isdigit()
            and receipt["capture_sha256"] == source["receipt_sha256"]
            and all(receipt[key] == capture[key] for key in identity)
            and receipt["partition_sha256"] == capture["partition_sha256"],
            f"{arm} receipt does not bind the same frozen correction and partition")
    argv = receipt["argv"]
    candidates = [index for index, arg in enumerate(argv)
                  if Path(arg).name == "pipe3d_frozen_schur"]
    require(len(candidates) == 1, f"{arm} receipt does not identify the replay executable")
    idx = candidates[0]
    exe = Path(argv[idx])
    snap, case, parts, staging = map(Path, argv[idx + 1:idx + 5])
    ranks = int(argument(argv, "-n"))
    require(all(path.is_absolute() for path in (exe, snap, case, parts, staging))
            and snap.resolve() == frozen.resolve() and parts.resolve() == partition.resolve()
            and case.resolve() == (frozen / Path(capture["case"]).name).resolve()
            and staging.resolve() == directory.with_name(directory.name + ".partial").resolve() / "arm"
            and not staging.parent.exists() and ranks == source["capture_ranks"]
            and argument(argv, "--map-by") == argument(argv, "--bind-to") == "core"
            and "--report-bindings" in argv and argument(argv, "-pc_plan_schur_approx") == arm,
            f"{arm} receipt has inconsistent effective paths or an unpublished staging directory")
    expected = {key: source["hashes"][key] for key in STREAMS}
    expected["case.yaml"] = source["actual_case_sha256"]
    require(receipt["input_sha256"] == expected and sha256(exe) == receipt["exe_sha256"]
            and sha256(case) == expected["case.yaml"],
            f"{arm} replay process inputs fail fingerprint verification")
    mandatory = {"tree.txt", "metrics.json", "solver.stdout", "solver.stderr", "run.exit",
                 "pressure-P.petsc", "outer-x.petsc", "petsc-profile.txt"}
    mandatory.update(f"{name}-{field}.petsc" for name in PROBES for field in ("x", "z", "Sx", "Px"))
    mandatory.update(f"{kind}-{rank}.csv" for rank in range(ranks)
                     for kind in ("rows", "slots"))
    outputs = receipt["output_sha256"]
    verify_hash_map(directory, outputs, mandatory)
    published_files = {path.relative_to(directory).as_posix() for path in directory.rglob("*")
                       if path.is_file()} - {file.name}
    require(published_files == outputs.keys(), f"{arm} output directories contain unreceipted files")
    require((directory / "run.exit").read_text().strip() == "0",
            f"{arm} MPI process exited unsuccessfully")
    return {"job": receipt["job_id"], "sha256": sha256(file), "argv": argv,
            "exe_sha256": receipt["exe_sha256"], "output_file_count": len(outputs), "ranks": ranks}


def read_mat(path):
    require(len(records(path, MAT)) == 1, f"need one AIJ record in {path}")
    with path.open("rb") as file:
        _, rows, cols, nnz = array(file, 4, INT)
        lengths = array(file, rows, INT)
        require(np.all(lengths >= 0), f"negative row length in {path}")
        starts = np.empty(rows + 1, dtype=np.int64)
        starts[0] = 0
        np.cumsum(lengths, dtype=np.int64, out=starts[1:])
        require(starts[-1] == nnz, f"AIJ row lengths do not sum to nnz in {path}")
        columns = array(file, nnz, INT).astype(np.int32)
        require(np.all((0 <= columns) & (columns < cols)), f"bad columns in {path}")
        data = array(file, nnz, SCALAR).astype(np.float64)
        require(np.isfinite(data).all(), f"nonfinite entries in {path}")
    result = sparse.csr_matrix((data, columns, starts), shape=(rows, cols))
    result.sort_indices()
    require(result.has_canonical_format, f"duplicate AIJ entries in {path}")
    result.eliminate_zeros()
    return result, int(nnz)


def read_vec(path, size):
    offsets = records(path, VEC)
    require(len(offsets) == 1 and offsets[0][2] == size,
            f"need one Vec of length {size} in {path}")
    with path.open("rb") as file:
        file.seek(8)
        values = array(file, size, SCALAR).astype(np.float64)
    require(np.isfinite(values).all(), f"nonfinite entries in {path}")
    return values


def capture_evidence(frozen, raw, partition, selected_size, diagnostic):
    capture_file = frozen / "capture.json"
    capture = read_json(capture_file)
    require(capture["schema"] == 2 or (diagnostic and capture["schema"] == 1),
            "acceptance requires signed capture schema 2; use --diagnostic for the legacy replay")
    ordinal = capture["ordinal"]
    correction = capture["correction"]
    require(capture["step"] == 1 and 1 <= correction == ordinal,
            "expected one cold-start step with no earlier correction streams")
    log_file = raw / "solver.stdout"
    lines = log_file.read_text(encoding="utf-8").splitlines()
    steps = [line for line in lines if re.match(r"^fsi_step=\d+\b", line)]
    reports = [line for line in lines if line.startswith("solver_report ")]
    linear = [line for line in lines if line.startswith("linear_residual solve=")]
    require(len(steps) == len(reports) == 1 and steps[0].startswith("fsi_step=1 ")
            and capture["accepted_line"] == steps[0] and capture["solver_line"] == reports[0],
            "receipt does not match a single accepted first step in solver.stdout")
    require(1 <= ordinal <= len(linear) and capture["linear_line"] == linear[ordinal - 1]
            and linear[ordinal - 1].startswith(f"linear_residual solve={correction} "),
            "linear diagnostic does not identify the selected correction")
    require(lines.index(capture["linear_line"]) < lines.index(reports[0]) < lines.index(steps[0]),
            "linear solve, report and step acceptance are out of order")
    require(not any(re.search(r"^\s*(step_retry|fsi_step_reject)\b", line) for line in lines),
            "unexpected rejected attempt in the one-step capture")
    require((raw / "run.exit").read_text().strip() == "0", "capture exit was not zero")
    case_name = next(name for name in capture["sha256"] if name.endswith(".yaml"))
    checked_hashes = {}
    for name, expected in capture["sha256"].items():
        base = Path(name).name
        path = (frozen if base in STREAMS or base == Path(case_name).name else raw) / base
        if capture["schema"] == 1 and not path.is_file() and base == Path(case_name).name:
            path = raw / base
        actual = sha256(path)
        require(actual == expected, f"capture SHA-256 mismatch for {path}")
        checked_hashes[base] = actual
    needed = {*STREAMS, *(item[0] for item in STREAMS.values()), log_file.name,
              "run.exit", Path(case_name).name}
    require(needed <= checked_hashes.keys(), "receipt omits required artifact hashes")

    record_summary = {}
    for name, (stream_name, kind) in STREAMS.items():
        path = raw / stream_name
        index = records(path, kind)
        require(len(index) == len(linear), f"wrong number of records in {path}")
        offset, length, rows, cols = index[ordinal - 1]
        require(rows == selected_size and (cols is None or cols == selected_size),
                f"selected system size mismatch in {path}")
        require(sha256(path, offset, length) == checked_hashes[name],
                f"{name} is not byte-identical to correction {ordinal} in {path}")
        if capture["schema"] == 2:
            require(capture["objects"][name] == {"stream": stream_name, "offset": offset, "bytes": length},
                    f"receipt locator disagrees with the independent scan of {path}")
        record_summary[name] = {"count": len(index), "ordinal": ordinal,
                                "offset": offset, "bytes": length}

    partition_hashes = capture["partition_sha256"]
    require(bool(partition_hashes), "receipt omits partition hashes")
    if partition is not None and capture["schema"] == 1:
        verify_hash_map(partition, partition_hashes, set())
    case = frozen / Path(case_name).name
    if capture["schema"] == 1 and not case.is_file():
        case = raw / Path(case_name).name
    protocol = {}
    if capture["schema"] == 2:
        require(capture["rows"] == selected_size, "manifest dimension disagrees with frozen matrix")
        protocol = capture_protocol(capture, raw, partition, case, steps, reports, linear, lines)
        protocol["capture_ranks"] = int(log_fields(reports[0])["ranks"])
    return {
        **protocol,
        "receipt": str(capture_file), "receipt_sha256": sha256(capture_file),
        "step": capture["step"], "correction": correction, "records": record_summary,
        "hashes": checked_hashes, "partition_hash_count": len(partition_hashes),
        "partition_hashes_checked": partition is not None,
        "captured_linear_line": capture["linear_line"],
    }, case


@dataclass(frozen=True)
class Row:
    root: int
    block: str
    subrow: int
    entity: int
    domain: int
    quantity: int
    kind: int
    component: int
    mode: int
    space: int
    interface: int
    rank: int


def ranked_csv(directory, prefix):
    paths = sorted(directory.glob(f"{prefix}-*.csv"))
    if not paths:
        raise FileNotFoundError(f"{directory}/{prefix}-<rank>.csv")
    ranks = []
    for path in paths:
        rank = int(path.stem.rsplit("-", 1)[1])
        require(rank >= 0 and rank not in ranks, f"duplicate or invalid owner rank in {path}")
        ranks.append(rank)
        with path.open(newline="", encoding="utf-8") as file:
            yield rank, csv.DictReader(file)
    require(sorted(ranks) == list(range(len(ranks))), f"incomplete owner ranks in {directory}")


def read_rows(directory, size):
    leaves = {block: [] for block in LEAVES}
    for rank, entries in ranked_csv(directory, "rows"):
        for ident in entries:
            row = Row(rank=rank, **{key: value if key == "block" else int(value)
                                   for key, value in ident.items()})
            require(row.block in leaves and row.interface in (0, 1), f"bad row {row}")
            leaves[row.block].append(row)
    all_rows = sorted(row.root for leaf in leaves.values() for row in leaf)
    require(all_rows == list(range(size)), "leaves must partition every root row exactly once")
    for name, rows in leaves.items():
        rows.sort(key=lambda row: row.subrow)
        require(rows and all(row.subrow == index for index, row in enumerate(rows)),
                f"{name} subrows are not a complete compact ordering")
        require([row.rank for row in rows] == sorted(row.rank for row in rows),
                f"{name} subrows disagree with file owner ordering")
    return leaves


def slot_rules(path):
    parameters = yaml.safe_load(path.read_text(encoding="utf-8"))["fsi"]
    domains = parameters["domains"]
    require(parameters["body"] == "elastic", "expected elastic wall")
    return domains


def check_slots(directory, leaves, domains):
    by_entity = defaultdict(dict)
    # The reduced layout only allocates rows for representative slots.
    for block, offset, domain, quantity in (
        ("velocity", 0, 0, 0), ("pressure", 3, 0, 1),
        ("mesh", 4, 2, 2), ("solid", 7, 1, 0),
    ):
        for row in leaves[block]:
            slot = offset + row.component
            require((row.domain, row.quantity, row.kind, row.mode, row.space)
                    == (domain, quantity, 0, 0, 1)
                    and 0 <= row.component < (1 if block == "pressure" else 3)
                    and slot not in by_entity[row.entity], f"inconsistent representative {row}")
            by_entity[row.entity][slot] = row

    counts = Counter()
    visited = set()
    covered = set()
    slots = defaultdict(dict)
    for rank, entries in ranked_csv(directory, "slots"):
        for record in entries:
            entity = int(record["entity"])
            slot = int(record["slot"])
            require(slot not in slots[entity], f"duplicate slot {slot} at entity {entity}")
            tags = frozenset(int(tag) for tag in record["tags"].split("|") if tag)
            fluid, solid, interface = (int(record[key]) for key in ("fluid", "solid", "interface"))
            require(fluid in (0, 1) and solid in (0, 1) and (fluid or solid)
                    and interface == (fluid and solid), f"bad domain flags for entity {entity}")
            slots[entity][slot] = (int(record["root"]), rank, fluid, solid, interface, tags)

    for entity, observed in slots.items():
        require(set(observed) == set(range(10)), f"incomplete slots for entity {entity}")
        _, rank, fluid, solid, interface, tags = observed[0]
        require(all(record[1:] == observed[0][1:] for record in observed.values()),
                f"inconsistent tags or owner for entity {entity}")
        visited.add(entity)
        counts["interface_nodes"] += interface
        inactive = {slot for slot in range(10) if (slot < 7 and not fluid)
                    or (slot >= 7 and not solid)}
        fixed = set()
        for label, offset, active, interface_tag in (
            ("fluid_constraints", 0, fluid, domains["fluid_interface"]),
            ("mesh_constraints", 4,
             fluid and not (interface and domains.get("mesh_interface_overrides_constraints", False)),
             domains["fluid_interface"]),
            ("solid_constraints", 7, solid, domains["solid_interface"]),
        ):
            if active:
                for boundary in domains.get(label, []):
                    if boundary["tag"] in tags or (interface and boundary["tag"] == interface_tag):
                        fixed.update(offset + c for c in boundary["components"])
        aliases = {c + offset: c + 7 for offset in (0, 4) for c in range(3)} if interface else {}
        for slot, record in observed.items():
            master = aliases.get(slot, slot)
            root = record[0]
            if slot in inactive:
                counts["inactive_slots"] += 1
            elif master in fixed:
                counts["essential_slots"] += 1
                if slot != master:
                    counts["essential_interface_alias_slots"] += 1
            else:
                require(slot not in fixed, f"free interface master conflicts with essential slave {entity}:{slot}")
                representative = by_entity.get(entity, {}).get(master)
                require(representative is not None and representative.interface == interface
                        and representative.rank == rank and representative.root == root,
                        f"wrong representative at entity {entity}, slot {slot}, root {root}")
                covered.add(root)
                counts["free_interface_alias_slots" if slot != master else "free_representative_slots"] += 1
                continue
            require(root == -1 and slot not in by_entity.get(entity, {}),
                    f"inactive or fixed slot has a row at entity {entity}, slot {slot}")
    require(set(by_entity) <= visited and len(covered) == sum(map(len, leaves.values())),
            "slot files omit free representatives")
    return dict(counts, nodes=len(visited), slots=10 * len(visited))


def norm(x):
    return float(np.linalg.norm(x))


def ratio(value, scale):
    return value / scale if scale else (0.0 if value == 0 else None)


def difference(actual, expected, work_scale):
    error = actual - expected
    magnitude = norm(error)
    relative = ratio(magnitude, norm(expected))
    scaled = ratio(magnitude, work_scale)
    return {
        "l2": magnitude, "max_abs": float(np.max(np.abs(error))),
        "relative_l2": relative, "scaled_l2": scaled,
        "roundoff_scale": work_scale,
        "roundoff_pass": scaled is not None and scaled <= ROUND_OFF,
    }


def residual(matrix, x, rhs):
    error = matrix @ x - rhs
    denominator = abs(matrix) @ np.abs(x) + np.abs(rhs)
    backward = np.divide(np.abs(error), denominator, out=np.zeros_like(error),
                         where=denominator != 0)
    require(np.all(error[denominator == 0] == 0), "nonzero residual on zero-scale row")
    return {
        "l2": norm(error), "rhs_l2": norm(rhs),
        "relative_l2": ratio(norm(error), norm(rhs)),
        "max_rowwise_backward_error": float(np.max(backward)),
    }, error


def nodal_inverse(a, velocity_rows):
    groups = defaultdict(list)
    for row in velocity_rows:
        key = (row.domain, row.entity, row.quantity, row.kind, row.mode, row.space)
        groups[key].append(row)
    by_size = defaultdict(list)
    for group in groups.values():
        require(1 <= len(group) <= 3 and len({row.component for row in group}) == len(group)
                and len({row.rank for row in group}) == 1, f"invalid node block {group}")
        by_size[len(group)].append([row.subrow for row in group])
    rr, cc, vv = [], [], []
    worst_condition = 0.0
    worst_inverse_defect = 0.0
    for size, groups_of_size in by_size.items():
        indices = np.array(groups_of_size, dtype=np.int32)
        rows = np.repeat(indices, size, axis=1).ravel()
        cols = np.tile(indices, (1, size)).ravel()
        blocks = np.asarray(a[rows, cols]).reshape(-1, size, size)
        inverses = np.linalg.inv(blocks)
        cond = np.linalg.norm(blocks, ord=np.inf, axis=(1, 2)) * np.linalg.norm(
            inverses, ord=np.inf, axis=(1, 2))
        worst_condition = max(worst_condition, float(max(cond)))
        worst_inverse_defect = max(worst_inverse_defect,
                                  float(np.max(np.abs(blocks @ inverses - np.eye(size)))))
        rr.append(rows)
        cc.append(cols)
        vv.append(inverses.ravel())
    inverse = sparse.coo_matrix((np.concatenate(vv), (np.concatenate(rr), np.concatenate(cc))),
                                shape=a.shape).tocsr()
    return inverse, {"node_groups_by_size": {n: len(group) for n, group in by_size.items()},
                     "max_condition_inf": worst_condition,
                     "max_inverse_product_defect": worst_inverse_defect}


def pressure_checks(directory, arm, a, b, c, d, leaves, direct_solve, direct_rtol):
    velocity, pressure = leaves["velocity"], leaves["pressure"]
    size = len(pressure)
    interface = np.array([row.interface for row in pressure], dtype=bool)
    if arm == "nodal":
        h, inverse_details = nodal_inverse(a, velocity)
    else:
        diagonal = a.diagonal()
        require(np.all(diagonal != 0), "zero in frozen A diagonal")
        h, inverse_details = sparse.diags(1.0 / diagonal).tocsr(), {}

    chb = c @ (h @ b)
    predicted_p = d - chb
    stored_p, stored_nnz = read_mat(directory / "pressure-P.petsc")
    require(stored_p.shape == d.shape, "pressure P does not have pressure IS dimensions")
    p_delta = stored_p - predicted_p
    p_scale = norm(d.data) + norm(chb.data)
    matrix_error = difference(p_delta.data if p_delta.nnz else np.zeros(1),
                              np.zeros(max(1, p_delta.nnz)), p_scale)
    matrix_error["relative_frobenius"] = ratio(matrix_error["l2"], norm(predicted_p.data))
    del matrix_error["relative_l2"]
    probes = {}
    previous = []
    for name in PROBES:
        x = read_vec(directory / f"{name}-x.petsc", size)
        require(norm(x) != 0 and all(not np.array_equal(x, v) for v in previous),
                f"empty or repeated probe {name}")
        previous.append(x)
        if name == "interface":
            require(np.any(interface) and np.count_nonzero(x[~interface]) == 0,
                    "interface probe has support off the pressure interface")
        g = b @ x
        z_exact = direct_solve(name, g)
        z_configured = read_vec(directory / f"{name}-z.petsc", len(velocity))
        s_observed = read_vec(directory / f"{name}-Sx.petsc", size)
        p_observed = read_vec(directory / f"{name}-Px.petsc", size)
        dx = d @ x
        cz_exact = c @ z_exact
        cz_configured = c @ z_configured
        chg = c @ (h @ g)
        s_exact = dx - cz_exact
        s_configured = dx - cz_configured
        px = dx - chg
        direct_stats, _ = residual(a, z_exact, g)
        configured_stats, _ = residual(a, z_configured, g)
        direct_stats["pass"] = (
            direct_stats["relative_l2"] is not None
            and direct_stats["relative_l2"] <= direct_rtol
            and direct_stats["max_rowwise_backward_error"] <= ROUND_OFF
        )
        probes[name] = {
            "input_sha256": sha256(directory / f"{name}-x.petsc"),
            "nonzero_pressure_rows": int(np.count_nonzero(x)),
            "nonzero_interface_pressure_rows": int(np.count_nonzero(x[interface])),
            "norms": dict(x=norm(x), bx=norm(g), dx=norm(dx), reference_sx=norm(s_exact)),
            "direct_a_true_residual": direct_stats, "configured_a_true_residual": configured_stats,
            "configured_z_error": difference(z_configured, z_exact, norm(z_exact)),
            "observed_sx_vs_configured_formula": difference(
                s_observed, s_configured, norm(dx) + norm(cz_configured)),
            "observed_sx_vs_direct_reference": difference(
                s_observed, s_exact, norm(dx) + norm(cz_exact)),
            "implicit_difference_vs_propagated_velocity_error": difference(
                s_observed - s_exact, c @ (z_exact - z_configured),
                norm(dx) + norm(cz_exact) + norm(cz_configured)),
            "observed_px_vs_approx_formula": difference(p_observed, px, norm(dx) + norm(chg)),
            "observed_px_vs_stored_p_action": difference(
                p_observed, stored_p @ x, norm(dx) + norm(chg)),
            "observed_px_vs_direct_reference": difference(
                p_observed, s_exact, norm(dx) + norm(cz_exact)),
        }
    return {"inverse": inverse_details, "stored_p_nnz": stored_nnz,
            "stored_p_numerical_nnz": stored_p.nnz, "stored_p_matrix_error": matrix_error,
            "probes": probes}


def roots(rows):
    return np.array([row.root for row in rows], dtype=np.int32)


def outer_checks(directory, arm, j, rhs, direct, leaves, metrics, tree):
    x = read_vec(directory / "outer-x.petsc", len(rhs))
    stats, defect = residual(j, x, rhs)
    result = {"true_residual": stats, "x_vs_direct": difference(x, direct, norm(direct)),
              "leaf_residuals": {block: {"l2": norm(defect[roots(rows)]),
                                         "rhs_l2": norm(rhs[roots(rows)])}
                                 for block, rows in leaves.items()}}
    if tree is not None:
        options_and_view = tree.read_text(encoding="utf-8")
        result["tree_ksp_types"] = re.findall(
            r"KSP Object[^\n]*\n\s+type:\s*(\S+)", options_and_view)
        result["tree_pressure_mentions"] = [
            line.strip() for line in options_and_view.splitlines()
            if re.search(r"schur|pressure", line, flags=re.IGNORECASE)
        ]
    if metrics is None:
        return result
    require(metrics["approx"] == arm and metrics["ranks"] > 0,
            f"wrong recipe arm or MPI size in {directory}/metrics.json")
    reason = metrics["reason"]
    iterations = metrics["iterations"]
    require(isinstance(reason, int) and reason != 0 and 0 <= iterations <= metrics["max_it"],
            f"invalid reason or iteration count in {directory}/metrics.json")
    tolerance = max(metrics["atol"], metrics["rtol"] * stats["rhs_l2"])
    arithmetic_scale = norm(abs(j) @ np.abs(x)) + stats["rhs_l2"]
    handles = metrics["velocity_handle_ids"]
    counts = {}
    for phase in ("outer", "probe"):
        calls = metrics[f"{phase}_velocity_calls"]
        require(len(handles) == len(calls) == 3 and all(isinstance(n, int) and n >= 0 for n in calls),
                f"invalid velocity call count in {phase} phase")
        require(all(n == 0 for index, n in enumerate(calls) if handles[index] in handles[:index]),
                f"duplicated aliased velocity handle counts in {phase} phase")
        counts[phase] = sum(calls)
    require(all(np.isfinite(metrics[key]) and metrics[key] >= 0
                for key in ("setup_seconds", "outer_seconds", "outer_pc_apply_seconds",
                            "outer_pc_apply_calls", "rtol", "atol", "rhs_norm", "true_norm")),
            f"invalid time, count or norm in {directory}/metrics.json")
    close = abs(stats["l2"] - metrics["true_norm"]) <= ROUND_OFF * arithmetic_scale
    same_rhs = abs(stats["rhs_l2"] - metrics["rhs_norm"]) <= ROUND_OFF * stats["rhs_l2"]
    result.update(
        metrics_true_norm_matches=close, metrics_rhs_norm_matches=same_rhs,
        petsc_reason=reason, outer_iterations=iterations, true_residual_target=tolerance,
        passes_reported_outer_target=reason > 0 and stats["l2"] <= tolerance,
        velocity_solves=counts, outer_pc_setup_seconds=metrics["setup_seconds"],
        outer_pc_apply_seconds=metrics["outer_pc_apply_seconds"],
        outer_pc_apply_calls=metrics["outer_pc_apply_calls"], outer_wall_seconds=metrics["outer_seconds"],
    )
    return result


def audit(args, report):
    j, file_nnz = read_mat(args.frozen / "operator.petsc")
    size, columns = j.shape
    require(size == columns, "frozen system must be square")
    rhs = read_vec(args.frozen / "rhs.petsc", size)
    direct = read_vec(args.frozen / "direct.petsc", size)
    report["system"] = {"rows": size, "file_nnz": file_nnz, "numerical_nnz": j.nnz}
    report["direct_full_true_residual"], _ = residual(j, direct, rhs)
    captured_norm = None
    if args.raw:
        source, case = capture_evidence(args.frozen, args.raw, args.partition, size, args.diagnostic)
        report["provenance"] = source
        captured_norm = float(re.search(r"\bnorm=(\S+)", source["captured_linear_line"])[1])
        report["direct_full_true_residual"]["logged_l2"] = captured_norm
        if not source["partition_hashes_checked"]:
            report["incomplete"].append("raw partition files to verify capture hashes")
    else:
        require(args.diagnostic, "acceptance requires --raw with the original capture")
        case = args.case
        report["incomplete"].append("original streams/log and capture receipt")

    singletons = np.flatnonzero(np.diff(j.indptr) == 1)
    offsets = j.indptr[singletons]
    identity = singletons[(j.indices[offsets] == singletons) & (j.data[offsets] == 1.0)]
    report["system"]["exact_unit_identity_rows"] = int(len(identity))
    leaves = {arm: read_rows(getattr(args, arm), size) for arm in ("diagonal", "nodal")}
    require(leaves["diagonal"] == leaves["nodal"], "physics row order or semantics differ between arms")
    common = leaves["diagonal"]
    report["system"]["leaves"] = {
        block: {"rows": len(rows), "interface_rows": sum(row.interface for row in rows),
                "identity_rows": int(np.intersect1d(identity, roots(rows)).size)}
        for block, rows in common.items()
    }
    for arm in leaves:
        directory = getattr(args, arm)
        variant = report["arms"].setdefault(arm, {})
        if not args.diagnostic:
            variant["receipt"] = arm_receipt(directory, arm, args.frozen, args.partition, source)
        if case is not None and any(directory.glob("slots-*.csv")):
            variant["constraints"] = check_slots(directory, common, slot_rules(case))
        else:
            report["incomplete"].append(f"{arm}: slots CSV or exact YAML")
        for file in ("tree.txt", "metrics.json"):
            path = directory / file
            if path.is_file():
                variant[file] = {"path": str(path), "sha256": sha256(path)}
                if path.suffix == ".json":
                    variant["runtime"] = read_json(path)
            else:
                report["incomplete"].append(f"{arm}: {file}")
        try:
            tree = directory / "tree.txt"
            outer = outer_checks(directory, arm, j, rhs, direct, common, variant.get("runtime"),
                                 tree if tree.is_file() else None)
            variant["outer"] = outer
            if "runtime" in variant and not (
                outer["metrics_true_norm_matches"] and outer["metrics_rhs_norm_matches"]
            ):
                report["failed"].append(f"{arm}: independently computed outer norms versus metrics")
        except FileNotFoundError as error:
            report["incomplete"].append(str(error))
    if all("constraints" in entry for entry in report["arms"].values()):
        require(report["arms"]["diagonal"]["constraints"] == report["arms"]["nodal"]["constraints"],
                "constraint inventory differs between arms")
    if not args.diagnostic:
        require(report["arms"]["diagonal"]["receipt"]["exe_sha256"]
                == report["arms"]["nodal"]["receipt"]["exe_sha256"],
                "paired replay arms were run with different executable bytes")

    u, p = roots(common["velocity"]), roots(common["pressure"])
    uv = j[u, :]
    pp = j[p, :]
    a, b, c, d = uv[:, u], uv[:, p], pp[:, u], pp[:, p]
    del uv, pp
    report["velocity_pressure_blocks"] = {
        name: {"shape": list(block.shape), "numerical_nnz": block.nnz}
        for name, block in zip(("A", "B", "C", "D"), (a, b, c, d))
    }
    lu = splu(a.tocsc(), permc_spec="COLAMD")
    report["independent_direct_solver"] = {
        "method": "SciPy SuperLU sparse LU", "permutation": "COLAMD",
        "lu_nnz": lu.nnz, "acceptance_relative_l2": args.direct_rtol,
    }
    inputs = {}

    def direct_solve(name, g):
        if name not in inputs:
            inputs[name] = (g, lu.solve(g))
        elif not np.array_equal(g, inputs[name][0]):
            return lu.solve(g)
        return inputs[name][1]

    for arm in leaves:
        try:
            result = pressure_checks(getattr(args, arm), arm, a, b, c, d, common,
                                     direct_solve, args.direct_rtol)
        except FileNotFoundError as error:
            report["incomplete"].append(str(error))
            continue
        report["arms"][arm]["pressure"] = result
        if not result["stored_p_matrix_error"]["roundoff_pass"]:
            report["failed"].append(f"{arm}: full stored P versus reconstructed matrix")
        for name, probe in result["probes"].items():
            for check in ("observed_sx_vs_configured_formula",
                          "implicit_difference_vs_propagated_velocity_error",
                          "observed_px_vs_approx_formula", "observed_px_vs_stored_p_action"):
                if not probe[check]["roundoff_pass"]:
                    report["failed"].append(f"{arm}/{name}: {check}")
            if not probe["direct_a_true_residual"]["pass"]:
                report["failed"].append(f"{arm}/{name}: A direct reference true residual")

    if captured_norm is not None:
        observed = report["direct_full_true_residual"]
        if observed["relative_l2"] is None or observed["relative_l2"] > args.direct_rtol:
            report["failed"].append("full-system direct solution has excessive independent residual")
    if all("pressure" in entry for entry in report["arms"].values()):
        diagonal = report["arms"]["diagonal"]["pressure"]["probes"]
        nodal = report["arms"]["nodal"]["pressure"]["probes"]
        require(all(diagonal[name]["input_sha256"] == nodal[name]["input_sha256"] for name in PROBES),
                "pressure probes differ across the diagonal and nodal arms")
        report["approximation_comparison"] = {
            name: {arm: {
                "px_error_relative_to_exact_sx": actual[name]["observed_px_vs_direct_reference"]["relative_l2"],
                "sx_error_relative_to_exact_sx": actual[name]["observed_sx_vs_direct_reference"]["relative_l2"],
            } for arm, actual in (("diagonal", diagonal), ("nodal", nodal))}
            for name in PROBES
        }
    if all("runtime" in entry for entry in report["arms"].values()):
        diagonal = report["arms"]["diagonal"]["runtime"]
        nodal = report["arms"]["nodal"]["runtime"]
        same = all(diagonal[key] == nodal[key] for key in ("rtol", "atol", "max_it", "ranks"))
        report["outer_comparison_same_limits_and_ranks"] = same
        if not same:
            report["incomplete"].append("paired outer runs at the same iteration limits and MPI size")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("frozen", "diagonal", "nodal", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    for name in ("raw", "partition", "case"):
        parser.add_argument(f"--{name}", type=Path)
    parser.add_argument("--diagnostic", action="store_true",
                        help="allow legacy input, without eligibility for identity acceptance")
    parser.add_argument("--direct-rtol", type=float, default=1e-9)
    args = parser.parse_args()
    require(np.isfinite(args.direct_rtol) and 0 < args.direct_rtol < 1, "invalid direct residual limit")
    report = {"schema": 2, "roundoff_multiplier_eps": 4096, "diagnostic_only": args.diagnostic,
              "verifier_sha256": sha256(Path(__file__)), "python": sys.version.split()[0],
              "numpy": np.__version__, "scipy": scipy.__version__,
              "failed": [], "incomplete": [], "arms": {}}
    try:
        audit(args, report)
    except FileNotFoundError as error:
        report["incomplete"].append(str(error))
    except (ValueError, KeyError, IndexError, AttributeError, RuntimeError, TypeError,
            np.linalg.LinAlgError) as error:
        report["failed"].append(f"{type(error).__name__}: {error}")
    report["status"] = ("failed" if report["failed"] else
                        "incomplete" if report["incomplete"] else
                        "diagnostic" if args.diagnostic else "passed")
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"{report['status']}: {args.output}")
    return {"passed": 0, "diagnostic": 0, "failed": 1, "incomplete": 2}[report["status"]]


if __name__ == "__main__":
    sys.exit(main())
