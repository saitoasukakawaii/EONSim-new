"""Recompute the FSI-SCALABLE-09 gate measurements from archived FP64 objects."""
import json
import re
import sys
from pathlib import Path

import numpy as np

root = Path.home() / "fsi09-pr89-20261201-WSIDOkfv"
repo = Path.home() / "workspace/fsi-scalable-08-runs/analysis-d5fdcb6"
data = repo / "docs/research/data"
sys.path[:0] = [str(data / name) for name in ("fsi-scalable-04", "fsi-scalable-07")]
from refine_system import FIELDS, matrix, read_layout, sha, vector
from physical_fields import objects

output = Path(sys.argv[1])
limits = {"B416": (32, "B416-690"), "C409": (64, "C409-693")}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text())


def pinned(folder, capture, name):
    path = folder / name
    need(sha(path) == capture["outputs"].get(name), f"Capture artifact changed: {path}")
    return path


def norms(incident, delta, principal):
    residual = incident - principal @ delta
    norm_rhs = float(np.linalg.norm(incident))
    value = float(np.linalg.norm(residual))
    need(np.isfinite(value) and np.isfinite(norm_rhs) and norm_rhs > 0, "Nonfinite or empty structure")
    return dict(rhs_norm=norm_rhs, residual_norm=value, relative_residual=value / norm_rhs,
                meets_1e_3=value <= 1e-3 * norm_rhs)


def read_first(folder, cap, a, layout):
    fields, owners, _ = layout
    bulk = np.flatnonzero(fields != FIELDS.index("RCR"))
    prefix = "rcr_bulk_mg-app1-level0-"
    stage = lambda name: pinned(folder, cap, prefix + name)
    tables = [
        np.loadtxt(stage(f"rank{rank}.tsv"), dtype=np.int64, skiprows=1, usecols=(0, 1, 2, 10), ndmin=2)
        for rank in range(cap["ranks"])
    ]
    for rank, table in enumerate(tables):
        need(np.all(table[:, 1] == rank), "Rank table includes a nonowned row")
    row, rank, active, field = np.concatenate(tables).T
    need(np.array_equal(row, np.arange(len(bulk))) and np.array_equal(rank, owners[bulk]),
         "Fine indices or owner order differs from the original layout")
    need(np.array_equal(field == 2, fields[bulk] == FIELDS.index("structure")),
         "Structure field differs from original layout")
    abulk = a[bulk, :][:, bulk]
    original_constraints = (np.diff(abulk.indptr) == 1) & (abulk.diagonal() == 1.)
    need(np.array_equal(active, ~original_constraints), "Captured active set differs from the original matrix")
    b, _, left, right = objects(stage("initial.bin"), "AAVVVV")
    before, _ = objects(stage("postsmooth.bin"), "VV")
    after, _ = objects(stage("solid_block_return.bin"), "VV")
    need(np.all(left > 0) and np.all(right > 0), "Invalid row or column scales")
    selected = (~original_constraints) & (field == 2)
    rows = bulk[selected]
    x_before = np.zeros(a.shape[1], dtype=np.float64)
    x_before[bulk] = right * np.where(original_constraints, b, before)
    incident = b[selected] / left[selected] - a[rows, :] @ x_before
    delta = right[selected] * (after[selected] - before[selected])
    principal = a[rows, :][:, rows]
    return dict(rows=len(rows), nonzeros=principal.nnz, **norms(incident, delta, principal)), incident


def read_failure(folder, cap, name, a, layout):
    path = pinned(folder, cap, name)
    with path.open("rb") as stream:
        magic, size = np.fromfile(stream, dtype=">i4", count=2)
        need(magic == 1211218 and 0 < size <= a.shape[0], "Invalid archived structure index set")
        principal_index = np.fromfile(stream, dtype=">i4", count=size)
        arrays = []
        for _ in range(4):
            magic, extent = np.fromfile(stream, dtype=">i4", count=2)
            need(magic == 1211214 and extent == size, "Invalid archived structure vector header")
            arrays.append(np.fromfile(stream, dtype=">f8", count=size))
        need(not stream.read(1) and all(len(v) == size for v in arrays), "Invalid archive extent")
    fields, _, _ = layout
    bulk = np.flatnonzero(fields != FIELDS.index("RCR"))
    need(principal_index[0] >= 0 and principal_index[-1] < len(bulk) and np.all(np.diff(principal_index) > 0),
         "Invalid archived principal row order")
    rows = bulk[principal_index]
    need(np.all(fields[rows] == FIELDS.index("structure")), "Archived failure contains other fields")
    rhs, delta, left, right = arrays
    need(np.all(left > 0) and np.all(right > 0), "Invalid archived failure scales")
    application = int(re.search(r"-app(\d+)-", name)[1])
    return dict(application=application, rows=int(size), **norms(rhs / left, delta * right, a[rows, :][:, rows]))


def outer_eq(folder, cap, a, b):
    if "iterate.petsc" not in cap["outputs"]:
        return None
    x = vector(pinned(folder, cap, "iterate.petsc"))
    with np.errstate(invalid="ignore", over="ignore"):
        r = b - a @ x
    count = int(np.count_nonzero(~np.isfinite(r)))
    bnorm = float(np.linalg.norm(b))
    limit = max(1e-23, 1e-6 * bnorm)
    if count:
        return dict(nonfinite=count, limit=limit, passes=False)
    value = float(np.linalg.norm(r))
    wide = np.longdouble
    residual_wide = b.astype(wide) - a.astype(wide) @ x.astype(wide)
    wide_norm = float(np.sqrt(residual_wide @ residual_wide))
    return dict(fp64_norm=value, wide_norm=wide_norm, rhs_norm=bnorm, limit=limit, passes=value <= limit)


def caps_match(a, b):
    for key in ("inputs", "partition", "affinity", "history_sha256", "ranks", "threads",
                "binary", "build_receipt", "library", "compiled_source", "policy"):
        need(a[key] == b[key], f"Frozen arms differ on {key}")
    normalized = []
    for record in (a, b):
        command = list(record["command"])
        binary = Path(command[7])
        need(binary.name == "replay_c" and sha(binary) == record["binary"], "Changed replay executables")
        command[7] = "pinned_replay"
        need(command[11] == str(binary.parent / "iterate.petsc"), "Changed iterate argument")
        command[11] = "pinned_iterate_output"
        log_position = command.index("-log_view") + 1
        expected_log = f":{binary.parent / 'solid-events.csv'}:ascii_csv"
        need(command[log_position] == expected_log, "Changed profiling argument")
        command[log_position] = "pinned_profiling_output"
        near = "-rcr_bulk_monolithic_mg_solid_near_nullspace"
        need(command.count(near) == int(record["solid_near_nullspace"]), "Unexpected near-nullspace option")
        if record["solid_near_nullspace"]:
            offset = command.index(near)
            need(command[offset + 1] == "true", "Near-nullspace was not enabled")
            del command[offset:offset + 2]
        normalized.append(command)
    need(normalized[0] == normalized[1], "Frozen solver options differ beyond the enabled modes")
    need(a["solid_near_nullspace"] is False and b["solid_near_nullspace"] is True,
         "Unexpected requested A/B modes")


results = {}
for case, (ranks, job_root) in limits.items():
    folders = [root / job_root / f"{case}_{name}" for name in ("baseline", "near_nullspace")]
    caps = [read(folder / "capture.json") for folder in folders]
    caps_match(*caps)
    cap = caps[0]
    need(cap["ranks"] == ranks, "Changed replay rank count")
    snapshot, partition = map(Path, cap["command"][8:10])
    need({name: sha(snapshot / name) for name in cap["inputs"]} == cap["inputs"], "Changed frozen inputs")
    need({p.name: sha(p) for p in partition.iterdir() if p.is_file()} == cap["partition"],
         "Changed raw partition")
    layout_folder = repo.parents[1] / "fsi-scalable-03-runs" / (case[0] + "-layout")
    a = matrix(snapshot / "operator.petsc")
    b = vector(snapshot / "rhs.petsc")
    layout = read_layout(layout_folder, a.shape[0])
    signatures = {}
    row_results = {}
    for arm, folder, cap in zip(("A", "B"), folders, caps):
        stage = "rcr_bulk_mg-app1-level0-solid_block_return.bin"
        gate = read(folder / "frozen-gate.json")
        need({p.name: sha(p) for p in sorted(layout_folder.glob("*.csv"))} == gate["layout_hashes"],
             "Changed original physical layout")
        solve_log = pinned(folder, cap, "solve.log").read_text()
        active_modes = sorted({int(m) for m in re.findall(r"^mg_solid_block .*? near_null_modes=(\d+)",
                                                          solve_log, re.MULTILINE)})
        first = None
        if stage in cap["outputs"]:
            first, incident = read_first(folder, cap, a, layout)
            signatures[arm] = incident
        failures = [read_failure(folder, cap, name, a, layout) for name in sorted(cap["outputs"])
                    if name.endswith("solid-failure.bin")]
        outer = outer_eq(folder, cap, a, b)
        eligible = bool(first and first["meets_1e_3"] and not failures and outer and outer["passes"])
        need(eligible == gate["eligible"] and eligible == (arm == "B"), "Original and recomputed gates disagree")
        need(active_modes == ([6] if arm == "B" else [0]), "Actual PETSc mode dimension changed")
        row_results[arm] = dict(near_modes=active_modes, structural_first=first, rejected_steps=failures,
                                outer=outer, passes=eligible)
        print(case, arm, json.dumps(row_results[arm], allow_nan=False), flush=True)
    same_first = None
    if len(signatures) == 2:
        same_first = bool(np.array_equal(signatures["A"], signatures["B"]))
        need(same_first, "First structural right-hand sides differ")
    results[case] = dict(rows=a.shape[0], ranks=ranks, inputs=caps[0]["inputs"],
                         source=caps[0]["compiled_source"], binary=caps[0]["binary"],
                         build_receipt=caps[0]["build_receipt"], first_rhs_equal=same_first, arms=row_results)
with output.open("x") as stream:
    json.dump(results, stream, indent=2, allow_nan=False)
    stream.write("\n")
