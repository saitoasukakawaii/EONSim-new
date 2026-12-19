#!/usr/bin/env python3
"""Audit the free C409 C4 ALE time history in the three original server archives.

Server usage:
    python3 audit_c409_ale_history.py --a /archive/886 --full /archive/887 \
        --reduced /archive/888 --output /server/results/c409-ale-history.json

Requires NumPy and h5dump. The historical ASCII VTU reader is built in.
An explicit --native-reader /path/to/native_reader.py can use its Inputs.vtk.
Exit codes: 0 closed, 1 mismatch or invalid inputs, 2 inconclusive.
"""

import argparse
import csv
from dataclasses import dataclass
import hashlib
import importlib.util
import json
import math
from pathlib import Path, PurePosixPath
import re
import shlex
import struct
import subprocess
import sys
import tempfile
from xml.etree import ElementTree as ET

import numpy as np


ARMS = {
    "A": (886, "dd2f264183d81eb5f82a0ba6fff6d146edf8d6e13ff57e5879998d71828406b3"),
    "Full": (887, "d6e8f34ab758dcd254a76602fa241d59c6f48262334809095a9098e9263a1eb2"),
    "Reduced": (888, "20dd9ffddbe184f5344b38a4f505efa3a3eefc880ec651884b9ccb0d5eb34849"),
}
RANKS, STEPS, DT = 64, 4, 0.03125
NODES, TETS, ROWS = 170665, 974592, 924953
LAYOUT_SHA = "257a72805c628daa5b38c24d5d1d53befa1aa00f7380d4f7b6f3617cf5efe753"
FIELDS = ("mesh_displacement", "mesh_velocity", "mesh_algorithmic_acceleration")
CAPTURE = re.compile(r"window/linear\.step-(\d+)\.attempt-(\d+)\.solve-(\d+)\.petsc")
RCR_INTERVAL = re.compile(r"^pc_block rank=(\d+) name=rcr_ports prefix=- global=(\d+) begin=(\d+) owned=(\d+)", re.M)
VTK_TYPES = {"Float64": "<f8", "Int32": "<i4", "Int64": "<i8", "UInt8": "u1"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(raw):
    return hashlib.sha256(raw).hexdigest()


class Archive:
    def __init__(self, root, arm):
        self.root = root
        self.job, self.digest = ARMS[arm]
        raw = (root / "archive.sha256").read_bytes()
        require(sha256(raw) == self.digest, f"{arm}/{self.job}: unexpected manifest SHA-256")
        self.manifest = {}
        self.used = {}
        for line in raw.decode("utf-8").splitlines():
            expected, name = line.split("  ", 1)
            path = PurePosixPath(name.removeprefix("./"))
            key = path.as_posix()
            require(re.fullmatch(r"[0-9a-f]{64}", expected) and not path.is_absolute()
                    and ".." not in path.parts and key != "." and key not in self.manifest,
                    f"{arm}: invalid manifest entry {name}")
            self.manifest[key] = expected
        receipt = root / "archive-receipt.json"
        if receipt.is_file():
            record = json.loads(receipt.read_bytes())
            require((int(record["job"]), record["manifest_sha256"], record["files"])
                    == (self.job, self.digest, len(self.manifest)), f"{arm}: inconsistent archive receipt")

    def read(self, key):
        expected = self.manifest.get(key)
        require(expected is not None, f"{self.job}: unlisted input {key}")
        raw = (self.root / key).read_bytes()
        require(sha256(raw) == expected, f"{self.job}: SHA-256 mismatch for {key}")
        self.used[key] = expected
        return raw

    def window(self, name):
        return self.read(f"window/{name}")


def ascii_vtk(raw, wanted):
    root = ET.fromstring(raw)
    pieces = root.findall("./UnstructuredGrid/Piece")
    require(len(pieces) == 1, "Expected one native VTU piece")
    piece = pieces[0]
    if int(piece.attrib["NumberOfCells"]) == 0:
        return piece, {}
    data = {}
    for section, name in wanted:
        array = piece.find(f"./{section}/DataArray[@Name='{name}']")
        require(array is not None and array.get("format") == "ascii",
                f"Expected native ASCII array {section}/{name}")
        data[section, name] = np.fromstring(array.text or "", sep=" ", dtype=VTK_TYPES[array.attrib["type"]])
    return piece, data


def grid_pieces(archive, stem, boundary, wanted, reader):
    suffix = "_boundary" if boundary else ""
    index = ET.fromstring(archive.window(f"{stem}{suffix}.pvtu"))
    names = [piece.attrib["Source"] for piece in index.findall("./PUnstructuredGrid/Piece")]
    expected = [f"{stem}_rank{rank}{suffix}.vtu" for rank in range(RANKS)]
    require(len(names) == RANKS and set(names) == set(expected), f"{stem}{suffix}: wrong rank roster")
    for name in expected:
        raw = archive.window(name)
        if reader is None:
            piece, data = ascii_vtk(raw, wanted)
        else:
            # Give the optional reader the exact bytes checked above.
            source = reader.Inputs()
            source.read = lambda path: raw
            piece, data = source.vtk(Path(name), wanted)
        if int(piece.attrib["NumberOfCells"]):
            yield name, piece, data


def h5_array(h5dump, source, export, name, dtype):
    # Binary export preserves all FP64 bits and the uint64 layout signature.
    export.unlink(missing_ok=True)
    result = subprocess.run(
        [h5dump, "-d", f"/{name}", "-b", "LE", "-o", str(export), str(source)],
        stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, check=False,
    )
    require(result.returncode == 0, f"h5dump {name}: {result.stderr.decode(errors='replace').strip()}")
    raw = export.read_bytes()
    require(len(raw) % 8 == 0, f"Partial h5dump binary dataset {name}")
    return np.frombuffer(raw, dtype=dtype)


def checkpoint(archive, h5dump):
    version, generation = archive.window("checkpoint/current").decode().split()
    require(version == "EONSim_checkpoint_v3" and re.fullmatch(r"generation_\d+", generation),
            "Invalid Step 4 checkpoint pointer")
    base = f"checkpoint/{generation}"
    fmt, ranks, step, time, next_dt = archive.window(f"{base}/manifest").decode().split()
    require((fmt, int(ranks), int(step), float(time), float(next_dt))
            == (version, RANKS, STEPS, DT * STEPS, DT), "Invalid Step 4 checkpoint manifest")
    owner = np.full(NODES, -1, dtype=np.int64)
    endpoint = np.empty((3, NODES, 3))
    signatures = []
    begin = 0
    with tempfile.TemporaryDirectory(prefix="c409-ale-") as scratch:
        source, export = Path(scratch) / "state.h5", Path(scratch) / "dataset.bin"
        for rank in range(RANKS):
            source.write_bytes(archive.window(f"{base}/state_rank{rank}.h5"))
            meta = h5_array(h5dump, source, export, "metadata", "<u8").tolist()
            require(len(meta) == 9 and meta[:3] == [3, rank, RANKS] and meta[4:7] == [begin, NODES, TETS]
                    and meta[7] and meta[8] == STEPS and 0 < meta[3] <= NODES - begin,
                    f"Invalid checkpoint ownership on rank {rank}")
            count = meta[3]
            signatures.append(meta[7])
            clock = h5_array(h5dump, source, export, "clock", "<f8")
            require(clock.tolist() == [float(time), float(next_dt)], f"Checkpoint clock differs on rank {rank}")
            physical = h5_array(h5dump, source, export, "physical", "<f8").reshape(-1, 10)
            velocity = h5_array(h5dump, source, export, "mesh_velocity", "<f8").reshape(-1, 3)
            accel = h5_array(h5dump, source, export, "mesh_acceleration", "<f8").reshape(-1, 3)
            require(len(physical) == len(velocity) == len(accel) >= count, f"Checkpoint field sizes differ on rank {rank}")
            # The partition loader validates algebra_id = owned_begin + local_index
            # on the owned prefix. Use no checkpoint ghost values.
            owned = slice(begin, begin + count)
            endpoint[:, owned] = (physical[:count, 4:7], velocity[:count], accel[:count])
            owner[owned] = rank
            begin += count
    require(begin == NODES and np.isfinite(endpoint).all(), "Incomplete checkpoint owner coverage or nonfinite fields")
    return owner, endpoint, signatures, generation


def original_metadata(archive, owner, domains, reader):
    # Recover Tet4 region membership and boundary tags from the native rank pieces.
    region = np.zeros((NODES, 2), dtype=bool)
    node_ids = np.full(NODES, -1, dtype=np.int64)
    endpoint = np.full((3, NODES, 3), np.nan)
    boundaries = {}
    fluid_boundary = np.zeros(NODES, dtype=bool)
    total_tets = 0
    identity = {("PointData", key) for key in ("algebra_node_id", "mesh_node_id", "owner")}
    topology = {("Cells", key) for key in ("connectivity", "offsets", "types")} | {("CellData", "physical_tag")}
    field_keys = {("PointData", field) for field in FIELDS}
    for domain, suffix in enumerate(("", "_solid")):
        stem = f"tube_step{STEPS}{suffix}"
        for boundary in (False, True):
            wants_fields = domain == 0 and not boundary
            wanted = identity | topology | (field_keys if wants_fields else set())
            width = 3 if boundary else 4
            for name, piece, data in grid_pieces(archive, stem, boundary, wanted, reader):
                points = int(piece.attrib["NumberOfPoints"])
                count = int(piece.attrib["NumberOfCells"])
                ids = data["PointData", "algebra_node_id"]
                native = data["PointData", "mesh_node_id"]
                require(ids.shape == native.shape == (points,) and np.all((ids >= 0) & (ids < NODES))
                        and np.unique(ids).size == points and np.all(native >= 0)
                        and np.array_equal(owner[ids], data["PointData", "owner"]), f"{name}: invalid node identity")
                conn = data["Cells", "connectivity"].reshape(count, width)
                tags = data["CellData", "physical_tag"]
                require(np.all((conn >= 0) & (conn < points)) and tags.shape == (count,)
                        and np.array_equal(data["Cells", "offsets"], width * np.arange(1, count + 1))
                        and data["Cells", "types"].shape == (count,)
                        and np.all(data["Cells", "types"] == (5 if boundary else 10)), f"{name}: invalid topology")
                active = np.unique(conn)
                nodes = ids[active]
                known = node_ids[nodes] >= 0
                require(np.array_equal(node_ids[nodes[known]], native[active[known]]), f"{name}: inconsistent mesh node IDs")
                node_ids[nodes] = native[active]
                if boundary:
                    for tag in np.unique(tags):
                        mask = boundaries.setdefault(int(tag), np.zeros(NODES, dtype=bool))
                        mask[ids[conn[tags == tag]]] = True
                    if domain == 0:
                        fluid_boundary[nodes] = True
                    continue
                tag = domains[("fluid_region", "solid_region")[domain]]
                require(np.all(tags == tag), f"{name}: wrong volume region")
                total_tets += count
                seen = region[nodes, domain]
                if wants_fields:
                    values = np.stack([data["PointData", key].reshape(points, 3)[active] for key in FIELDS])
                    require(np.isfinite(values).all()
                            and np.array_equal(endpoint[:, nodes[seen]], values[:, seen]),
                            f"{name}: nonfinite or inconsistent ALE endpoint copies")
                    endpoint[:, nodes] = values
                region[nodes, domain] = True
    require(total_tets == TETS and region.any(axis=1).all() and np.unique(node_ids).size == NODES
            and np.isfinite(endpoint[:, region[:, 0]]).all(), "Incomplete native C409 volume metadata")
    return region, boundaries, fluid_boundary, node_ids, endpoint


def free_rows(region, boundaries, domains, inlet, owner, log):
    # Number the active owner-node slots, then resolve the shared solid roots.
    # The single RCR row is appended on rank 63 to the PETSc ownership interval.
    active = np.repeat(region[:, :1], 10, axis=1)
    active[:, 7:] = region[:, 1:]
    interface = region.all(axis=1)
    # The mesh join removes the paired interface facets from the exterior
    # boundary list. Shared volume nodes define the interface in that case.
    for side in ("fluid_interface", "solid_interface"):
        tag = domains[side]
        recorded = boundaries.get(tag)
        if recorded is not None and recorded.any():
            require(np.array_equal(recorded, interface),
                    f"Native {side} tag {tag} differs from the shared volume nodes")
    for key, base, side in (("fluid_constraints", 0, "fluid_interface"),
                            ("mesh_constraints", 4, "fluid_interface"),
                            ("solid_constraints", 7, "solid_interface")):
        entries = list(domains[key])
        if base in (0, 4):
            entries.append({"tag": inlet, "components": [0, 1, 2]})
        for entry in entries:
            tag = entry["tag"]
            mask = interface.copy() if tag == domains[side] else np.zeros_like(interface)
            recorded = boundaries.get(tag)
            if recorded is not None:
                mask |= recorded
            if key == "mesh_constraints" and domains.get("mesh_interface_overrides_constraints", False):
                mask &= ~interface
            active[np.ix_(mask, base + np.asarray(entry["components"], dtype=int))] = False
    require(not np.any(active[interface, 7:] & ~(active[interface, :3] & active[interface, 4:7])),
            "Constraint conflicts with an active shared solid root")
    active[interface, :3] = False
    active[interface, 4:7] = False
    rows = np.full(active.shape, -1, dtype=np.int64)
    n = int(active.sum())
    rows[active] = np.arange(n)
    rows[interface, :3] = rows[interface, 7:]
    rows[interface, 4:7] = rows[interface, 7:]
    counts = np.bincount(owner, weights=active.sum(axis=1), minlength=RANKS).astype(int)
    counts[-1] += 1
    begins = np.cumsum(counts) - counts
    intervals = [(rank, n + 1, int(begins[rank]), int(counts[rank])) for rank in range(RANKS)]
    require(n + 1 == ROWS and intervals == sorted(tuple(map(int, m)) for m in RCR_INTERVAL.findall(log)),
            "Reconstructed row ranges differ from the original solver log")
    require(sha256(rows.astype("<i8").tobytes()) == LAYOUT_SHA,
            "Reconstructed slot order differs from the signed original layout")
    nodes, components = np.where(active[:, 4:7])
    return rows[nodes, 4 + components], nodes, components, intervals


def tokens(line):
    return dict(re.findall(r"(\w+)=([^\s]+)", line))


def time_history(archive, case, log):
    launch = shlex.split(archive.window("launch-command.txt").decode())
    require("-restart" not in launch and launch[launch.index("-n") + 1] == str(RANKS)
            and archive.window("run.exit").strip() == b"0", "Expected a successful cold 64-rank solver run")
    require(case["fsi"]["dt"] == DT and case["time"]["scheme"] == "generalized_alpha"
            and case["time"].get("rho_infinity", 0.5) == 0.5, "Unexpected C409 time integration deck")
    records = list(csv.DictReader(archive.window("tube.csv").decode().splitlines()))
    require(len(records) == STEPS, "Expected four accepted CSV steps")
    accepted = []
    solves, monitor, final_lambda = [], [], None
    for line in log.splitlines():
        if line.startswith("linear_residual "):
            solves.append(int(tokens(line)["solve"]))
        elif line.startswith("solver_report "):
            report = tokens(line)
            if "final_lambda" in report:
                require(final_lambda is None and int(report["step"]) == len(accepted) + 1
                        and int(report["attempt"]) == 1, "Unbound final line-search lambda")
                value = float(report["final_lambda"])
                require(math.isfinite(value) and value > 0, "Invalid final line-search lambda")
                final_lambda = value
        elif "line search:" in line.lower():
            monitor.append(line.strip())
        elif line.startswith("fsi_step="):
            row = tokens(line)
            step = len(accepted) + 1
            require(int(row["fsi_step"]) == step and int(row["snes_iterations"]) == 2 and solves == [1, 2],
                    "Unexpected accepted Newton capture sequence")
            accepted.append((row, final_lambda, monitor))
            solves, monitor, final_lambda = [], [], None
    require(len(accepted) == STEPS and not solves and final_lambda is None, "Incomplete original accepted-step log")
    history = []
    for step, (csv_row, (log_row, lam, monitor)) in enumerate(zip(records, accepted), 1):
        evaluation = (step - 1) * DT + (DT if step == 1 else (2 / 3) * DT)
        require(int(csv_row["step"]) == step, "Unexpected CSV step")
        for row in (csv_row, log_row):
            require(int(row["time_order"]) == (1 if step == 1 else 2) and int(row["snes_iterations"]) == 2
                    and float(row["accepted_dt"]) == DT and float(row["time"]) == step * DT
                    and abs(float(row["evaluation_time"]) - evaluation) <= 2 * math.ulp(evaluation),
                    f"Unexpected Step {step} accepted time stencil")
        history.append(dict(step=step, time=step * DT, evaluation_time=float(csv_row["evaluation_time"]),
                            final_lambda=lam, line_search_monitor=monitor))
    pvd = ET.fromstring(archive.window("tube.pvd")).findall("./Collection/DataSet")
    require(len(pvd) == 1 and pvd[0].get("file") == "tube_step4.pvtu"
            and float(pvd[0].attrib["timestep"]) == DT * STEPS, "Native fluid endpoint timestamp differs")
    return history


def capture(archive, key, rows):
    raw = archive.read(key)
    stride = 8 + ROWS * 8
    require(len(raw) == 4 * stride, f"{key}: invalid four-Vec byte count")
    for offset in range(0, len(raw), stride):
        require(struct.unpack_from(">ii", raw, offset) == (1211214, ROWS), f"{key}: invalid Vec header")
    # The RHS and DUT action have no role in the displacement update.
    state, delta = (np.frombuffer(raw, dtype=">f8", count=ROWS, offset=i * stride + 8)[rows].astype(np.float64)
                    for i in (0, 2))
    require(np.isfinite(state).all() and np.isfinite(delta).all(), f"{key}: nonfinite ALE state or correction")
    return state, delta


@dataclass
class Interval:
    lo: np.ndarray
    hi: np.ndarray

    @classmethod
    def point(cls, value):
        return cls(value, value)

    @classmethod
    def outward(cls, lo, hi):
        return cls(np.nextafter(lo, -np.inf), np.nextafter(hi, np.inf))

    def __add__(self, other):
        return self.outward(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return self.outward(self.lo - other.hi, self.hi - other.lo)

    def __mul__(self, scalar):
        lo, hi = (self.lo, self.hi) if scalar >= 0 else (self.hi, self.lo)
        return self.outward(lo * scalar, hi * scalar)

    def __truediv__(self, scalar):
        return self.outward(self.lo / scalar, self.hi / scalar)


def coefficients(scalar):
    h, rho = scalar(DT), scalar(0.5)
    one, half = scalar(1), scalar(0.5)
    am = (2 - rho) / (1 + rho)
    af = one / (one + rho)
    gamma = half + am - af
    beta = scalar(0.25) * (one + am - af) * (one + am - af)
    return (h, af, beta * h / gamma, h * (af - beta / gamma),
            af * h * h * (half - beta / gamma), af * gamma * h, (one - gamma) / gamma)


def advance(old, stage, step, coeff):
    """Same expression order as FSI's free-grid update and AlphaStep methods."""
    d, v, a = old
    h, af, mesh_dt, v_ref, a_ref, rate_dt, old_rate = coeff
    if step == 1:
        velocity = (stage - d) / h
        return stage, velocity, (velocity - v) / h
    reference = d + v * v_ref + a * a_ref
    velocity = (stage - reference) / mesh_dt
    return (d + (stage - d) / af, v + (velocity - v) / af,
            (velocity - v) / rate_dt - a * old_rate)


def replay(stages, scalar):
    zero = np.zeros_like(stages[0], dtype=scalar)
    old = (zero, zero, zero)
    coeff = coefficients(scalar)
    for step, stage in enumerate(stages, 1):
        old = advance(old, stage.astype(scalar), step, coeff)
    return old


def l2(vector):
    wide = np.asarray(vector, dtype=np.longdouble)
    return float(np.sqrt(np.sum(wide * wide, dtype=np.longdouble)))


def compare(prediction, observed, bounds, ids):
    residual = prediction.astype(np.longdouble) - observed
    radius = np.maximum(prediction - bounds.lo, bounds.hi - prediction)
    excess = np.maximum(bounds.lo - observed, observed - bounds.hi)
    count = int(np.count_nonzero(excess > 0))
    largest = int(np.argmax(np.abs(residual)))

    def sample(i):
        return ids(i) | dict(predicted=float(prediction[i]), observed=float(observed[i]),
                             residual=float(residual[i]), lower=float(bounds.lo[i]), upper=float(bounds.hi[i]))

    worst = None
    if count:
        i = int(np.argmax(excess))
        worst = sample(i) | {"excess": float(excess[i])}
    return dict(closed=count == 0, observed_l2=l2(observed), residual_l2=l2(residual),
                bound_l2=l2(radius), max_abs_residual=float(abs(residual[largest])),
                max_bound=float(radius.max()), outside_bound=count,
                largest_residual_slot=sample(largest), worst_outside_slot=worst)


def update(state, delta, lam):
    return state - delta * (1.0 if lam is None else lam)


def run(archive, h5dump, reader):
    case = json.loads(archive.window("case.json"))
    log = archive.window("solver.stdout").decode()
    history = time_history(archive, case, log)
    owner, saved, signatures, generation = checkpoint(archive, h5dump)
    fsi = case["fsi"]
    region, boundaries, fluid_boundary, node_ids, native = original_metadata(archive, owner, fsi["domains"], reader)
    rows, nodes, components, intervals = free_rows(region, boundaries, fsi["domains"], fsi["inlet"]["tag"], owner, log)
    require(rows.size == 311168 and np.all(np.diff(rows) > 0), "Unexpected independent ALE row selection")
    native = native[:, nodes, components]
    saved = saved[:, nodes, components]
    interior = ~fluid_boundary[nodes]
    anchors_match = np.array_equal(native, saved)

    def identify(i):
        return dict(row=int(rows[i]), algebra_node=int(nodes[i]), mesh_node=int(node_ids[nodes[i]]),
                    owner=int(owner[nodes[i]]), component=int(components[i]))

    roster = {tuple(map(int, match.groups())): key
              for key in archive.manifest if (match := CAPTURE.fullmatch(key))}
    require(set(roster) == {(step, 1, solve) for step in range(1, STEPS + 1) for solve in (1, 2)},
            "Unexpected historical capture roster")
    zero = np.zeros(rows.size)
    state64 = (zero, zero, zero)
    bounds = (Interval.point(zero),) * 3
    coeff64 = coefficients(np.float64)
    stages64, stages_wide = [], []
    for row in history:
        step, lam = row["step"], row["final_lambda"]
        x1, delta1 = capture(archive, roster[step, 1, 1], rows)
        x2, delta2 = capture(archive, roster[step, 1, 2], rows)
        first = compare(update(x1, delta1, 1.0), x2,
                        update(Interval.point(x1), Interval.point(delta1), 1.0), identify)
        seed = compare(state64[0], x1, bounds[0], identify)
        row.update(first_to_second_with_unit_lambda=first, first_capture_vs_previous_displacement=seed,
                   final_lambda_source="solver_report" if lam is not None else "assumed unit step",
                   final_delta_l2=l2(delta2))
        stage = update(x2, delta2, lam)
        row["reconstructed_stage_displacement_l2"] = l2(stage)
        stages64.append(stage)
        stages_wide.append(update(x2.astype(np.longdouble), delta2.astype(np.longdouble), lam))
        state64 = advance(state64, stage, step, coeff64)
        bounds = advance(bounds, update(Interval.point(x2), Interval.point(delta2), lam), step, coeff64)
    endpoint = {field: compare(d, vtu, bound, identify)
                for field, d, vtu, bound in zip(FIELDS, state64, native, bounds)}
    seed_checks = [row["first_capture_vs_previous_displacement"]["closed"] for row in history]
    first_checks = [row["first_to_second_with_unit_lambda"]["closed"] for row in history]
    endpoint_closed = all(record["closed"] for record in endpoint.values())
    unknown_finals = [row["step"] for row in history if row["final_lambda"] is None]
    first_unknown_final = min(unknown_finals, default=STEPS + 1)
    final_mismatch = (not endpoint_closed and not unknown_finals) or any(
        not closes and step <= first_unknown_final for step, closes in enumerate(seed_checks, 1)
    )
    if not anchors_match or final_mismatch:
        status = "mismatch"
    elif not all(first_checks) or not all(seed_checks) or not endpoint_closed:
        status = "inconclusive_missing_exact_lambda"
    else:
        status = "closed_with_unit_lambda_assumptions"
    report = dict(job=archive.job, status=status, manifest_sha256=archive.digest,
                  manifest_entries=len(archive.manifest), verified_input_sha256=archive.used,
                  checkpoint_generation=generation, checkpoint_rank_signatures=signatures,
                  row_layout_sha256=LAYOUT_SHA, row_intervals=intervals, free_ale_rows=int(rows.size),
                  geometric_interior_rows=int(np.count_nonzero(interior)),
                  free_fluid_boundary_rows=int(np.count_nonzero(~interior)),
                  steps=history, final_steps_without_exact_lambda=unknown_finals,
                  checkpoint_vtu_agreement={field: {"equal": bool(np.array_equal(v, h)), "difference_l2": l2(v - h)}
                                            for field, v, h in zip(FIELDS, native, saved)},
                  step4_endpoint=endpoint)
    ordering = sha256(np.column_stack((rows, nodes, node_ids[nodes], owner[nodes], components)).astype("<i8").tobytes())
    return dict(report=report, ordering=ordering, interior=interior, observed=native[2], bounds=bounds[2], a64=state64[2],
                wide_from_64=replay(stages64, np.longdouble)[2], wide=replay(stages_wide, np.longdouble)[2],
                stages=stages_wide, identify=identify)


def decompose(left, right, weights, selection):
    observed = left["observed"][selection].astype(np.longdouble) - right["observed"][selection]
    floating = left["a64"][selection].astype(np.longdouble) - right["a64"][selection]
    wide_pair = left["wide"][selection] - right["wide"][selection]
    wide_from_64 = left["wide_from_64"][selection] - right["wide_from_64"][selection]
    stage_differences = [a[selection] - b[selection] for a, b in zip(left["stages"], right["stages"])]
    terms = [weight * diff for weight, diff in zip(weights, stage_differences)]
    stage_sum = sum(terms)
    update_rounding = wide_from_64 - wide_pair
    replay_rounding = floating - wide_from_64
    observed_norm = l2(observed)

    def contribution(vector):
        projection = float(np.sum(vector * observed, dtype=np.longdouble) / observed_norm) if observed_norm else None
        return dict(l2=l2(vector), signed_projection_on_observed_l2=projection)

    bounds = left["bounds"] - right["bounds"]
    bounds = Interval(bounds.lo[selection], bounds.hi[selection])
    return dict(evidence="endpoint_closed" if all(arm["report"]["status"].startswith("closed") for arm in (left, right))
                else "diagnostic_only",
                rows=len(selection),
                observed_step4_acceleration_difference_l2=observed_norm,
                fp64_step4_acceleration_difference_l2=l2(floating), longdouble_step4_acceleration_difference_l2=l2(wide_pair),
                stage_displacement_contributions=[
                    dict(step=step, acceleration_per_unit_stage_displacement=float(weight), displacement_difference_l2=l2(diff),
                         **contribution(term)) for step, (weight, diff, term) in enumerate(zip(weights, stage_differences, terms), 1)
                ],
                combined_stage_contribution=contribution(stage_sum),
                longdouble_stage_sum_residual=contribution(wide_pair - stage_sum),
                newton_update_fp64_minus_longdouble=contribution(update_rounding),
                time_recurrence_fp64_minus_longdouble=contribution(replay_rounding),
                total_fp64_minus_longdouble=contribution(floating - wide_pair),
                observed_minus_fp64=contribution(observed - floating),
                step4_acceleration_pair_bound=compare(floating, observed, bounds, lambda i: left["identify"](selection[i])))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for arm in ARMS:
        parser.add_argument(f"--{arm.lower()}", type=Path, required=True, help=f"Archive root for job {ARMS[arm][0]}")
    parser.add_argument("--output", type=Path, required=True, help="New JSON report path on the server")
    parser.add_argument("--native-reader", type=Path, help="Optional path to the existing native_reader.py")
    parser.add_argument("--h5dump", default="h5dump", help="Path to the HDF5 h5dump executable")
    args = parser.parse_args()
    reader = None
    if args.native_reader:
        spec = importlib.util.spec_from_file_location("c409_native_reader", args.native_reader)
        require(spec is not None and spec.loader is not None, "Invalid native_reader.py path")
        reader = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(reader)
    runs = {arm: run(Archive(getattr(args, arm.lower()).resolve(), arm), args.h5dump, reader) for arm in ARMS}
    orders = {value["ordering"] for value in runs.values()}
    require(len(orders) == 1, "Free ALE owner, row or node registration differs across arms")
    require(all(r["report"]["checkpoint_rank_signatures"] == runs["A"]["report"]["checkpoint_rank_signatures"]
                for r in runs.values()), "Original rank partition signatures differ across arms")
    interior = runs["A"]["interior"]
    require(interior.any() and all(np.array_equal(r["interior"], interior) for r in runs.values()),
            "Fluid boundary membership differs across arms")
    weights = replay(np.eye(STEPS, dtype=np.longdouble), np.longdouble)[2]
    comparisons = (("Full", "Reduced"), ("Reduced", "A"))
    pairs = {f"{a}_minus_{b}": decompose(runs[a], runs[b], weights, np.flatnonzero(interior))
             for a, b in comparisons}
    statuses = [value["report"]["status"] for value in runs.values()]
    wider = np.finfo(np.longdouble).nmant > np.finfo(np.float64).nmant
    if "mismatch" in statuses or any(p["evidence"] == "endpoint_closed" and not p["step4_acceleration_pair_bound"]["closed"]
                                    for p in pairs.values()):
        status, code = "mismatch", 1
    elif "inconclusive_missing_exact_lambda" in statuses or not wider:
        status, code = "inconclusive", 2
    else:
        status, code = "closed_with_unit_lambda_assumptions", 0
    report = dict(status=status, scope="Independent fluid ALE displacement roots, excluding prescribed and shared interface slots",
                  row_registration_sha256=orders.pop(), dt=DT, rho_infinity=0.5,
                  time_rules=["backward Euler", "second-order generalized-alpha"],
                  generalized_alpha_fp64_coefficients=dict(zip(
                      ("dt", "alpha_f", "mesh_dt", "velocity_reference_factor",
                       "acceleration_reference_factor", "endpoint_rate_dt", "previous_rate_factor"),
                      map(float, coefficients(np.float64)))),
                  fp64_significand_bits=np.finfo(np.float64).nmant + 1,
                  longdouble_significand_bits=np.finfo(np.longdouble).nmant + 1, wider_precision_available=bool(wider),
                  archive_authentication="Pinned raw manifest SHA-256 and SHA-256 of each input consumed",
                  proof_bound=("Componentwise FP64 intervals propagate through x - lambda*delta and the source-order "
                               "time recurrence using one outward nextafter per primitive with binary64 time "
                               "coefficients. The intervals cover rounding at each primitive and local IEEE "
                               "multiply-add contraction. Each bound is conditional on the lambda used."),
                  line_search_evidence=("The first update is checked against the next capture at unit lambda. "
                                        "The final update uses authenticated solver_report final_lambda when present. "
                                        "Text monitor messages alone do not supply exact numeric lambdas. "
                                        "Unlogged final lambdas are assumed to be one. The following step's initial "
                                        "capture witnesses accepted displacement for steps 1 through 3."),
                  decomposition=("Unweighted Euclidean norms of aligned free geometric-interior scalar rows. "
                                 "Signed vector terms add before norms. Their projections indicate reinforcement or "
                                 "cancellation. The wide stage "
                                 "sum, its evaluation residual, Newton-update rounding, time-recurrence rounding, "
                                 "and observed-minus-FP64 residual reconstruct the observed pair difference."),
                  arms={name: record["report"] for name, record in runs.items()}, pairs=pairs)
    if not interior.all():
        selection = np.arange(interior.size)
        report["all_independent_ale_row_pairs"] = {
            f"{a}_minus_{b}": decompose(runs[a], runs[b], weights, selection) for a, b in comparisons
        }
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"{status}: {args.output}", file=sys.stderr)
    return code


if __name__ == "__main__":
    raise SystemExit(main())
