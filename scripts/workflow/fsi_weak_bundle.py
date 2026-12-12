"""Build the independent pipe weak-form input from one fixed-step FSI replay."""

import csv
import math
from pathlib import Path
import tempfile

import numpy as np


RATES = ("fluid_rate", "solid_displacement", "solid_acceleration", "mesh_velocity", "mesh_acceleration")
PHYSICS = ("dt", "alpha_f", "alpha_m", "gamma", "wall_beta_over_gamma", "internal_ale_beta_over_gamma",
           "density", "viscosity", "solid_density", "solid_young", "solid_poisson", "mesh_young",
           "mesh_poisson", "pressure", "backflow")
META = ("step", "attempt", "rank", "ranks", "previous_step", "previous_time", "evaluation_time",
        "mesh_fingerprint", "state_signature", "owned_nodes", "owned_cells", "owned_pressure_faces",
        "row_begin", "owned_rows", "free_rows", "fluid_region", "solid_region", *PHYSICS)
LOCAL = {"rank", "state_signature", "owned_nodes", "owned_cells", "owned_pressure_faces",
         "row_begin", "owned_rows"}
NODES = ("node", "algebra_id", "x", "y", "z", "interface",
         *(f"{key}_{i}" for key in ("free_row", "previous") for i in range(10)),
         *(f"{key}_{i}" for key in RATES for i in range(3)))
CELLS = ("cell", "tag", "n0", "n1", "n2", "n3")
FACES = ("parent", "tag", "n0", "n1", "n2")


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _read(path, header, count):
    _require(path.is_file() and not path.is_symlink(), f"Missing or linked shard {path}")
    with path.open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        _require(next(reader, None) == list(header), f"Wrong header in {path}")
        rows = list(reader)
    _require(len(rows) == count and all(len(row) == len(header) for row in rows),
             f"Wrong row or column count in {path}")
    return rows


def _metadata(path, step, rank, ranks, dt):
    row, = _read(path, META, 1)
    floats = (*PHYSICS, "previous_time", "evaluation_time")
    m = {k: float(v) if k in floats else int(v) for k, v in zip(META, row)}
    _require((m["step"], m["previous_step"], m["attempt"], m["rank"], m["ranks"]) ==
             (step, step - 1, 1, rank, ranks), f"Wrong step, attempt or rank in {path}")
    _require(all(math.isfinite(m[k]) for k in floats) and
             all(0 <= m[k] < 2**64 for k in ("mesh_fingerprint", "state_signature")) and
             min(m[k] for k in LOCAL) >= 0 and m["free_rows"] > 0 and m["fluid_region"] != m["solid_region"],
             f"Invalid metadata in {path}")
    _require(min(m[k] for k in PHYSICS if k not in ("pressure", "solid_poisson", "mesh_poisson", "backflow")) > 0
             and m["backflow"] >= 0 and m["alpha_f"] <= 1
             and all(-1 < m[k] < .5 for k in ("solid_poisson", "mesh_poisson")), f"Invalid physics in {path}")
    # The final dt can be clipped to the remaining interval by the time driver.
    tol = 64 * math.ulp(step * dt)
    _require(abs(m["dt"] - dt) <= tol and abs(m["previous_time"] - (step - 1) * dt) <= tol
             and abs(m["evaluation_time"] - (m["previous_time"] + m["alpha_f"] * m["dt"])) <= tol,
             f"Wrong predecessor or evaluation time in {path}")
    return m


def _nodes(path, meta, first_node):
    count = meta["owned_nodes"]
    rows = _read(path, NODES, count)
    # Parse integer IDs directly from decimal strings. A float intermediate can
    # lose bits and can silently round a fractional free row to a valid index.
    ids = np.asarray([r[:2] + r[5:16] for r in rows], dtype=np.int64).reshape(count, 13)
    fields = np.asarray([r[2:5] + r[16:] for r in rows], dtype=np.float64).reshape(count, 28)
    _require(np.isfinite(fields).all() and np.isin(ids[:, 2], (0, 1)).all(), f"Bad nodal data in {path}")
    _require(np.array_equal(ids[:, 1], np.arange(first_node, first_node + count)), f"Node ownership in {path}")
    roots = ids[:, 3:]
    trace = ids[:, 2] == 1
    _require(np.all(roots >= -1) and np.array_equal(roots[trace, :3], roots[trace, 7:])
             and np.array_equal(roots[trace, 4:7], roots[trace, 7:]), f"Invalid interface aliases in {path}")
    # Only the structure slot represents a shared root. Pressure stays independent.
    representatives = roots.copy()
    representatives[trace, :3] = -1
    representatives[trace, 4:7] = -1
    owned = representatives[representatives >= 0]
    _require(owned.size == meta["owned_rows"] and
             np.array_equal(owned, meta["row_begin"] + np.arange(owned.size)), f"Free-row ownership in {path}")
    return ids, fields


def _indices(keys, values, kind):
    indices = np.searchsorted(keys, values)
    _require(np.all(indices < len(keys)) and np.array_equal(keys[indices], values), f"Unknown {kind} ID")
    return indices.astype(np.int64, copy=False)


def _topology(data, keys, cells, faces, trace, meta):
    cells = cells[np.argsort(cells[:, 0])]
    faces = faces[np.lexsort((faces[:, 4], faces[:, 3], faces[:, 2], faces[:, 0]))]
    fluid = cells[:, 1] == meta["fluid_region"]
    solid = cells[:, 1] == meta["solid_region"]
    _require(fluid.any() and solid.any() and (fluid | solid).all() and len(faces)
             and np.all(faces[:, 1] > 0), "Missing domain, invalid region or missing pressure faces")
    _require(np.all(cells[:, 0] > 0) and np.all(np.diff(cells[:, 0]) > 0), "Duplicate or invalid cell ID")
    tets = _indices(keys, cells[:, 2:], "tet vertex")
    triangles = _indices(keys, faces[:, 2:], "pressure vertex")
    parent = _indices(cells[fluid, 0], faces[:, 0], "fluid parent")
    for block in (tets, triangles):
        ordered = np.sort(block, axis=1)
        _require(np.all(np.diff(ordered, axis=1) > 0) and len(np.unique(ordered, axis=0)) == len(block),
                 "Repeated vertex or duplicate connectivity")
    x = data["xyz"][tets]
    a, b, c = (x[:, 1:] - x[:, :1]).transpose(1, 0, 2)
    det = np.sum(a * np.cross(b, c), axis=1)
    _require(np.isfinite(det).all() and np.all(det != 0), "Degenerate reference tet")
    ft, st = tets[fluid], tets[solid]
    _require(np.all(np.any(ft[parent, :, None] == triangles[:, None, :], axis=1)),
             "Pressure face does not belong to parent")
    # Every marked triangle must occur exactly once across both volumes.
    sides = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
    all_faces = np.sort(tets[:, sides].reshape(-1, 3), axis=1)
    _, inverse, counts = np.unique(all_faces, axis=0, return_inverse=True, return_counts=True)
    _require(np.all(counts <= 2), "Nonmanifold tet face")
    exterior = all_faces[counts[inverse.reshape(-1)] == 1]
    combined = np.vstack((exterior, np.sort(triangles, axis=1)))
    _require(len(np.unique(combined, axis=0)) == len(exterior), "Pressure face is not exterior")
    in_fluid = np.zeros(len(keys), dtype=bool)
    in_solid = np.zeros_like(in_fluid)
    in_fluid[ft] = True
    in_solid[st] = True
    _require((in_fluid | in_solid).all() and trace.any() and np.array_equal(trace, in_fluid & in_solid),
             "Unused node or inconsistent interface")
    roots = data["free_row"]
    _require(np.all(roots[~in_fluid, :7] == -1) and np.all(roots[~in_solid, 7:] == -1),
             "Free root on inactive domain")
    data.update(fluid_tets=ft, solid_tets=st, pressure_faces=triangles, pressure_parent=parent)


def _history(data, trace, step):
    previous = data["previous"]
    roots = data["free_row"]
    _require(np.all(previous[roots < 0] == 0), "Nonzero inactive or fixed state")
    for key, slots in zip(RATES, (slice(0, 3), slice(7, 10), slice(7, 10), slice(4, 7), slice(4, 7))):
        _require(np.all(data[key][roots[:, slots] < 0] == 0), f"Nonzero fixed history {key}")
    if step == 1:
        _require(all(not data[k].any() for k in ("previous", *RATES)), "Expected cold-start predecessor")
    for left, right in ((previous[:, :3], previous[:, 7:]), (previous[:, 4:7], data["solid_displacement"]),
                        (data["mesh_velocity"], previous[:, 7:]), (data["fluid_rate"], data["solid_acceleration"]),
                        (data["mesh_acceleration"], data["solid_acceleration"])):
        _require(np.array_equal(left[trace], right[trace]), "Inconsistent accepted interface history")


def build_bundle(root: Path, prefix: str, step: int, ranks: int, dt: float, target: Path):
    """Write verify.py's NPZ, returning the common numeric metadata without rank-local fields.

    The fixed-step protocol admits only attempt 1. Node and volume arrays follow
    joined global IDs. Free rows retain the solver's zero-based PETSc ordering.
    """
    try:
        _require(isinstance(root, Path) and root.is_dir() and isinstance(target, Path)
                 and target.is_absolute() and target.suffix == ".npz" and not target.is_symlink()
                 and isinstance(prefix, str) and prefix not in ("", ".", "..")
                 and "/" not in prefix and "\\" not in prefix, "Invalid directory, prefix or NPZ target")
        _require(type(step) is int and step > 0 and type(ranks) is int and ranks > 0
                 and type(dt) in (float, int) and dt > 0 and math.isfinite(step * float(dt)),
                 "Invalid step, rank count or dt")
        stem = f"{prefix}.step-{step}.attempt-"
        found = {p.name for p in root.iterdir() if p.name.startswith(stem) and ".rank-" in p.name[len(stem):]}
        _require(len(found) == 4 * ranks, "Missing, partial or extra weak-form shards")
        common = None
        ids, fields, cells, faces = [], [], [], []
        first_node = first_row = 0
        for rank in range(ranks):
            base = f"{stem}1.rank-{rank}."
            paths = {key: root / f"{base}{key}.csv" for key in ("meta", "nodes", "cells", "faces")}
            _require(all(p.name in found for p in paths.values()), f"Invalid rank roster at {base}")
            m = _metadata(paths["meta"], step, rank, ranks, dt)
            # state_signature hashes the local partition, including ghosts.
            shared = {k: v for k, v in m.items() if k not in LOCAL}
            if common is None:
                common = shared
            _require(common == shared and m["row_begin"] == first_row, f"Inconsistent metadata at {base}")
            indices, values = _nodes(paths["nodes"], m, first_node)
            ids.append(indices)
            fields.append(values)
            first_node += len(indices)
            first_row += m["owned_rows"]
            local_cells = _read(paths["cells"], CELLS, m["owned_cells"])
            local_faces = _read(paths["faces"], FACES, m["owned_pressure_faces"])
            cells.append(np.asarray(local_cells, dtype=np.int64).reshape(-1, 6))
            faces.append(np.asarray(local_faces, dtype=np.int64).reshape(-1, 5))
            _require(np.isin(faces[-1][:, 0], cells[-1][:, 0]).all(), f"Nonlocal pressure parent at {base}")
        _require(first_node and first_row == common["free_rows"], "Incomplete node or free-row coverage")
        ids = np.concatenate(ids)
        order = np.argsort(ids[:, 0])
        ids = ids[order]
        fields = np.concatenate(fields)[order]
        keys, trace = ids[:, 0], ids[:, 2] == 1
        _require(np.all(keys > 0) and np.all(np.diff(keys) > 0), "Invalid or duplicate node ID")
        data = dict(xyz=fields[:, :3], free_row=ids[:, 3:], previous=fields[:, 3:13])
        for i, key in enumerate(RATES):
            data[key] = fields[:, 13 + 3*i:16 + 3*i]
        _history(data, trace, step)
        _topology(data, keys, np.concatenate(cells), np.concatenate(faces), trace, common)
        # Publish only after validation and a successful ZIP close.
        with tempfile.TemporaryDirectory(dir=target.parent) as folder:
            temp = Path(folder) / "bundle.npz"
            np.savez(temp, **data)
            temp.replace(target)
        return common
    except (OSError, csv.Error, OverflowError, FloatingPointError, TypeError) as exc:
        raise ValueError(f"Cannot build weak-form bundle: {exc}") from exc
