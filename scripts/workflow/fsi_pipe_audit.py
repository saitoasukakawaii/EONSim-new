"""Raw full-gate checks for one fixed-step official pipe_3D stage."""

import math
from pathlib import Path
import re

import numpy as np

from fsi_evidence import Unavailable, gate, read, require, sha256
from fsi_external import TOOLS, independent_equations, module, power
from fsi_limits import MASS_LIMITS


DOMAINS = {
    "lumen": ("velocity", "pressure", "fluid_algorithmic_acceleration", "mesh_displacement",
              "mesh_velocity", "mesh_algorithmic_acceleration"),
    "wall": ("displacement", "velocity", "algorithmic_acceleration"),
}
COUNTS = dict(points=53297, fluid_tets=204705, solid_tets=85220, pressure_faces=760, free_rows=288326)
BLOCKS = (("velocity", 0, 3, 92760), ("pressure", 3, 4, 38214),
          ("mesh", 4, 7, 90666), ("structure", 7, 10, 66686))
SIX = {"fluid_velocity", "fluid_pressure", "wall_velocity", "wall_displacement",
       "ale_displacement", "interface_motion"}


def checked_inputs(vtk, artifacts):
    class CheckedInputs(vtk.Inputs):
        def read(self, path):
            item = artifacts.file(path.relative_to(artifacts.root).as_posix())
            return super().read(item)

    return CheckedInputs()


def close(x, y, tol=1e-14):
    return math.isclose(x, y, abs_tol=tol, rel_tol=0)


def snapshot(vtk, inputs, pvtu, domain, ranks):
    names = DOMAINS[domain["name"]]
    paths = [pvtu.parent / item.attrib["Source"] for item in inputs.xml(pvtu).findall(".//Piece")]
    require(len(paths) == ranks and len(set(paths)) == ranks
            and all(path.parent == pvtu.parent for path in paths), "wrong native shard roster")
    requested = vtk.topology_arrays("Cells") | {("Cells", "types")} | vtk.point_arrays("mesh_node_id", *names)
    seen = np.zeros(len(domain["xyz"]), dtype=bool)
    fields, cells = {}, []
    displacement = "mesh_displacement" if domain["name"] == "lumen" else "displacement"
    for path in paths:
        piece, arrays = inputs.vtk(path, requested)
        xyz, conn = vtk.grid(piece, arrays)
        joined = arrays["PointData", "mesh_node_id"] - 1
        lookup = domain["from_joined"]
        require(len(set(joined)) == len(joined) and np.all((joined >= 0) & (joined < len(lookup))),
                f"invalid native mesh IDs: {path.name}")
        rows = lookup[joined]
        mask = rows >= 0
        ids = rows[mask]
        require(np.all(rows[conn] >= 0), f"wrong domain cell: {path.name}")
        cells.append(rows[conn])
        np.testing.assert_allclose(xyz[mask], domain["xyz"][ids] + arrays["PointData", displacement][mask],
                                   rtol=0, atol=4e-13)
        for name in names:
            values = arrays["PointData", name][mask]
            require(values.shape == ((len(ids),) if name == "pressure" else (len(ids), 3))
                    and np.isfinite(values).all(), f"invalid native field {name}")
            result = fields.setdefault(name, np.empty((len(seen),) + values.shape[1:]))
            np.testing.assert_array_equal(result[ids[seen[ids]]], values[seen[ids]])
            result[ids] = values
        seen[ids] = True
    require(seen.all() and np.array_equal(vtk.cell_keys(np.concatenate(cells)), vtk.cell_keys(domain["cells"])),
            "incomplete or altered official volume mesh")
    return fields


def recorded_steps(raw, lock):
    reports, records = [], {}
    for line in raw.file("solver.stdout").read_text(encoding="utf-8").splitlines():
        if line.startswith("solver_report "):
            reports.append(dict(token.split("=", 1) for token in line.split()[1:]))
        if line.startswith("fsi_step="):
            item = dict(token.split("=", 1) for token in line.split())
            step = int(item["fsi_step"])
            require(step not in records and len(reports) == 1, "ambiguous accepted-step/solver record")
            report = reports.pop()
            gate(int(report["snes_reason"]) > 0 and int(report["ksp_reason"]) > 0,
                 f"step {step}: native solver recorded a failure")
            require(int(report["ranks"]) == lock["ranks"] and int(report["dofs"]) == COUNTS["free_rows"],
                    "solver row count or rank allocation changed")
            n = int(item["snes_iterations"])
            require(n > 0 and n == int(report["linear_started"]) == int(report["linear_completed"]),
                    f"step {step}: failed or unaccounted Newton correction")
            require(close(float(item["time"]), step * lock["dt"])
                    and close(float(item["accepted_dt"]), lock["dt"], 1e-17),
                    f"step {step}: unexpected timestep")
            records[step] = n
    require(not reports and list(records) == list(range(lock["first_step"], lock["last_step"] + 1)),
            "log does not cover the complete ordered stage")
    return records


def correction_factor(before, after, delta, update):
    """Reconstruct the signed, possibly damped, SNES correction (QUAL-01)."""
    require(delta.ndim == 1 and delta.size and all(
        x.shape == delta.shape and np.isfinite(x).all() for x in (before, after, delta, update)),
        "invalid Newton update vectors")
    magnitude = np.abs(delta)
    require(magnitude.any(), "missing Newton update")
    raw = np.array_equal(update, delta)
    rounding = 16 * np.finfo(float).eps
    with np.errstate(over="raise", invalid="raise"):
        if not raw:
            # The scaled monitor is independent of cancellation in x - x_next.
            pivot = int(np.argmax(magnitude))
            factor = float(update[pivot] / delta[pivot])
        elif np.array_equal(before - delta, after):
            # A completely invisible update does not establish a full step.
            require(np.any(before != after), "Newton damping is unobservable")
            factor = 1.
        else:
            # Prefer the best resolved change, even for a small correction.
            scale = np.maximum(np.abs(before), np.abs(after))
            changed = (before != after) & (magnitude > 0)
            gate(changed.any(), "no resolvable signed Newton change")
            score = np.divide(magnitude, np.maximum(scale, magnitude),
                              out=np.zeros_like(delta), where=changed)
            pivot = int(np.argmax(score))
            factor = float((before[pivot] - after[pivot]) / delta[pivot])
        gate(math.isfinite(factor) and 0 < factor <= 1 + rounding,
             "invalid Newton damping factor")
        scaled = factor * delta
        bound = rounding*np.abs(before) + rounding*magnitude + rounding*np.abs(after)
        gate(np.all(np.abs(before - scaled - after) <= bound)
             and (raw or np.all(np.abs(update - scaled) <= rounding*magnitude)),
             "correction does not explain the signed state change and SNES update")
    return factor


def step_equations(weak, direct, raw, entry, settings, count, step, prefix, free_map, history, metrics):
    from fsi_external import return_ratio

    captures = entry["corrections"]
    require(len(captures) == count, f"step {step}: missing actual returned corrections")
    n = COUNTS["free_rows"]
    residuals = direct.read_history(raw.file(entry["snes_residual"]), n, count + 1)
    states = direct.read_history(raw.file(entry["snes_state"]), n, count + 1)
    updates = direct.read_history(raw.file(entry["snes_update"]), n, count + 1)
    require(np.shape(residuals) == np.shape(states) == np.shape(updates) == (count + 1, n)
            and np.isfinite(updates).all()
            and np.isfinite(residuals).all() and np.isfinite(states).all(),
            f"step {step}: invalid raw SNES trajectory")
    for index, correction in enumerate(captures, 1):
        require(Path(correction["capture"]).name == f"{prefix}.step-{step}.attempt-1.solve-{index}.petsc",
                f"step {step}: capture does not fix step, attempt and solve ordinal")
        # Never associate an earlier row with a later rejected state binding.
        for key in tuple(metrics):
            if key.startswith("weak_"):
                del metrics[key]
        metrics.update(weak_step=step, weak_correction=index)

        def bind(data, vectors):
            state, rhs, delta, _ = vectors
            require(np.array_equal(data["free_row"], free_map) and
                    all(np.array_equal(data[key], values) for key, values in history.items()),
                    "frozen row map, mesh or predecessor differs from authenticated inputs")
            require(np.array_equal(state, states[index-1]) and np.array_equal(rhs, residuals[index-1]),
                    f"step {step}: frozen state or RHS differs from the actual SNES record")
            factor = correction_factor(state, states[index], delta, updates[index])
            metrics["weak_factor"] = factor
            metrics["min_step_factor"] = min(factor, metrics.get("min_step_factor", 1.))

        data, (_, rhs, _, action) = independent_equations(
            weak, raw, correction, settings, metrics, bind=bind)
        gate(return_ratio(np.linalg.norm(action - rhs), np.linalg.norm(rhs)) <= 1,
             f"step {step}: actual KSP return violates the original equation gate")
    check_snes_rms(residuals[0], residuals[-1], data["representative"][:, 1], step, metrics)
    physics = weak.weak.Physics(**settings["physics"])
    protocol = weak.Protocol(**settings["protocol"])
    batches = weak.make_batches(data, states[-1], physics, 4096)
    endpoint_residual(weak, batches, residuals[-1], protocol, metrics, data["representative"])
    metrics["raw_snes_rms_steps"] = metrics.get("raw_snes_rms_steps", 0) + 1
    return states[-1], data["representative"]


def endpoint_residual(weak, batches, captured, protocol, metrics=None, representatives=None):
    """Reassemble the accepted SNES residual independently, including boundary rows."""
    result = np.zeros_like(captured)
    scale = np.zeros_like(captured)
    for batch in batches:
        for _, cols, term in batch.apply(batch.local, split=True):
            weak.scatter(result, batch.test[:, :, cols], term)
            weak.scatter(scale, batch.test[:, :, cols], abs(term))
    require(np.isfinite(result).all() and np.isfinite(scale).all(), "nonfinite terminal weak form")
    error = result - protocol.rhs_sign * captured
    limits = protocol.residual_atol + protocol.residual_rtol * scale
    ratios = abs(error) / limits
    require(np.isfinite(limits).all() and np.isfinite(ratios).all(), "invalid endpoint ratios")
    row = int(np.argmax(ratios))
    ratio = float(ratios[row])
    if metrics is not None and ratio >= metrics.get("max_endpoint_row_ratio", 0.):
        node, slot = representatives[row]
        metrics.update(max_endpoint_row_ratio=ratio, endpoint_row=row, endpoint_node=int(node),
                       endpoint_slot=int(slot), endpoint_signed_error=float(error[row]),
                       endpoint_limit=float(limits[row]), endpoint_step=metrics["weak_step"])
    gate(ratio <= 1, f"accepted residual differs from independent weak form at row {row}")
    return ratio


def check_snes_rms(initial_residual, final_residual, slots, step, metrics):
    for name, begin, end, expected in BLOCKS:
        rows = (slots >= begin) & (slots < end)
        require(np.count_nonzero(rows) == expected, f"unexpected {name} free-row count")
        initial = float(np.linalg.norm(initial_residual[rows]) / math.sqrt(expected))
        final = float(np.linalg.norm(final_residual[rows]) / math.sqrt(expected))
        require(math.isfinite(initial) and math.isfinite(final), f"step {step}: invalid {name} RMS")
        ratio = final / (1e-12 + 1e-8 * initial)
        metrics[f"last_{name}_initial_rms"] = initial
        metrics[f"last_{name}_final_rms"] = final
        metrics["max_field_rms_ratio"] = max(ratio, metrics.get("max_field_rms_ratio", 0.0))
        gate(ratio <= 1, f"step {step}: {name} raw SNES RMS violates the original limit")


def check_endpoint_state(old, new, representatives, state, step):
    reps = tuple(representatives.T)
    # The accepted endpoint is the rounded output of the forward alpha map.
    # Inverting it can lose digits when the recovered stage is near zero.
    previous = old[reps]
    expected = previous + (state - previous) / (2/3)
    np.testing.assert_allclose(new[reps], expected, rtol=2e-15, atol=1e-18,
                               err_msg=f"step {step}: SNES stage does not match the accepted checkpoint")


def self_contained_datasets(file, keys):
    import h5py

    for key in keys:
        require(isinstance(file.get(key, getlink=True), h5py.HardLink),
                f"missing or linked HDF5 dataset: {key}")
        data = file[key]
        require(isinstance(data, h5py.Dataset) and not data.is_virtual and not data.external,
                f"HDF5 dataset is not stored in the sealed shard: {key}")


def read_partition(assets, name, ranks, width):
    import h5py

    partition = []
    owner_of = np.full(width, -1, dtype=int)
    owned_count = np.zeros(width, dtype=int)
    for rank in range(ranks):
        with h5py.File(assets.file(f"{name}/rank_{rank}.h5"), "r") as file:
            self_contained_datasets(file, ("node_ids", "owners"))
            ids, owners = file["node_ids"][()], file["owners"][()]
        require(ids.ndim == 1 and ids.shape == owners.shape and ids.dtype.kind in "iu"
                and owners.dtype.kind in "iu" and np.all((ids > 0) & (ids <= width))
                and np.all((owners >= 0) & (owners < ranks)) and len(np.unique(ids)) == len(ids),
                f"partition rank {rank}: invalid node/owner roster")
        ids = ids.astype(int) - 1
        require(np.all((owner_of[ids] == -1) | (owner_of[ids] == owners)),
                f"partition rank {rank}: conflicting owners")
        owner_of[ids] = owners
        owned_count[ids] += owners == rank
        partition.append((ids, owners))
    require(np.all(owned_count == 1), "partition lacks exactly one owner copy per node")
    return partition


def check_reduced(partition, free_map, physical, saved, rows):
    """The official conforming layout has owned roots followed by sorted unique ghosts."""
    require(free_map.shape == physical.shape and free_map.dtype.kind == "i"
            and np.all((free_map >= -1) & (free_map < rows)), "invalid reduced row map")
    roots = free_map.copy()
    # Interface slots for fluid velocity and ALE displacement alias wall velocity.
    for column in range(3):
        for start in (0, 4):
            alias = roots[:, start + column] == roots[:, 7 + column]
            roots[alias, start + column] = -1
    nodes, slots = np.where(roots >= 0)
    order = np.argsort(roots[nodes, slots])
    require(np.array_equal(roots[nodes[order], slots[order]], np.arange(rows)),
            "expected a unique representative for every reduced root")
    endpoint = physical[nodes[order], slots[order]]
    offset = 0
    require(len(saved) == len(partition), "incomplete reduced checkpoint")
    for rank, (ids, owners) in enumerate(partition):
        owned = roots[ids[owners == rank]].ravel()
        owned = owned[owned >= 0]
        require(np.array_equal(owned, np.arange(offset, offset + len(owned))),
                f"rank {rank}: unexpected reduced ownership order")
        offset += len(owned)
        remote = free_map[ids[owners != rank]]
        ghost = np.unique(remote[remote >= 0])
        expected = endpoint[np.concatenate((owned, ghost))]
        actual = saved[rank]
        require(actual.dtype == np.dtype("<f8") and actual.shape == expected.shape,
                f"rank {rank}: invalid reduced checkpoint shape")
        gate(np.array_equal(actual, expected), f"rank {rank}: reduced endpoint or ghost differs")
    require(offset == rows, "incomplete reduced ownership")


def checkpoint(artifacts, name, partition, mesh, fields, ranks, step, dt, free_map):
    """Authenticate all HDF5 shards and bind their physical/history values to the endpoint."""
    import h5py

    fmt = "EONSim_checkpoint_v3"
    if re.fullmatch(r"generation_[0-9]+", Path(name).name):
        prefix = name + "/"
    else:
        stamp, generation = artifacts.file(name + "/current").read_text(encoding="utf-8").split()
        require(stamp == fmt and re.fullmatch(r"generation_[0-9]+", generation), "unsupported checkpoint pointer")
        prefix = f"{name}/{generation}/"
    version, shards, clock_step, clock, next_dt = artifacts.file(prefix + "manifest").read_text().split()
    require(version == fmt and int(shards) == ranks and int(clock_step) == step
            and close(float(clock), step * dt) and close(float(next_dt), dt, 1e-17),
            f"step {step}: checkpoint clock differs from the fixed-step window")
    width = len(mesh["lumen"]["from_joined"])
    joined = {key: np.full((width, columns), np.nan) for key, columns in
              (("previous", 10), ("solid_displacement", 3), ("solid_acceleration", 3),
               ("mesh_velocity", 3), ("mesh_acceleration", 3), ("fluid_rate", 3))}
    saved, ghosts = [], []
    for rank in range(ranks):
        part = partition[rank]
        ids, owners = part
        with h5py.File(artifacts.file(prefix + f"state_rank{rank}.h5"), "r") as data:
            keys = {"metadata", "clock", "physical", "reduced", "rigid", "time_metadata",
                    "solid_displacement", "solid_acceleration", "mesh_velocity", "mesh_acceleration", "fluid_rate"}
            self_contained_datasets(data, keys)
            meta = data["metadata"][()]
            require(meta.shape == (9,) and tuple(meta[:3]) == (3, rank, ranks) and int(meta[8]) == step
                    and int(meta[3]) == np.count_nonzero(owners == rank) and int(meta[5]) == width
                    and int(meta[7]) != 0 and np.array_equal(data["clock"][()], [float(clock), float(next_dt)]),
                    f"checkpoint rank {rank}: inconsistent metadata")
            require(np.array_equal(data["time_metadata"][()], [1, 0])
                    and np.isfinite(data["reduced"][()]).all() and data["reduced"].size > 0
                    and data["rigid"].size == 2 and np.isfinite(data["rigid"][()]).all(),
                    f"checkpoint rank {rank}: invalid accepted state")
            saved.append(data["reduced"][()])
            for key, values in joined.items():
                raw = data["physical" if key == "previous" else key][()]
                require(raw.dtype == np.dtype("<f8") and raw.size == len(ids) * values.shape[1]
                        and np.isfinite(raw).all(), f"checkpoint rank {rank}: invalid {key}")
                owned = owners == rank
                local = raw.reshape(len(ids), -1)
                values[ids[owned]] = local[owned]
                ghosts.append((rank, key, ids[~owned], local[~owned]))
    for rank, key, ids, values in ghosts:
        gate(np.array_equal(values, joined[key][ids]), f"rank {rank}: checkpoint {key} ghosts differ from owners")
    require(all(np.isfinite(value).all() for value in joined.values()), "checkpoint owned nodal state is incomplete")
    physical = joined["previous"]
    check_reduced(partition, free_map, physical, saved, COUNTS["free_rows"])
    for domain, key, value in [
        ("lumen", "velocity", physical[:, :3]), ("lumen", "pressure", physical[:, 3]),
        ("lumen", "mesh_displacement", physical[:, 4:7]), ("lumen", "mesh_velocity", joined["mesh_velocity"]),
        ("lumen", "fluid_algorithmic_acceleration", joined["fluid_rate"]),
        ("lumen", "mesh_algorithmic_acceleration", joined["mesh_acceleration"]),
        ("wall", "velocity", physical[:, 7:10]), ("wall", "displacement", joined["solid_displacement"]),
        ("wall", "algorithmic_acceleration", joined["solid_acceleration"]),
    ]:
        lookup = mesh[domain]["from_joined"]
        good = lookup >= 0
        np.testing.assert_array_equal(fields[domain][key][lookup[good]], value[good], err_msg=f"checkpoint {key}")
    return joined


# No mass acceptance limits have yet been approved for the official deck.
# A candidate's own spec must never be able to authorize a looser threshold.
BOUNDARY = ("lumen_inlet", "lumen_outlet", "lumen_wall")


def mass_limits(lock, config):
    key = (lock["protocol"], lock["yaml_sha256"], lock["dt"])
    registered = MASS_LIMITS.get(key)
    require(registered is not None and set(registered) == {"mass_interval_abs", "stage_flux_abs", "sweep_abs"}
            and all(type(value) in (float, int) and math.isfinite(value) and value > 0
                    and type(config.get(k)) in (float, int) and config[k] == value
                    for k, value in registered.items()),
            "missing or inconsistent pre-registered interval, stage and geometric limits")
    return registered


def boundary_cover(cells, faces):
    """Every exterior triangle belongs to exactly one of the three flux sets."""
    sides = cells[:, ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))].reshape(-1, 3)
    tri, counts = np.unique(np.sort(sides, axis=1), axis=0, return_counts=True)
    require({k for k in faces if k.startswith("lumen_")} == set(BOUNDARY), "wrong lumen face sets")
    boundary = np.vstack([faces[k]["triangles"] for k in BOUNDARY])
    distinct = np.unique(np.sort(boundary, axis=1), axis=0)
    require(counts.max() <= 2 and len(boundary) == len(distinct)
            and np.array_equal(distinct, tri[counts == 1]), "overlapping or incomplete lumen boundary")


def balance(geometry, velocity, cells, faces, records, change, metrics):
    """Stage flux (L^3/T), geometric closure and interval defect (L^3)."""
    relative, sweeps, fluxes = [], [], []
    for label in BOUNDARY:
        triangles = faces[label]["triangles"]
        a, b, c = geometry[triangles].transpose(1, 0, 2)
        area = .5 * np.cross(b - a, c - a)
        q = float(np.sum(velocity[triangles].mean(axis=1) * area))
        rec = records[label]
        relative.append(rec["interval_relative_fluid_volume"])
        sweeps.append(rec["interval_mesh_sweep"])
        fluxes.append(q)
        metrics["last_stage_" + label] = q
        metrics["last_interval_" + label] = relative[-1]
        metrics["last_endpoint_" + label] = rec["outward_velocity_flux"]
    vertices = geometry[cells]
    edges = vertices[:, 1:] - vertices[:, :1]
    values = velocity[cells]
    grad = np.linalg.solve(edges, values[:, 1:] - values[:, :1])
    div = float(np.sum(np.abs(np.linalg.det(edges)) * np.trace(grad, axis1=1, axis2=2)) / 6)
    stage = math.fsum(fluxes)
    sweep = math.fsum([change, *(-x for x in sweeps)])
    interval = math.fsum([change, *relative])
    metrics.update(last_stage_flux=stage, last_integrated_divergence=div,
                   last_interval_volume_change=change, last_interval_defect=interval,
                   last_geometric_defect=sweep,
                   interval_drift=metrics.get("interval_drift", 0.) + interval)
    require(all(math.isfinite(x) for x in metrics.values()), "nonfinite mass evidence")
    for key, value in (("interval_mass_defect", interval), ("stage_flux", stage),
                       ("volume_divergence", div), ("stage_gauss_gap", stage-div), ("sweep_defect", sweep)):
        metrics["max_" + key] = max(metrics.get("max_" + key, 0.), abs(value))
    return interval, stage, div, sweep


def check_index(raw, entry, step, ranks, prefix, settings):
    """Verify the producer index independently against the sealed ASYNC manifest."""
    import csv
    import tempfile
    from fsi_weak_bundle import PHYSICS, build_bundle

    files = entry["files"]
    stem = f"{prefix}.step-{step}.attempt-1"
    bundle = stem + ".npz"
    expected = {entry[key] for key in ("lumen", "wall", "snes_state", "snes_residual", "snes_update")}
    expected.update((entry["checkpoint"] + "/manifest", bundle))
    for correction in entry["corrections"]:
        require(correction["bundle"] == bundle, "correction references another history")
        expected.add(correction["capture"])
    for rank in range(ranks):
        expected.update(f"{stem}.rank-{rank}.{kind}.csv" for kind in ("nodes", "cells", "faces", "meta"))
        expected.add(f"{entry['checkpoint']}/state_rank{rank}.h5")
        expected.update(f"{entry['power_prefix']}_rank{rank}_{kind}.csv" for kind in ("terms", "sums"))
    require(set(files) == expected, "incomplete evidence index")
    for name, value in files.items():
        require(value == raw.checksums.get(name), "index disagrees with sealed manifest")
        raw.file(name)
    with tempfile.TemporaryDirectory() as directory:
        rebuilt = Path(directory).resolve() / "rebuilt.npz"
        build_bundle(raw.root, prefix, step, ranks, settings["physics"]["dt"], rebuilt)
        with np.load(rebuilt, allow_pickle=False) as source, np.load(raw.file(bundle), allow_pickle=False) as saved:
            require(set(source.files) == set(saved.files), "weak bundle inventory differs from shards")
            for key in source.files:
                require(np.array_equal(source[key], saved[key]), f"weak bundle differs from shards: {key}")
    for rank in range(ranks):
        with raw.file(f"{stem}.rank-{rank}.meta.csv").open(encoding="ascii", newline="") as stream:
            record, = csv.DictReader(stream)
        require(tuple(int(record[k]) for k in ("rank", "ranks", "step", "attempt", "previous_step"))
                == (rank, ranks, step, 1, step-1), "wrong rank, attempt or predecessor")
        require(all(math.isclose(float(record[k]), settings["physics"][k], rel_tol=0,
                                 abs_tol=1e-17 if k == "dt" else 0) for k in PHYSICS),
                "captured physical coefficients disagree with the registered weak form")


def verify_pipe(repo, raw, assets, lock, config, metrics):
    require(lock["dt"] == 1e-4 and lock["ranks"] == 32 and lock["threads"] == 1
            and lock["protocol"] == "FSI-QUAL-01" and lock["last_step"] in (1, 4, 20, 80)
            and lock["first_step"] == {1: 1, 4: 2, 20: 5, 80: 21}[lock["last_step"]],
            "unsupported official pipe_3D stage")
    fields_path = repo / TOOLS / "fsi-validation-01/field-comparison/tools"
    vtk = module(fields_path / "native_reader.py", "native_reader")
    physical = module(fields_path / "audit_native.py", "qual01_physical")
    weak = module(repo / TOOLS / "fsi-qual-01/weak-form/verify.py", "qual01_weak")
    direct = module(repo / TOOLS / "fsi-validation-01/trajectory/tools/verify_direct_step.py", "qual01_direct")

    initial = config["inputs"]
    launch = config["effective_args"]
    deck = Path(launch[launch.index("-case") + 1])
    part = Path(launch[launch.index("-partition") + 1])
    linear_prefix = Path(launch[launch.index("-linear_evidence_prefix") + 1]).name
    require((deck.is_absolute() and deck.resolve() == assets.file(initial["yaml"])) or
            (not deck.is_absolute() and sha256(raw.file(deck.as_posix())) == lock["yaml_sha256"]),
            "actual launch deck is outside the verified inputs")
    require(part.resolve() == assets.file(initial["partition"] + "/manifest.yaml").parent,
            "actual launch partition is outside the verified inputs")
    require(sha256(assets.file(initial["yaml"])) == lock["yaml_sha256"]
            and sha256(assets.file(initial["partition"] + "/manifest.yaml")) == lock["partition_sha256"],
            "deck or partition digest disagrees with the run lock")
    for name, value in lock["mesh_sha256"].items():
        require(sha256(assets.file(initial["mesh_inputs"][name])) == value, "mesh digest disagrees with the run lock")
    require(sha256(assets.file(initial["dependencies"])) == lock["dependencies"]["configuration_sha256"],
            "dependency receipt differs from the run lock")
    partition = read_partition(assets, initial["partition"], lock["ranks"], COUNTS["points"])
    enrolled = checked_inputs(vtk, assets)
    working = checked_inputs(vtk, raw)
    official = assets.root / initial["official"]
    mesh, groups, pairs, tris, areas = vtk.load_mesh(enrolled, official)
    for name in DOMAINS:
        mesh[name]["name"] = name
    faces = physical.oriented_faces(enrolled, official, mesh)
    sections = {height: physical.cut_section(mesh["lumen"]["xyz"], mesh["lumen"]["cells"], height)
                for height in (1, 5, 9)}
    with np.load(assets.file(initial["rows_and_mesh"]), allow_pickle=False) as bundle:
        require(set(bundle.files) == {"free_row", "xyz", "fluid_tets", "solid_tets", "pressure_faces",
                                     "pressure_parent"}, "invalid authenticated canonical row/topology arrays")
        topology = {key: bundle[key] for key in bundle.files if key != "free_row"}
        free_map = bundle["free_row"]
    thresholds = config["cross_max_relative_l2"]
    require(set(thresholds) == SIX and all(0 < limit < 1 for limit in thresholds.values()), "bad cross-code benchmark")
    limits = mass_limits(lock, config)
    boundary_cover(mesh["lumen"]["cells"], faces)
    taken = recorded_steps(raw, lock)
    index = read(raw.file("audit-index.json"))
    require(set(index) == {str(step) for step in taken}, "raw audit index does not cover the stage")
    require(set(config["reference_steps"]) == set(index), "reference does not cover every endpoint")
    wall_rows = groups["interface_all"]
    dt, ranks = lock["dt"], lock["ranks"]
    width = COUNTS["points"]
    previous = None
    history = {key: np.zeros((width, 10 if key == "previous" else 3))
               for key in ("previous", *weak.RATES)}
    if lock["first_step"] > 1:
        parent, old = config["_restart"]
        prior_step = lock["first_step"] - 1
        previous_inputs = checked_inputs(vtk, parent)
        previous = {name: snapshot(vtk, previous_inputs, parent.file(old[name]), mesh[name], ranks)
                    for name in DOMAINS}
        history = checkpoint(parent, old["checkpoint"], partition, mesh, previous, ranks, prior_step, dt, free_map)
        require(launch.count("-restart") == 1 and Path(launch[launch.index("-restart") + 1]) ==
                parent.root / old["checkpoint"], "verified predecessor differs from the restart argument")
    else:
        require("-restart" not in config["effective_args"], "cold stage had a restart argument")

    for step, count in taken.items():
        entry, ref = index[str(step)], config["reference_steps"][str(step)]
        settings = read(assets.file(ref["weak_settings"]))
        check_index(raw, entry, step, ranks, linear_prefix, settings)
        require(settings["expected_counts"] == COUNTS, "weak-form topology coverage differs")
        current = {name: snapshot(vtk, working, raw.file(entry[name]), mesh[name], ranks) for name in DOMAINS}
        native_ref = {name: snapshot(vtk, enrolled, assets.file(ref[name]), mesh[name], ranks) for name in DOMAINS}
        for domain, keys in DOMAINS.items():
            for key in keys:
                v, r = current[domain][key], native_ref[domain][key]
                ratio = float(np.linalg.norm(v - r) / (1e-12 * np.sqrt(r.size) + 1e-8 * np.linalg.norm(r)))
                gate(math.isfinite(ratio) and ratio <= 1, f"step {step}: {domain}.{key} native nodal limit failed")
                metrics["max_nine_field_ratio"] = max(metrics.get("max_nine_field_ratio", 0.0), ratio)
        sv = vtk.sv_snapshot(enrolled, assets.file(ref["svfsi"]), mesh)
        require(Path(ref["svfsi"]).name == f"result_{step:03d}.vtu",
                f"step {step}: official reference VTU does not identify the intended endpoint")
        six = physical.error_metrics(sv, current, mesh, tris, areas, wall_rows, pairs)
        require(set(six) == SIX, "incomplete cross-code field roster")
        for key, result in six.items():
            value, scale = result["relative_l2"], thresholds[key]
            measure = float(areas.sum() if key == "interface_motion" else
                            mesh["lumen" if key.startswith(("fluid_", "ale_")) else "wall"]["weights"].sum())
            if result["reference_l2"] / math.sqrt(measure) < 1e-4:
                gate(result["absolute_rms"] <= max(1e-12, 1e-4 * scale), f"step {step}: near-zero {key} failed")
            else:
                gate(value is not None and math.isfinite(value) and value <= scale,
                     f"step {step}: {key} exceeds the registered reference benchmark")
        now = step * dt
        for name, key in (("lumen", "mesh_displacement"), ("wall", "displacement")):
            start = previous[name][key] if previous else np.zeros_like(current[name][key])
            end = current[name][key]
            minima = [vtk.jacobian(state, mesh[name])["min"] for state in (end, start + (2/3) * (end - start))]
            gate(all(math.isfinite(j) and j > 0 for j in minima), f"step {step}: invalid {name} Jacobian")
            metrics["min_jacobian"] = min(metrics.get("min_jacobian", math.inf), *minima)
        observable = physical.record(current, previous, mesh, wall_rows, pairs, faces, sections, now, now - dt)
        volume = observable["volumes"]["lumen"]["current"]
        old_displacement = previous["lumen"]["mesh_displacement"] if previous else np.zeros_like(current["lumen"]["mesh_displacement"])
        old_volume = np.abs(np.linalg.det(vtk.tetra_edges(mesh["lumen"]["xyz"] + old_displacement,
                                                          mesh["lumen"]["cells"]))).sum() / 6
        lumen = current["lumen"]
        u0 = previous["lumen"]["velocity"] if previous else np.zeros_like(lumen["velocity"])
        stage_x = mesh["lumen"]["xyz"] + old_displacement + (2/3)*(lumen["mesh_displacement"] - old_displacement)
        stage_u = u0 + (2/3)*(lumen["velocity"] - u0)
        interval, stage, div, sweep = balance(stage_x, stage_u, mesh["lumen"]["cells"], faces,
                                              observable["faces"], float(volume - old_volume), metrics)
        gate(abs(interval) <= limits["mass_interval_abs"], f"step {step}: interval closure failed")
        gate(abs(sweep) <= limits["sweep_abs"], f"step {step}: geometric closure failed")
        gate(max(abs(stage), abs(div), abs(stage-div)) <= limits["stage_flux_abs"],
             f"step {step}: stage continuity failed")
        for key in ("ale_wall_displacement_jump_max", "fluid_wall_velocity_jump_max", "ale_wall_velocity_jump_max"):
            gate(observable["interface"][key] == 0, f"step {step}: {key}")
        power(repo, raw, assets, {"candidate": entry["power_prefix"], "reference": ref["power_prefix"]},
              ranks, step, now, dt, metrics)
        state, representatives = step_equations(weak, direct, raw, entry, settings, count, step,
                                                linear_prefix, free_map, {**topology, **history}, metrics)
        new_history = checkpoint(raw, entry["checkpoint"], partition, mesh, current, ranks, step, dt, free_map)
        check_endpoint_state(history["previous"], new_history["previous"], representatives, state, step)
        previous, history = current, new_history
        metrics["steps_checked"] = metrics.get("steps_checked", 0) + 1
    endpoint = Path(launch[launch.index("-checkpoint") + 1])
    relative = endpoint.relative_to(raw.root).as_posix() if endpoint.is_absolute() else endpoint.as_posix()
    stamp, generation = raw.file(relative + "/current").read_text(encoding="utf-8").split()
    require(stamp == "EONSim_checkpoint_v3" and re.fullmatch(r"generation_[0-9]+", generation)
            and entry["checkpoint"] in {relative, f"{relative}/{generation}"},
            "release pointer does not name the independently verified endpoint")
    require(metrics["steps_checked"] == len(taken) == metrics["raw_snes_rms_steps"],
            "incomplete endpoint coverage")
