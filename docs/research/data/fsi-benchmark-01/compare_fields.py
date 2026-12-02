"""Compare registered, normalized FSI-BENCHMARK-01 snapshots on P1 meshes."""

from __future__ import annotations

import argparse
from contextlib import contextmanager, ExitStack
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import sys
import zipfile

import numpy as np


SCHEMA_VERSION = 1
MESH_WIDTHS = {"fluid": 4, "wall": 4, "interface": 3}
FIELD_DOMAINS = {
    "fluid_velocity": "fluid",
    "fluid_pressure": "fluid",
    "wall_velocity": "wall",
    "wall_displacement": "wall",
    "ale_displacement": "fluid",
    "interface_motion": "interface",
    "interface_traction": "interface",
    "interface_force": "interface",
}
OPTIONAL_FIELDS = ("interface_traction", "interface_force")
REQUIRED_FIELDS = set(FIELD_DOMAINS) - set(OPTIONAL_FIELDS)
CELL_BATCH_SIZE = 65536
NPZ_READ_ERRORS = (ValueError, OSError, EOFError, zipfile.BadZipFile)


class ComparisonError(ValueError):
    """The inputs cannot produce a valid comparison report."""


@dataclass
class Mesh:
    ids: np.ndarray
    order: np.ndarray
    xyz: np.ndarray
    cells: np.ndarray


@dataclass
class Run:
    arrays: np.lib.npyio.NpzFile
    metadata: dict
    sha256: str
    times: np.ndarray
    meshes: dict[str, Mesh]


@dataclass
class Probe:
    nodes: np.ndarray
    weights: np.ndarray
    report: dict


def _unique_json_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ComparisonError(f"Duplicate JSON key {key!r}")
        result[key] = value
    return result


def _object_keys(value, expected, label):
    if not isinstance(value, dict):
        raise ComparisonError(f"{label} must be an object")
    missing, extra = set(expected) - value.keys(), value.keys() - set(expected)
    if missing or extra:
        raise ComparisonError(f"{label}: missing keys {sorted(missing)}, unexpected keys {sorted(extra)}")


def _strings(value, keys, label):
    _object_keys(value, keys, label)
    for key, entry in value.items():
        if not isinstance(entry, str) or not entry.strip():
            raise ComparisonError(f"{label}.{key} must be a nonempty string")


def _metadata(arrays):
    if "metadata" not in arrays:
        raise ComparisonError("Missing metadata array")
    raw = arrays["metadata"]
    if raw.shape != () or raw.dtype.kind != "U":
        raise ComparisonError("metadata must be a scalar Unicode JSON string")
    metadata = json.loads(raw.item(), object_pairs_hook=_unique_json_keys)
    _object_keys(metadata, {"schema_version", "source", "registration", "meshes", "fields"}, "metadata")
    version = metadata["schema_version"]
    if type(version) is not int or version != SCHEMA_VERSION:
        raise ComparisonError(f"Unsupported schema_version {version!r}")
    _strings(metadata["source"], {"run_id", "audit_id"}, "source")
    _strings(
        metadata["registration"],
        {"coordinate_frame", "coordinate_unit", "reference_configuration", "time_origin", "time_unit"},
        "registration",
    )
    _object_keys(metadata["meshes"], MESH_WIDTHS, "meshes")
    for domain, mesh in metadata["meshes"].items():
        _strings(mesh, {"node_id_namespace", "original_topology_id"}, f"meshes.{domain}")

    fields = metadata["fields"]
    if not isinstance(fields, dict):
        raise ComparisonError("fields must be an object")
    _object_keys(fields, REQUIRED_FIELDS | (fields.keys() & set(OPTIONAL_FIELDS)), "fields")
    for field, details in fields.items():
        keys = {"unit", "definition"}
        if field == "fluid_pressure":
            keys.add("gauge")
        if field in OPTIONAL_FIELDS:
            keys.update({"surface_configuration", "sign_convention"})
        _strings(details, keys, f"fields.{field}")
        if field in OPTIONAL_FIELDS and details["surface_configuration"] not in {"reference", "current"}:
            raise ComparisonError(f"fields.{field}.surface_configuration must be reference or current")
    return metadata


def _real_array(arrays, key, shape):
    values = arrays[key]
    if values.dtype.kind != "f" or values.dtype.itemsize not in (4, 8):
        raise ComparisonError(f"{key} must contain float32 or float64 values")
    if values.ndim != len(shape) or any(
        size is not None and actual != size for actual, size in zip(values.shape, shape)
    ):
        raise ComparisonError(f"{key} has shape {values.shape}; expected {shape}")
    return values


def _finite(values, label):
    if not np.isfinite(values).all():
        raise ComparisonError(f"{label} contains nonfinite values")


def _id_array(values, label):
    if values.dtype.kind not in "iu" or (
        values.dtype.kind == "u" and values.size and int(values.max()) > np.iinfo(np.int64).max
    ):
        raise ComparisonError(f"{label} must contain integers representable as signed 64-bit IDs")
    return values.astype(np.int64, copy=False)


def _node_indices(ids, requested, label):
    indices = np.searchsorted(ids, requested)
    if np.any(indices == len(ids)) or np.any(ids[indices] != requested):
        raise ComparisonError(f"{label} contains unknown stable node IDs")
    return indices


def _mesh(arrays, domain, width):
    node_key = f"{domain}_node_ids"
    cell_key = f"{domain}_cells"
    xyz_key = f"{domain}_reference_xyz"
    ids = _id_array(arrays[node_key], node_key)
    if ids.ndim != 1 or ids.size == 0:
        raise ComparisonError(f"{node_key} must be a nonempty vector")
    order = np.argsort(ids)
    ids = ids[order]
    if np.any(ids[1:] == ids[:-1]):
        raise ComparisonError(f"{node_key} contains duplicate stable node IDs")
    xyz = _real_array(arrays, xyz_key, (len(ids), 3))[order].astype(np.float64, copy=False)
    _finite(xyz, xyz_key)

    cells = _id_array(arrays[cell_key], cell_key)
    if cells.ndim != 2 or cells.shape[1] != width or len(cells) == 0:
        raise ComparisonError(f"{cell_key} must be a nonempty array with {width} node IDs per cell")
    cells = np.sort(_node_indices(ids, cells, cell_key), axis=1)
    if np.any(cells[:, 1:] == cells[:, :-1]):
        raise ComparisonError(f"{cell_key} contains a cell with repeated vertices")
    cells = cells[np.lexsort(cells.T[::-1])]
    if np.any(np.all(cells[1:] == cells[:-1], axis=1)):
        raise ComparisonError(f"{cell_key} contains duplicate cells")
    used = np.zeros(len(ids), dtype=bool)
    used[cells] = True
    if not used.all():
        raise ComparisonError(f"{node_key} contains nodes outside the {cell_key} topology")
    return Mesh(ids, order, xyz, cells)


@contextmanager
def _open_run(path, role):
    with ExitStack() as stack:
        try:
            handle = stack.enter_context(open(path, "rb"))
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
            handle.seek(0)
            arrays = np.load(handle, allow_pickle=False)
            if not isinstance(arrays, np.lib.npyio.NpzFile):
                raise ComparisonError("Expected a normalized NPZ archive")
            stack.enter_context(arrays)
            members = arrays.zip.namelist()
            if len(members) != len(set(members)):
                raise ComparisonError("Duplicate NPZ entries")
            metadata = _metadata(arrays)
            expected = {"metadata", "times"}
            expected.update(f"field_{field}" for field in metadata["fields"])
            for domain in MESH_WIDTHS:
                expected.update(f"{domain}_{key}" for key in ("node_ids", "reference_xyz", "cells"))
            missing, extra = expected - set(arrays.files), set(arrays.files) - expected
            if missing or extra:
                raise ComparisonError(f"NPZ arrays: missing {sorted(missing)}, unexpected {sorted(extra)}")
            if set(members) != {f"{key}.npy" for key in expected}:
                raise ComparisonError("NPZ entries must be unique .npy members")
            times = _real_array(arrays, "times", (None,)).astype(np.float64, copy=False)
            _finite(times, "times")
            if times.size == 0 or np.any(times[1:] <= times[:-1]):
                raise ComparisonError("times must be nonempty and strictly increasing")
            meshes = {domain: _mesh(arrays, domain, width) for domain, width in MESH_WIDTHS.items()}
        except NPZ_READ_ERRORS as exc:
            raise ComparisonError(f"{role} ({path}): {exc}") from exc
        yield Run(arrays, metadata, digest, times, meshes)


def _check_pair(reference, candidate):
    for key, value in reference.metadata["registration"].items():
        if value != candidate.metadata["registration"][key]:
            raise ComparisonError(f"Registration mismatch: {key}")
    if not np.array_equal(reference.times, candidate.times):
        raise ComparisonError("Timestamps must match exactly in number, value and order")
    for domain in MESH_WIDTHS:
        for key, value in reference.metadata["meshes"][domain].items():
            if value != candidate.metadata["meshes"][domain][key]:
                raise ComparisonError(f"{domain} mesh registration mismatch: {key}")
        ref_mesh, cand_mesh = reference.meshes[domain], candidate.meshes[domain]
        if not np.array_equal(ref_mesh.ids, cand_mesh.ids):
            raise ComparisonError(f"{domain} stable node ID sets differ")
        if not np.array_equal(ref_mesh.cells, cand_mesh.cells):
            raise ComparisonError(f"{domain} topology mismatch in stable-ID connectivity")
        different = np.flatnonzero(np.any(ref_mesh.xyz != cand_mesh.xyz, axis=1))
        if different.size:
            raise ComparisonError(f"{domain} reference coordinates differ for node ID {ref_mesh.ids[different[0]]}")

    ref_fields, cand_fields = reference.metadata["fields"], candidate.metadata["fields"]
    if ref_fields.keys() != cand_fields.keys():
        names = sorted(ref_fields.keys() ^ cand_fields.keys())
        raise ComparisonError(f"Fields supplied by only one run: {names}")
    for field, details in ref_fields.items():
        for key, value in details.items():
            if value != cand_fields[field][key]:
                raise ComparisonError(f"{field} metadata mismatch: {key}")


@dataclass
class P1Mass:
    cells: np.ndarray
    measure: float
    weights: np.ndarray

    @classmethod
    def from_mesh(cls, mesh, domain):
        cells = mesh.cells
        measures = np.empty(len(cells))
        try:
            for start in range(0, len(cells), CELL_BATCH_SIZE):
                batch = slice(start, start + CELL_BATCH_SIZE)
                vertices = mesh.xyz[cells[batch]]
                edges = vertices[:, 1:] - vertices[:, :1]
                cross = np.cross(edges[:, 0], edges[:, 1])
                if cells.shape[1] == 4:
                    measures[batch] = np.abs(np.einsum("ij,ij->i", cross, edges[:, 2])) / 6.0
                else:
                    measures[batch] = np.hypot.reduce(cross, axis=1) / 2.0
            if np.any(measures <= 0.0) or not np.isfinite(measures).all():
                raise ComparisonError(f"{domain} has a degenerate or nonrepresentable cell measure")
            total = float(measures.sum())
            weights = measures / total
            if np.any(weights == 0.0):
                raise ComparisonError(f"{domain} has a nonrepresentable normalized cell measure")
        except FloatingPointError as exc:
            raise ComparisonError(f"{domain} cell measures exceed float64 arithmetic range") from exc
        return cls(cells, total, weights)

    def norms(self, values):
        scale = float(np.max(np.abs(values)))
        if scale == 0.0:
            return 0.0, 0.0

        def contributions():
            for start in range(0, len(self.cells), CELL_BATCH_SIZE):
                batch = slice(start, start + CELL_BATCH_SIZE)
                local = values[self.cells[batch]] / scale
                sums = local.sum(axis=1)
                energy = np.einsum("eic,eic->e", local, local) + np.einsum("ec,ec->e", sums, sums)
                yield float(np.dot(self.weights[batch], energy))

        width = self.cells.shape[1]
        rms = scale * math.sqrt(math.fsum(contributions()) / (width * (width + 1)))
        l2 = rms * math.sqrt(self.measure)
        if rms <= 0.0 or l2 <= 0.0 or not (math.isfinite(rms) and math.isfinite(l2)):
            raise ComparisonError("Nonzero P1 norm outside float64 arithmetic range")
        return l2, rms


def _relative_error(error, reference):
    if reference == 0.0:
        status = "zero_reference_zero_error" if error == 0.0 else "zero_reference_nonzero_error"
        return {"relative_l2": None, "relative_l2_status": status}
    relative = error / reference
    if not math.isfinite(relative) or (error > 0.0 and relative == 0.0):
        raise ComparisonError("Relative L2 outside float64 arithmetic range")
    return {"relative_l2": relative, "relative_l2_status": "defined"}


def _probes(path, reference):
    if path is None:
        return {}
    try:
        with open(path, "rb") as handle:
            entries = json.load(handle, object_pairs_hook=_unique_json_keys)
    except (ValueError, OSError) as exc:
        raise ComparisonError(f"Invalid probe file ({path}): {exc}") from exc
    if not isinstance(entries, list):
        raise ComparisonError("Probe file must contain a JSON list")
    probes = {}
    names = set()
    for entry in entries:
        base = {"name", "field"}
        is_node = isinstance(entry, dict) and "node_id" in entry
        _object_keys(entry, base | ({"node_id"} if is_node else {"cell_node_ids", "barycentric"}), "probe")
        _strings({key: entry[key] for key in base}, base, "probe")
        name, field = entry["name"], entry["field"]
        if name in names:
            raise ComparisonError(f"Duplicate probe name {name!r}")
        names.add(name)
        if field == "interface_force" or field not in reference.metadata["fields"]:
            raise ComparisonError(f"Probe {name!r} requires a supplied nodal field; got {field!r}")
        mesh = reference.meshes[FIELD_DOMAINS[field]]
        requested = [entry["node_id"]] if is_node else entry["cell_node_ids"]
        width = 1 if is_node else mesh.cells.shape[1]
        if not isinstance(requested, list) or len(requested) != width or any(
            type(node) is not int or not -(2**63) <= node < 2**63 for node in requested
        ):
            raise ComparisonError(f"Probe {name!r} needs {width} signed 64-bit integer node IDs")
        nodes = _node_indices(mesh.ids, np.asarray(requested, dtype=np.int64), f"Probe {name!r}")
        weights = np.array([1.0])
        if not is_node:
            if not np.any(np.all(mesh.cells == np.sort(nodes), axis=1)):
                raise ComparisonError(f"Probe {name!r} cell is absent from {FIELD_DOMAINS[field]} topology")
            barycentric = entry["barycentric"]
            if not isinstance(barycentric, list) or len(barycentric) != width or any(
                type(value) not in (int, float) or not 0.0 <= value <= 1.0 for value in barycentric
            ):
                raise ComparisonError(f"Probe {name!r} needs {width} barycentric weights in [0, 1]")
            total = math.fsum(barycentric)
            if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=1e-12):
                raise ComparisonError(f"Probe {name!r} barycentric weights must sum to one")
            weights = np.array(barycentric) / total
        try:
            position = weights @ mesh.xyz[nodes]
            _finite(position, f"Probe {name!r} reference position")
        except FloatingPointError as exc:
            raise ComparisonError(f"Probe {name!r} reference position exceeds float64 range") from exc
        report = {"name": name, "node_ids": requested, "weights": weights.tolist(),
                  "reference_xyz": position.tolist(), "series": []}
        probes.setdefault(field, []).append(Probe(nodes, weights, report))
    return probes


def _probe_sample(probe, reference, candidate, difference):
    ref_value = probe.weights @ reference[probe.nodes]
    cand_value = probe.weights @ candidate[probe.nodes]
    error = probe.weights @ difference[probe.nodes]
    _finite([ref_value, cand_value, error], f"Probe {probe.report['name']!r} sample")
    return {"reference": ref_value.tolist(), "candidate": cand_value.tolist(),
            "difference": error.tolist(), "absolute_error": float(np.hypot.reduce(error))}


def _read_field(run, role, key, shape):
    try:
        return _real_array(run.arrays, key, shape)
    except NPZ_READ_ERRORS as exc:
        raise ComparisonError(f"{role} {key}: {exc}") from exc


def _field_report(field, reference, candidate, masses, probes):
    domain = FIELD_DOMAINS[field]
    nt = len(reference.times)
    components = ["value"] if field == "fluid_pressure" else ["x", "y", "z"]
    report = {"domain": domain, "components": components,
              **reference.metadata["fields"][field], "series": []}
    ref_mesh, cand_mesh = reference.meshes[domain], candidate.meshes[domain]
    resultant = field == "interface_force"
    if resultant:
        shape = (nt, 3)
        report["representation"] = "supplied_resultant"
    else:
        shape = (nt, len(ref_mesh.ids)) if field == "fluid_pressure" else (nt, len(ref_mesh.ids), 3)
        report["representation"] = "nodal_p1"
        report["probes"] = [probe.report for probe in probes]
    key = f"field_{field}"
    ref_values = _read_field(reference, "reference", key, shape)
    cand_values = _read_field(candidate, "candidate", key, shape)
    for index, time in enumerate(reference.times):
        label = f"{field} at sample {index} (time {time})"
        try:
            ref = ref_values[index].astype(np.float64, copy=False)
            cand = cand_values[index].astype(np.float64, copy=False)
            _finite(ref, "reference")
            _finite(cand, "candidate")
            if resultant:
                error = cand - ref
                ref_norm = float(np.hypot.reduce(ref))
                err_norm = float(np.hypot.reduce(error))
                row = {"reference": ref.tolist(), "candidate": cand.tolist(), "difference": error.tolist(),
                       "reference_l2": ref_norm, "absolute_l2": err_norm, **_relative_error(err_norm, ref_norm)}
            else:
                ref = ref[ref_mesh.order].reshape(len(ref_mesh.ids), len(components))
                cand = cand[cand_mesh.order].reshape(ref.shape)
                error = cand - ref
                mass = masses[domain]
                ref_l2, ref_rms = mass.norms(ref)
                err_l2, err_rms = mass.norms(error)
                magnitudes = np.hypot.reduce(error, axis=1)
                maximum = int(np.argmax(magnitudes))
                row = {"reference_l2": ref_l2, "absolute_l2": err_l2, "rms": err_rms,
                       "maximum_absolute_error": float(magnitudes[maximum]),
                       "maximum_node_id": int(ref_mesh.ids[maximum]),
                       **_relative_error(err_rms, ref_rms)}
                for probe in probes:
                    probe.report["series"].append(_probe_sample(probe, ref, cand, error))
            report["series"].append(row)
        except FloatingPointError as exc:
            raise ComparisonError(f"{label}: float64 arithmetic range exceeded") from exc
        except ComparisonError as exc:
            raise ComparisonError(f"{label}: {exc}") from exc
    return report


def compare(reference_path, candidate_path, probes_path=None):
    """Return a JSON-compatible report, or raise ComparisonError on invalid inputs."""
    with _open_run(reference_path, "reference") as reference, _open_run(candidate_path, "candidate") as candidate:
        _check_pair(reference, candidate)
        with np.errstate(over="raise", divide="raise", invalid="raise", under="ignore"):
            masses = {domain: P1Mass.from_mesh(mesh, domain) for domain, mesh in reference.meshes.items()}
            probes = _probes(probes_path, reference)
            fields = {}
            for field in FIELD_DOMAINS:
                if field in reference.metadata["fields"]:
                    fields[field] = _field_report(field, reference, candidate, masses, probes.get(field, []))
                else:
                    fields[field] = {"status": "NOT RUN", "reason": "field absent in both inputs"}
        return {
            "schema_version": SCHEMA_VERSION,
            "method": "same_topology_p1_consistent_mass_on_reference_mesh",
            "inputs": {role: {**run.metadata["source"], "sha256": run.sha256}
                       for role, run in (("reference", reference), ("candidate", candidate))},
            "registration": reference.metadata["registration"],
            "times": reference.times.tolist(),
            "meshes": {domain: {**reference.metadata["meshes"][domain], "nodes": len(mesh.ids),
                                "cells": len(mesh.cells), "reference_measure": masses[domain].measure}
                       for domain, mesh in reference.meshes.items()},
            "fields": fields,
        }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, type=Path, help="normalized svFSI NPZ")
    parser.add_argument("--candidate", required=True, type=Path, help="normalized EONSim NPZ")
    parser.add_argument("--probes", type=Path, help="optional JSON probe list")
    args = parser.parse_args(argv)
    try:
        report = compare(args.reference, args.candidate, args.probes)
        output = json.dumps(report, indent=2, allow_nan=False)
    except ValueError as exc:
        print(f"Comparison refused: {exc}", file=sys.stderr)
        return 2
    print(output)
    return 0


if __name__ == "__main__":
    sys.exit(main())
