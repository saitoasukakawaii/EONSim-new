#!/usr/bin/env python3
"""Compare independent NumPy residuals with existing Astra capture files."""
import argparse
import json
from pathlib import Path

import numpy as np

from replay_residual import MODELS, SWAP, json_arrays, load_json
from residual_terms import COMPONENTS, TERMS, TET_RULE, Stage, face_terms, volume_terms, zero_terms
from spatial_velocity import digest, require


CAPTURE_NAMES = {"vms_cross": "vms_cross_advection", "vms_tau_b": "vms_tauB"}
ATOL = 1e-11
RTOL = 1e-10


def captured_tags(path, tag):
    return [row.split()[1:] for row in path.read_text(encoding="utf-8").splitlines()
            if row.startswith(tag + " ")]


def check(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    require(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(),
            "Invalid capture comparison shape or value")
    absolute = np.abs(a - b)
    bound = ATOL + RTOL * np.maximum(np.abs(a), np.abs(b))
    return {"pass": bool(np.all(absolute <= bound)), "absolute_max": float(absolute.max(initial=0)),
            "maximum_ratio_to_tolerance": float((absolute / bound).max(initial=0))}


def rows(path, cell, ids, field, optional=False):
    entries = [r for r in captured_tags(path, "ROW") if r[2] == field]
    if not entries and optional:
        return np.zeros((len(ids), 4))
    require(len(entries) == len(ids) and all(int(c) == cell for c, *_ in entries),
            f"{path}: invalid {field} rows")
    values = {int(node): list(map(float, v)) for _, node, _, *v in entries}
    require(set(values) == set(ids), f"{path}: residual registration mismatch")
    return np.array([values[n] for n in ids])


def extract_fixture(path, cell, ids):
    lines = path.read_text(encoding="utf-8").splitlines()
    _, cid, nface, dt, rho, mu, backflow, pressure = lines[0].split()
    require(int(cid) == cell and len(lines) == 5 + int(nface), f"{path}: invalid Tet4 header")
    entries = {int(row[0]): [float(x) for x in row[1:]] for row in (r.split() for r in lines[1:5])}
    require(set(entries) == set(ids), f"{path}: Tet4 node IDs differ")
    values = np.array([entries[n] for n in ids])
    faces = []
    for line in lines[5:]:
        tag, *nodes = [int(x) for x in line.split()]
        faces.append((tag, [ids.index(n) for n in nodes]))
    require(np.isfinite(values).all() and values.shape == (4, 16), f"{path}: invalid stage node arrays")
    return values, faces, *map(float, (dt, rho, mu, backflow, pressure))


def matching_stage(values, native_stage, ids):
    order = [list(native_stage["native_lumen_node_ids"]).index(n) for n in ids]
    qgrad = np.asarray(native_stage["gradient"])[order]
    return {
        "gradient_identity": check((values[:, :3] + values[:, 3:6]).T @ qgrad, np.eye(3)),
        "acceleration_at_q": check(
            np.asarray(native_stage["stage_acceleration_at_q"])[order],
            TET_RULE @ values[:, 10:13],
        ),
        "relative_velocity_at_q": check(
            np.asarray(native_stage["relative_velocity_at_q"])[order],
            TET_RULE @ (values[:, 6:9] - values[:, 13:16]),
        ),
        "grad_pressure": check(np.asarray(native_stage["grad_pressure"]), values[:, 9] @ qgrad),
    }


def compare_cell(run, fixture, cell, ids, model, same_stage, lagged, expected=None):
    side = "sv_stage" if model == "svfsi" or same_stage else "eon_stage"
    stage_dir = next(path for path in (fixture / side, fixture / run.name, fixture)
                     if (path / f"{cell}.tet").is_file())
    values, faces, dt, rho, mu, backflow, pressure = extract_fixture(stage_dir / f"{cell}.tet", cell, ids)
    ref, disp, u, p, a, w = (values[:, :3], values[:, 3:6], values[:, 6:9], values[:, 9],
                          values[:, 10:13], values[:, 13:16])
    order = SWAP if model == "svfsi" else np.arange(4)
    stage = Stage(*[x[order] for x in (ref + disp, u, p, a, w)])
    volume, diag = volume_terms(stage, model, dt, rho, mu)
    volume = {k: r[order] for k, r in volume.items()}
    face_data = zero_terms(len(ids))
    x = ref + disp
    if model == "svfsi" and lagged:
        path = stage_dir / f"{cell}.face-do"
        do = {int(node): [float(v) for v in d] for node, *d in
              (line.split() for line in path.read_text(encoding="utf-8").splitlines())}
        x = ref + np.array([do[n] for n in ids])
    for tag, local in faces:
        face, _ = face_terms(x, u, w, local, {1: "lumen_inlet", 2: "lumen_wall", 3: "lumen_outlet"}[tag],
                             pressure, rho, backflow)
        for k in ("traction", "backflow"):
            face_data[k] += face[k]
    total = {k: volume[k] + face_data[k] for k in TERMS}
    path = run / f"{cell}.svfsi.txt" if model == "svfsi" else run / f"{cell}.eon-volume.txt"
    face_path = path if model == "svfsi" else run / f"{cell}.eon-face.txt"
    checks = {}
    for key in TERMS:
        reader = face_path if key in ("traction", "backflow") else path
        optional = model == "eonsim" and key.startswith("vms_")
        checks[key] = check(total[key], rows(reader, cell, ids, CAPTURE_NAMES.get(key, key), optional))
    original_volume = rows(path, cell, ids, "raw_volume")
    original_total = rows(face_path, cell, ids, "raw")
    checks["raw_volume"] = check(sum(volume.values()), original_volume)
    checks["raw_total"] = check(sum(total.values()), original_total)
    if model == "svfsi":
        native = {node: np.zeros(4) for node in ids}
        for element, face, local, node, *v in captured_tags(path, "ASSEMBLY"):
            require(int(element) == cell and int(node) in native, f"{path}: foreign LHSA row")
            native[int(node)] += np.asarray(v, dtype=float)
        checks["svfsi_lhsa_inputs"] = check(original_total, np.array([native[n] for n in ids]))
        stages = np.array([[float(x) for x in r] for _, *r in captured_tags(path, "M_STAGE")])
        require(stages.shape == (4, 53), f"{path}: unexpected momentum trace shape {stages.shape}")
        checks["tau_m"] = check(diag["tau_m_at_q"], stages[:, 26])
        checks["tau_c"] = check(diag["tau_c_at_q"], stages[:, 27])
        checks["tau_b"] = check(diag["tau_b_at_q"], stages[:, 28])
        checks["metric"] = check(diag["metric"], stages[0, 32:41].reshape(3, 3))
    else:
        (_, tau, tau_c), = captured_tags(path, "METRIC")
        checks["tau_m"] = check(diag["tau_m_at_q"], np.full(4, float(tau)))
        checks["tau_c"] = check(diag["tau_c_at_q"], np.full(4, float(tau_c)))
        checks["eonsim_tangent_path"] = check(original_total, rows(face_path, cell, ids, "raw_tangent_path"))
    if expected:
        checks["history_stage"] = matching_stage(values, expected["diagnostics_in_each_models_native_order"][model], ids)
        checks["history_volume_terms"] = {k: check(volume[k], expected["volume"][k][model]) for k in TERMS}
        for k in ("traction", "backflow"):
            expected_faces = [np.asarray(face["terms"][k][model]) for face in expected["faces"].values()]
            checks[f"history_faces_{k}"] = check(face_data[k], sum(expected_faces, np.zeros((len(ids), 4))))
    paths = {r: digest(r) for r in (path, face_path)}
    return checks, sum(total.values()), sum(volume.values()), original_total, paths


def accumulate(nodes, ids, rows):
    for node, values in zip(ids, rows):
        nodes.setdefault(node, np.zeros(4))
        nodes[node] += values


def project(rows, owners, ids):
    projected = {}
    for node, values in zip(ids, rows):
        rec = owners[str(node)]
        require(rec["owner"] in {entry[0] for entry in rec["copies"]}, f"Owner copy absent at {node}")
        for label, value in zip(rec["fluid_test_rows"], values):
            if label != "eliminated":
                key = (rec["owner"], rec["algebra"], label)
                projected[key] = projected.get(key, 0) + value
    return projected


def check_independent_patch_vector(path, ids, independent, independent_volume):
    expected = {"raw": {}, "raw_volume": {}}
    for node, quantity, *values in captured_tags(path, "PATCH"):
        node = int(node)
        require(node not in expected[quantity], f"{path}: duplicate direct patch row {node}")
        expected[quantity][node] = [float(value) for value in values]
    result = {}
    for key, rows in expected.items():
        require(set(rows) == set(ids), f"{path}: direct patch registration mismatch for {key}")
        observed = np.asarray([rows[n] for n in ids])
        rebuilt = independent if key == "raw" else independent_volume
        result[key] = check(rebuilt, observed) | {"max_abs_by_component": np.abs(rebuilt - observed).max(axis=0)}
    return {"pass": all(row["pass"] for row in result.values()), "sha256": digest(path), **result}


def results_ok(checks):
    if "pass" in checks:
        return checks["pass"]
    return all(results_ok(value) for value in checks.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("capture-dir", "fixtures", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--independent-replay", type=Path)
    parser.add_argument("--owners", type=Path)
    parser.add_argument("--fixture-manifest", type=Path)
    for model in MODELS:
        parser.add_argument(f"--{model}-native-patch", type=Path, help="Direct PATCH rows from the matching local assembly")
    args = parser.parse_args()
    run = args.capture_dir
    summary_path = run / "comparison.json"
    summary = load_json(summary_path)
    patch_path = args.fixture_manifest or args.fixtures / "patch.json"
    require(digest(patch_path) == summary["patch_manifest_sha256"], "Astra fixture manifest SHA mismatch")
    for path, sha in summary["inputs"].items():
        require(digest(args.fixtures / path) == sha, f"Fixture hash differs for {path}")
    mode = "same_stage" if summary["same_stage"] else "native_stage_reconstruction"
    history = load_json(args.independent_replay) if args.independent_replay else None
    owners = load_json(args.owners) if args.owners else None
    if history:
        require(history["history_sha256"] == load_json(patch_path)["history"]["history_sha256"], "History SHA differs")
    if owners and history:
        require(owners["history_sha256"] == history["history_sha256"], "Owner/history SHA differs")
    entries = {}
    if history:
        for patch in history["patches"].values():
            entries.update(patch[mode]["tetrahedra"])
    sums = {model: {"independent": {}, "independent_volume": {}, "captured_cells": {}} for model in MODELS}
    cells, hashes = {}, {}
    for item in load_json(patch_path)["cells"]:
        cell, ids = item["cell_id"], item["node_ids"]
        cells[cell] = {}
        for model in MODELS:
            expected = entries.get(str(cell))
            checks, rebuilt, rebuilt_volume, captured, source = compare_cell(
                run, args.fixtures, cell, ids, model, summary["same_stage"], summary["sv_face_geometry"] == "X+Do",
                expected,
            )
            cells[cell][model] = checks
            hashes.update({p.name: sha for p, sha in source.items()})
            accumulate(sums[model]["independent"], ids, rebuilt)
            accumulate(sums[model]["independent_volume"], ids, rebuilt_volume)
            accumulate(sums[model]["captured_cells"], ids, captured)
    by_model = {}
    for model, variants in sums.items():
        orig = "sv" if model == "svfsi" else "eon"
        ids = sorted(variants["independent"])
        require(ids == summary["patch_node_ids"], "Patch node order differs")
        independent, independent_volume, captured_cells = (np.array([v[n] for n in ids]) for v in variants.values())
        patch_raw = np.asarray(summary["patch_rows"][orig]["raw"])
        closure = {
            "independent_vs_native_cell_sum": check(independent, captured_cells),
            "independent_vs_astra_patch_rows": check(independent, patch_raw),
            "independent_minus_native_cell_sum_max_abs_by_component": np.abs(independent - captured_cells).max(axis=0),
            "patch_lumen_node_ids": ids,
        }
        native_patch = getattr(args, f"{model}_native_patch")
        if native_patch:
            closure["independent_vs_direct_local_assembly_patch"] = check_independent_patch_vector(
                native_patch, ids, independent, independent_volume
            )
        if owners and model == "eonsim":
            for cell in cells:
                owner_cell = owners["cells"][str(cell)]
                cell_nodes = summary["cell"][str(cell)]["ids"]
                require(set(owner_cell["assembly_node_order"]) == set(cell_nodes), f"Cell {cell} owner connectivity")
                for node in cell_nodes:
                    require(owner_cell["owner"] in {entry[0] for entry in owners["nodes"][str(node)]["copies"]},
                            f"Cell {cell} node {node} missing on owner rank")
            a, b = [project(rows, owners["nodes"], ids) for rows in (independent, captured_cells)]
            require(a.keys() == b.keys(), "Reduced test rows differ")
            closure["eonsim_owner_projection_on_captured_cell_sum"] = check(list(a.values()), list(b.values()))
            closure["eonsim_projected_rows"] = len(a)
        by_model[model] = closure
    passed = all(results_ok(entries) for entries in cells.values()) and all(
        all(value["pass"] for value in values.values() if isinstance(value, dict) and "pass" in value)
        for values in by_model.values()
    )
    report = {
        "schema": 1, "status": "PASS" if passed else "FAIL",
        "scope": "independent NumPy vs saved local compiled capture; patch sum by original ID and optional linear row projection",
        "separate_historical_mpi_assembled_vector": "not supplied",
        "mode": mode, "row_components": COMPONENTS, "abs_tolerance": ATOL, "rel_tolerance": RTOL,
        "captured_case_sha256": digest(summary_path), "captured_executable_sha256": summary["executable_sha256"],
        "independent_replay_sha256": digest(args.independent_replay) if history else None,
        "owner_manifest_sha256": digest(args.owners) if owners else None,
        "capture_file_sha256": hashes, "per_cell": cells, "patch": by_model,
    }
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, default=json_arrays, allow_nan=False)
        stream.write("\n")
    if not passed:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
