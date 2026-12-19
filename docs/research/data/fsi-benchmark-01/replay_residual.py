#!/usr/bin/env python3
"""Replay signed fluid residual terms from registered 772 endpoint histories."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np

from residual_terms import COMPONENTS, TERMS, compare_terms, face_terms, interpolate_stage, volume_terms, zero_terms
from spatial_velocity import BOUNDARIES, digest, require


SWAP = np.array([1, 0, 2, 3])
MODELS = ("svfsi", "eonsim")


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def json_arrays(value):
    if isinstance(value, (np.ndarray, np.generic)):
        return value.tolist()
    raise TypeError(type(value).__name__)


def check_history(history, case, points, cells):
    require(history["schema"] == 1 and history["job"] == 772, "Expected registered 772 history schema 1")
    require(history["state_columns"] == ["FSI x", "FSI y", "FSI z", "pressure DOF", "mesh x", "mesh y", "mesh z"],
            "Unexpected seven-DOF restart columns")
    require(float(history["rho_infinity"]) == 0.5, "Expected the official spectral radius")
    require(len(history["endpoints"]) == 2, "Expected two consecutive endpoints")
    previous, following = history["endpoints"]
    dt = float(history["nominal_dt"])
    require(following["step"] == previous["step"] + 1 and dt > 0, "Nonconsecutive or invalid history")
    for endpoint in (previous, following):
        k = endpoint["step"]
        require(np.isclose(endpoint["time"], k * dt, rtol=0, atol=2e-15), "Restart step/time mismatch")
        for key, data in endpoint["nodes"].items():
            node = int(key)
            require(1 <= node <= len(points), f"Invalid lumen node ID {key}")
            require(np.array_equal(points[node - 1], history["reference_coordinates"][key]), f"Coordinates differ at {key}")
            for field in ("Y", "A", "D"):
                a = np.asarray(data[field], dtype=float)
                require(a.shape == (7,) and np.isfinite(a).all(), f"{key}: invalid {field}")
                if k == 0:
                    require(np.all(a == 0), f"{key}: nonzero declared cold initial value")
            if k:
                locations = data["record_locations"]
                require(locations and len({tuple(x) for x in locations}) == len(locations)
                        and all(len(x) == 2 and 0 <= x[0] < 32 and x[1] >= 1 for x in locations),
                        f"{key}: invalid restart rank/local locations")
    for k, order in history["cells_vtk_order"].items():
        cell = int(k)
        require(1 <= cell <= len(cells) and np.array_equal(order, cells[cell - 1] + 1),
                f"Original Tet4 order differs for element {cell}")
    for path, sha in history["inputs_sha256"].items():
        if path.startswith("mesh/") or path == "svFSI.inp":
            require(digest(case / path) == sha, f"Official input SHA mismatch for {path}")
    return previous, following, dt


def check_local_vtu(native_dir, history, endpoints, cells, official):
    verified = {}
    for endpoint in endpoints:
        if endpoint["step"] == 0:
            continue
        name = f"result_{endpoint['step']:03d}.vtu"
        path = native_dir / name if native_dir else None
        if path is None or not path.is_file():
            continue
        sha = digest(path)
        require(sha == history["inputs_sha256"][name], f"Native VTU SHA mismatch for {name}")
        _, arrays = official.read_vtk(path, "UnstructuredGrid")
        indices = np.array([int(node) - 1 for node in endpoint["nodes"]])
        expected = np.array([[*row["Y"][:4], *row["D"][4:]] for row in endpoint["nodes"].values()])
        observed = np.column_stack([
            arrays["PointData", "Velocity"][indices],
            arrays["PointData", "Pressure"][indices],
            arrays["PointData", "Displacement"][indices],
        ])
        np.testing.assert_array_equal(observed, expected)
        xyz = arrays["Points", "Points"][indices]
        np.testing.assert_array_equal(xyz, [history["reference_coordinates"][str(i + 1)] for i in indices])
        mesh_ids = arrays["CellData", "Mesh_ID"]
        raw_cells = arrays["Cells", "connectivity"].reshape(-1, 4)[mesh_ids == 1]
        cell_ranks = arrays.get(("CellData", "Proc_ID"))
        if cell_ranks is not None:
            cell_ranks = cell_ranks[mesh_ids == 1]
        by_key = {tuple(sorted(c)): i for i, c in enumerate(raw_cells)}
        ranks = {}
        for key, original_order in history["cells_vtk_order"].items():
            row = by_key[tuple(sorted(cells[int(key) - 1]))]
            np.testing.assert_array_equal(raw_cells[row] + 1, np.asarray(original_order)[SWAP])
            if cell_ranks is not None:
                ranks[key] = int(cell_ranks[row])
        verified[name] = {"sha256": sha, "verified_nodes": len(indices), "svfsi_tet_ranks_from_vtu": ranks,
                          "native_volume_permutation": SWAP.tolist()}
    return verified


def native_comparison(rebuilt, capture, nodes, path, args, node_stage_defect):
    """Compare a reconstructed patch with a separately captured assembly vector."""
    if capture is None:
        return {"status": "PENDING_ORIGINAL_ASSEMBLY"}
    require(capture["state_binding"] == "same_stage_geometry_rates_material_and_face_configuration",
            f"{path}: capture state binding absent")
    require(capture["residual_sign"] == "R", f"{path}: require signed residual R before RHS negation")
    require(capture["assembly_scope"] == "selected_fluid_cells_and_faces_pre_constraint",
            f"{path}: incompatible assembly scope")
    require(not capture.get("unregistered_contributions"), f"{path}: unregistered patch contribution")
    rows = capture["rows"]
    require(len(rows) == len(nodes) and {row["node_id"] for row in rows} == set(nodes.tolist()),
            f"{path}: captured patch row ID coverage differs")
    by_node = {row["node_id"]: row for row in rows}
    require(all(isinstance(row["owner_rank"], int) and 0 <= row["owner_rank"] < 32 for row in rows),
            f"{path}: owner rank missing")
    actual = np.asarray([by_node[node]["R"] for node in nodes], dtype=float)
    require(actual.shape == rebuilt.shape and np.isfinite(actual).all(), f"{path}: bad native patch residual")
    delta = rebuilt - actual
    tolerance = args.absolute_tolerance + args.relative_tolerance * np.maximum(np.abs(rebuilt), np.abs(actual))
    report = {"status": "PASS" if np.all(np.abs(delta) <= tolerance) else "FAIL",
              "source": capture["source"], "native_pre_constraint_rows": actual, "rebuilt_minus_native": delta,
              "native_minus_rebuilt_max_abs_by_component": np.abs(delta).max(axis=0),
              "absolute_tolerance": args.absolute_tolerance, "relative_tolerance": args.relative_tolerance,
              "native_row_owners": [by_node[node]["owner_rank"] for node in nodes],
              "stage_reconstruction_defect": node_stage_defect}
    if "constraint_projection" in capture:
        projected = {}
        actual_projected = {}
        for row in capture["constraint_projection"]:
            target = row["row"]
            require(target not in projected, f"{path}: duplicated projected row {target}")
            value = 0.0
            for term in row["coefficients"]:
                node, component, weight = term
                loc = int(np.searchsorted(nodes, node))
                require(loc < len(nodes) and nodes[loc] == node and component in range(4)
                        and np.isfinite(weight), f"{path}: invalid constraint coefficient {term}")
                value += weight * rebuilt[loc, component]
            projected[target] = value
            actual_projected[target] = row["R"]
        expected = np.array(list(projected.values()))
        candidate = np.array(list(actual_projected.values()))
        require(np.isfinite(candidate).all(), f"{path}: nonfinite projected native rows")
        ok = np.all(np.abs(expected - candidate) <= args.absolute_tolerance +
                    args.relative_tolerance * np.maximum(np.abs(expected), np.abs(candidate)))
        report["constraint_closure"] = {"status": "PASS" if ok else "FAIL", "rebuilt": projected,
                                        "native": actual_projected,
                                        "rebuilt_minus_native": dict(zip(projected, (expected - candidate).tolist()))}
        if not ok:
            report["status"] = "FAIL"
    else:
        report["constraint_closure"] = {"status": "PENDING_NATIVE_PROJECTION"}
    return report


def add(rows, idx, terms):
    for term, values in terms.items():
        np.add.at(rows[term], idx, values)


def replay_patch(name, ids, history, endpoints, dt, points, cells, geometry_faces, mode, capture, args):
    ids = np.asarray(ids, dtype=int)
    patch_cells = cells[ids - 1] + 1
    nodes = np.unique(patch_cells)
    assembled = {model: zero_terms(len(nodes)) for model in MODELS}
    entries = {}
    components = {"a": 0.0, "w": 0.0}
    for cell_id, ids_in_tet in zip(ids, patch_cells):
        ref = points[ids_in_tet - 1]
        packed = [{key: np.array([ep["nodes"][str(n)][key] for n in ids_in_tet]) for key in ("Y", "A", "D")}
                  for ep in endpoints]
        interface = np.isin(ids_in_tet - 1, geometry_faces["wall"][0])
        stages = {m: interpolate_stage(ref, *packed, dt, interface, m) for m in MODELS}
        for key in components:
            components[key] = max(components[key], np.abs(getattr(stages["svfsi"], key) - getattr(stages["eonsim"], key)).max())
        if mode == "same_stage":
            stages["eonsim"] = stages["svfsi"]
        volume, diagnostics = {}, {}
        for model in MODELS:
            order = SWAP if model == "svfsi" else np.arange(4)
            stage = stages[model]
            reordered = type(stage)(*(getattr(stage, key)[order] for key in ("x", "u", "p", "a", "w")))
            terms, diag = volume_terms(reordered, model, dt)
            volume[model] = {key: data[order] for key, data in terms.items()}
            diagnostics[model] = {"native_lumen_node_ids": ids_in_tet[order], **diag}
            add(assembled[model], np.searchsorted(nodes, ids_in_tet), volume[model])
        entry = {"node_ids": ids_in_tet, "volume": compare_terms(*[volume[m] for m in MODELS], args.near_zero),
                 "diagnostics_in_each_models_native_order": diagnostics, "faces": {}}
        for tag, (_, triangles, parents) in geometry_faces.items():
            for row in np.flatnonzero(parents == cell_id - 1):
                face_nodes = triangles[row] + 1
                local = [int(np.flatnonzero(ids_in_tet == k)[0]) for k in face_nodes]
                terms, diag = {}, {}
                for model in MODELS:
                    stage = stages[model]
                    lagged = mode == "native_stage_reconstruction" and model == "svfsi"
                    x = ref + packed[0]["D"][:, 4:] if lagged else stage.x
                    terms[model], diag[model] = face_terms(x, stage.u, stage.w, local, f"lumen_{tag}")
                    diag[model]["coordinates_layer"] = "accepted_start_Do" if lagged else "stage_Dg"
                    add(assembled[model], np.searchsorted(nodes, ids_in_tet), terms[model])
                entry["faces"][f"lumen_{tag}:{row + 1}"] = {
                    "vtp_lumen_node_ids": face_nodes, "diagnostics": diag,
                    "terms": compare_terms(*[terms[m] for m in MODELS], args.near_zero),
                }
        entries[str(cell_id)] = entry
    total = {m: sum(assembled[m].values()) for m in MODELS}
    closure = {m: native_comparison(total[m], capture.get(m),
                                    nodes, f"{name}/{mode}/{m}", args, components) for m in MODELS}
    return {
        "lumen_element_ids": ids, "lumen_node_ids": nodes, "stage_reconstruction_max_abs_native_methods": components,
        "tetrahedra": entries, "assembled_terms": compare_terms(*[assembled[m] for m in MODELS], args.near_zero),
        "assembled_total": compare_terms(*[{"total": total[m]} for m in MODELS], args.near_zero)["total"],
        "production_patch_closure": closure,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("reader-dir", "official-repo", "history", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--samples", type=Path, help="Select defined patches from spatial_velocity.py samples.json")
    parser.add_argument("--patch", action="append", help="Repeat for desired sample patch tags")
    parser.add_argument("--native-vtu-dir", type=Path)
    parser.add_argument("--capture", type=Path, help="Optional separately captured raw assembly vectors")
    parser.add_argument("--near-zero", type=float, default=1e-14)
    parser.add_argument("--absolute-tolerance", type=float, default=1e-11)
    parser.add_argument("--relative-tolerance", type=float, default=1e-10)
    args = parser.parse_args()
    require(all(np.isfinite(x) and x >= 0 for x in (args.near_zero, args.absolute_tolerance, args.relative_tolerance)),
            "Tolerances must be finite and nonnegative")
    sys.path.insert(0, str(args.reader_dir.resolve()))
    import audit_svfsi_fields as official

    case = args.official_repo / official.CASE
    points, cells = official.original_mesh(case, "lumen")
    geometry_faces = {tag: official.read_face(case, "lumen", f"lumen_{tag}") for tag in BOUNDARIES}
    history = load_json(args.history)
    previous, following, dt = check_history(history, case, points, cells)
    verified_vtu = check_local_vtu(args.native_vtu_dir, history, (previous, following), cells, official)
    if args.samples:
        step = load_json(args.samples)["by_step"][str(following["step"])]
        names = args.patch or list(step["patches"])
        patches = {name: step["patches"][name]["lumen_element_ids"] for name in names}
    else:
        require(not args.patch, "--patch requires --samples")
        patches = {"supplied_cells": [int(k) for k in history["cells_vtk_order"]]}
    require(all(str(c) in history["cells_vtk_order"] for ids in patches.values() for c in ids),
            "A requested patch cell is missing from the restart extraction receipt")
    if args.capture:
        raw_capture = load_json(args.capture)
        require(raw_capture["schema"] == 1 and raw_capture["step"] == following["step"]
                and raw_capture["history_sha256"] == digest(args.history), "Capture/history identity differs")
        capture = raw_capture["patches"]
    else:
        capture = {}
    results = {}
    for name, ids in patches.items():
        results[name] = {}
        for mode in ("same_stage", "native_stage_reconstruction"):
            results[name][mode] = replay_patch(name, ids, history, (previous, following), dt, points, cells,
                                               geometry_faces, mode, capture.get(name, {}).get(mode, {}), args)
    report = {
        "schema": 1, "history_sha256": digest(args.history), "history_declared_native_hashes": history["inputs_sha256"],
        "locally_checked_native_vtu": verified_vtu, "local_restart_access": "extract receipt and rank records",
        "step": following["step"], "dt": dt, "endpoint_times": [previous["time"], following["time"]],
        "row_components": COMPONENTS, "term_order": TERMS, "native_pressure_gauge": "official zero applied outlet traction",
        "near_zero_term_l2_cutoff": args.near_zero, "patches": results,
    }
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, default=json_arrays, allow_nan=False)
        stream.write("\n")
    if any(m["status"] == "FAIL" for patch in results.values() for evaluation in patch.values()
           for m in evaluation["production_patch_closure"].values()):
        raise SystemExit(2)


if __name__ == "__main__":
    main()
