#!/usr/bin/env python3
"""Localize registered pipe_3D endpoint velocity errors on the original lumen."""
from __future__ import annotations

import argparse
from contextlib import ExitStack
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


REGIONS = ("inlet", "interface", "outlet", "interior")
BOUNDARIES = ("inlet", "wall", "outlet")
TET_FACES = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
FIXED_STEPS = (1, 8, 80)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def element_energy(values, cells, measures):
    local = values[cells]
    sums = local.sum(axis=1)
    return (measures / 20) * (
        np.einsum("eic,eic->e", local, local) + np.einsum("ec,ec->e", sums, sums)
    )


def metric(error, reference, volume, global_error):
    return {
        "error_squared_l2": float(error),
        "reference_squared_l2": float(reference),
        "rms": float(np.sqrt(error / volume)) if volume > 0 else None,
        "relative_l2": float(np.sqrt(error / reference)) if reference > 0 else None,
        "fraction_of_global_squared_l2_error": float(error / global_error) if global_error > 0 else None,
    }


def face_neighbors(cells):
    keys = np.sort(cells[:, TET_FACES].reshape(-1, 3), axis=1)
    order = np.lexsort(keys.T[::-1])
    sorted_keys = keys[order]
    equal_next = np.all(sorted_keys[1:] == sorted_keys[:-1], axis=1)
    require(not np.any(equal_next[1:] & equal_next[:-1]), "Nonmanifold Tet4 face")
    left, right = order[:-1][equal_next], order[1:][equal_next]
    require(np.all(left // 4 != right // 4), "Cell has a duplicated face")
    neighbors = np.full(len(keys), -1, dtype=np.int64)
    neighbors[left] = right // 4
    neighbors[right] = left // 4
    return neighbors.reshape(-1, 4)


def cell_geometry(case, registered, official, comparison, axial_bins):
    from audit_official_mesh import mesh_arrays

    volume_file = case / "mesh/lumen/mesh-complete.mesh.vtu"
    points, cells = official.original_mesh(case, "lumen")
    require(np.array_equal(registered.ids, np.arange(1, len(points) + 1)),
            "Normalized IDs are not the official one-based lumen point rows")
    require(np.array_equal(registered.xyz, points), "Normalized coordinates differ from the official lumen")
    require(np.array_equal(registered.cells, official.canonical_tets(cells)),
            "Normalized topology differs from the official lumen")
    neighbors = face_neighbors(cells)
    measures = official.tet_determinants(points, cells) / 6
    require(np.all(measures > 0), "Official lumen has an invalid reference orientation")
    np.testing.assert_allclose(measures.sum(), comparison.P1Mass.from_mesh(registered, "fluid").measure,
                               rtol=1e-13, atol=0)
    face_keys = set()
    node_masks = np.zeros(len(points), dtype=np.uint8)
    boundaries = {}
    files = {str(volume_file.relative_to(case)): digest(volume_file)}
    cap_centers = {}
    for index, name in enumerate(BOUNDARIES):
        path = case / f"mesh/lumen/mesh-surfaces/lumen_{name}.vtp"
        surface_xyz, surface_cells, arrays = mesh_arrays(path, True)
        nodes = arrays["PointData", "GlobalNodeID"].astype(np.int64) - 1
        parents = arrays["CellData", "GlobalElementID"].astype(np.int64) - 1
        require(np.all((0 <= nodes) & (nodes < len(points))) and len(np.unique(nodes)) == len(nodes)
                and np.all((0 <= parents) & (parents < len(cells))), f"{name}: invalid original IDs")
        require(np.array_equal(points[nodes], surface_xyz), f"{name}: VTP coordinate/ID mismatch")
        triangles = nodes[surface_cells]
        same = np.all(np.sort(cells[parents][:, TET_FACES], axis=2) ==
                      np.sort(triangles, axis=1)[:, None, :], axis=2)
        require(np.all(same.sum(axis=1) == 1), f"{name}: VTP parent/face mismatch")
        opposite = np.argmax(same, axis=1)
        require(np.all(neighbors[parents, opposite] == -1), f"{name}: face is internal")
        for key in zip(parents.tolist(), opposite.tolist()):
            require(key not in face_keys, f"{name}: duplicate exterior face {key}")
            face_keys.add(key)
        node_masks[nodes] |= 1 << index
        a, b, c = points[triangles].transpose(1, 0, 2)
        normal = np.cross(b - a, c - a)
        area2 = np.linalg.norm(normal, axis=1)
        side = np.einsum("ij,ij->i", normal, points[cells[parents, opposite]] - a)
        require(np.all(area2 > 0) and np.all(side != 0), f"{name}: degenerate reference boundary")
        winding_sign = np.where(side < 0, 1, -1)
        boundaries[name] = (triangles, parents, opposite, winding_sign, normal / area2[:, None])
        cap_centers[name] = np.average((a + b + c) / 3, axis=0, weights=area2)
        files[str(path.relative_to(case))] = digest(path)
    require(len(face_keys) == int(np.count_nonzero(neighbors < 0)), "Incomplete exterior face coverage")

    overlap = np.bitwise_or.reduce(node_masks[cells], axis=1)
    priority = np.array([3, 0, 1, 0, 2, 0, 2, 0], dtype=np.int8)
    region = priority[overlap]
    axis = cap_centers["outlet"] - cap_centers["inlet"]
    normalized_axial = (points[cells].mean(axis=1) - cap_centers["inlet"]) @ (axis / (axis @ axis))
    bins = np.linspace(0, 1, axial_bins + 1)
    require(np.all((normalized_axial >= -1e-6) & (normalized_axial <= 1 + 1e-6)),
            "Tet4 centroids extend beyond projected caps")
    axial = np.clip(np.searchsorted(bins, normalized_axial, side="right") - 1, 0, axial_bins - 1)
    return dict(points=points, cells=cells, neighbors=neighbors, measures=measures, boundaries=boundaries,
                overlap=overlap, region=region, axial=axial, bins=bins, cap_centers=cap_centers,
                normalized_axial=normalized_axial, files=files)


def grouped(error, reference, measure, labels, size, energy):
    weights = [np.bincount(labels, values, minlength=size) for values in (error, reference, measure)]
    return [metric(e, r, v, energy) for e, r, v in zip(*weights)]


def sample_cell(mesh, index):
    nodes = mesh["cells"][index]
    neighbors = mesh["neighbors"][index]
    return {
        "lumen_element_id": int(index + 1),
        "lumen_node_ids_native_order": (nodes + 1).tolist(),
        "reference_xyz_native_order": mesh["points"][nodes].tolist(),
        "face_neighbor_element_ids_by_opposite_native_vertex": [
            int(neighbor + 1) if neighbor >= 0 else None for neighbor in neighbors
        ],
        "reference_volume": float(mesh["measures"][index]),
        "region": REGIONS[mesh["region"][index]],
        "touch_mask": int(mesh["overlap"][index]),
        "axis_s_centroid": float(mesh["normalized_axial"][index]),
    }


def sample_face(mesh, boundary, row):
    triangles, parents, opposite, sign, unit = mesh["boundaries"][boundary]
    return {
        "boundary": f"lumen_{boundary}",
        "vtp_polygon_row_1based": int(row + 1),
        "vtp_global_element_id_parent_lumen": int(parents[row] + 1),
        "lumen_node_ids_vtp_winding": (triangles[row] + 1).tolist(),
        "opposite_tet_vertex_index_0based": int(opposite[row]),
        "outward_normal_sign_from_vtp_winding": int(sign[row]),
        "reference_outward_unit_normal": (sign[row] * unit[row]).tolist(),
    }


def select_samples(mesh, error, reference, raw_index):
    region = mesh["region"]
    volume = mesh["measures"]
    anchors = {}
    for i, name in enumerate(REGIONS):
        candidates = np.flatnonzero(region == i)
        require(candidates.size, f"No official Tet4 samples for {name}")
        largest = candidates[np.argmax(error[candidates])]
        density_floor = 0.01 * reference[candidates].sum() / volume[candidates].sum()
        eligible = candidates[(reference[candidates] > 0) & (reference[candidates] / volume[candidates] >= density_floor)]
        selected = dict(largest_squared_error=int(largest + 1), relative_reference_density_floor=float(density_floor),
                        relative_eligible_cells=len(eligible), largest_relative_error=None)
        if eligible.size:
            selected["largest_relative_error"] = int(eligible[np.argmax(error[eligible] / reference[eligible])] + 1)
        anchors[name] = selected
    faces = []
    patch_anchors = {}
    for boundary, (_, parents, _, _, _) in mesh["boundaries"].items():
        row = int(np.argmax(error[parents]))
        faces.append(sample_face(mesh, boundary, row))
        patch_anchors[boundary] = int(parents[row] + 1)
    patch_anchors["interior"] = anchors["interior"]["largest_squared_error"]
    patches = {}
    all_indices = {v[key] - 1 for v in anchors.values() for key in ("largest_squared_error", "largest_relative_error")
                   if v[key] is not None}
    for tag, original_id in patch_anchors.items():
        index = original_id - 1
        ring = mesh["neighbors"][index]
        ring = ring[ring >= 0]
        if tag == "interior":
            # Keep this two-cell patch inside the volume when a strict interior neighbor exists.
            interior = ring[region[ring] == REGIONS.index("interior")]
            preferred = interior if len(interior) else ring
        else:
            preferred = ring
        require(len(preferred) > 0, f"{tag}: no face-sharing partner for patch")
        partner = preferred[np.argmax(error[preferred])]
        patch = [index, int(partner)]
        all_indices.update(patch)
        patch_nodes = np.unique(mesh["cells"][patch])
        patches[tag] = {
            "lumen_element_ids": [e + 1 for e in patch],
            "shared_lumen_node_ids": (np.intersect1d(*mesh["cells"][patch]) + 1).tolist(),
            "lumen_node_ids": (patch_nodes + 1).tolist(),
            "incident_lumen_element_ids_by_node": {
                str(node + 1): (raw_index[node] + 1).tolist() for node in patch_nodes
            },
            "physical_boundary_faces_of_patch": [
                sample_face(mesh, boundary, row)
                for boundary, (_, parents, _, _, _) in mesh["boundaries"].items()
                for row in np.flatnonzero(np.isin(parents, patch))
            ],
        }
    cells = {}
    for index in sorted(all_indices):
        cells[str(index + 1)] = sample_cell(mesh, index) | metric(
            error[index], reference[index], volume[index], error.sum()
        )
    return {"region_anchors": anchors, "representative_physical_faces": faces, "patches": patches, "cells": cells}


def select_step(steps, rows, profiles):
    fixed = [i for i, step in enumerate(steps) if step in FIXED_STEPS]
    candidates = [i for i in range(len(steps)) if i not in fixed]
    rms = np.array([r["full"]["rms"] for r in rows])
    if not fixed or not candidates or rms.max() == 0:
        return fixed, None, []
    scores = []
    for i in candidates:
        distance = 0.5 * np.abs(profiles[fixed] - profiles[i]).sum(axis=1)
        closest = int(np.argmin(distance))
        scores.append({"step": steps[i], "nearest_fixed_step": steps[fixed[closest]],
                       "total_variation": float(distance[closest]),
                       "rms_over_peak": float(rms[i] / rms.max()),
                       "score": float(distance[closest] * rms[i] / rms.max())})
    best = sorted(scores, key=lambda row: (-row["score"], row["step"]))
    return fixed, steps.index(best[0]["step"]), best


def check_history(path, key, rows):
    history = json.loads(path.read_text(encoding="utf-8"))
    if "all_endpoints" in history:
        prefix = "796_" if key == "796" else ""
        lookup = {row["step"]: (row["endpoint"], row["fields"]["fluid_velocity"], prefix)
                  for row in history["all_endpoints"]}
    else:
        series = history["fields"]["fluid_velocity"]["series"]
        lookup = {float(t): (float(t), entry, "") for t, entry in zip(history["times"], series, strict=True)}
    differences = []
    for row in rows:
        selector = row["step"] if "all_endpoints" in history else row["time"]
        require(selector in lookup, f"No historical velocity value for step {row['step']}")
        time, entry, prefix = lookup[selector]
        np.testing.assert_allclose(time, row["time"], atol=1e-16, rtol=0)
        differences.append([
            abs(row["full"][k] - entry[prefix + k]) for k in ("rms", "relative_l2")
        ])
        np.testing.assert_allclose([row["full"][k] for k in ("rms", "relative_l2")],
                                   [entry[prefix + k] for k in ("rms", "relative_l2")],
                                   atol=1e-14, rtol=1e-11, err_msg=f"History disagreement at step {row['step']}")
    return {"path": str(path), "sha256": digest(path), "checked_steps": len(rows), "status": "PASS",
            "max_absolute_difference": dict(zip(("rms", "relative_l2"), np.max(differences, axis=0).tolist()))}


def run(args, comparison, official):
    require(args.axial_bins > 0 and args.step_size > 0 and 0 < args.rms_fraction <= 1,
            "Expected positive bin count and step size, and a threshold fraction in (0, 1]")
    steps = args.steps or list(range(1, 81))
    require(steps == sorted(set(steps)) and steps[0] > 0, "Steps must be positive and strictly increasing")
    require(not args.output.exists(), f"Output directory already exists: {args.output}")
    with ExitStack() as stack:
        ref, cand = [stack.enter_context(comparison._open_run(path, role))
                     for path, role in ((args.reference, "reference"), (args.candidate, "candidate"))]
        comparison._check_pair(ref, cand)
        expected_times = [float(args.step_size * step) for step in steps]
        np.testing.assert_allclose(ref.times, expected_times, rtol=0, atol=8 * np.spacing(max(expected_times)))
        registered = ref.meshes["fluid"]
        mesh = cell_geometry(args.official_repo / official.CASE, registered, official, comparison, args.axial_bins)
        volume = mesh["measures"]
        inputs = [comparison._read_field(r, role, "field_fluid_velocity", (len(steps), len(registered.ids), 3))
                  [:, r.meshes["fluid"].order] for r, role in ((ref, "reference"), (cand, "candidate"))]
        rows, profiles = [], []
        all_cell_error = np.empty((len(steps), len(volume))) if args.cell_series else None
        all_cell_reference = np.empty_like(all_cell_error) if args.cell_series else None
        joint = mesh["region"] * args.axial_bins + mesh["axial"]
        rollup = {"region": (mesh["region"], len(REGIONS)), "axial_bin": (mesh["axial"], args.axial_bins),
                  "touch_mask": (mesh["overlap"], 8), "region_axial_bin": (joint, len(REGIONS) * args.axial_bins)}
        independent_mass = comparison.P1Mass.from_mesh(registered, "fluid")
        max_mass_delta = 0.0
        for i, step in enumerate(steps):
            ref_field, cand_field = (values[i] for values in inputs)
            diff = cand_field - ref_field
            e, r = [element_energy(x, mesh["cells"], volume) for x in (diff, ref_field)]
            require(np.isfinite(e).all() and np.isfinite(r).all(), f"Unrepresentable curve at step {step}")
            if all_cell_error is not None:
                all_cell_error[i], all_cell_reference[i] = e, r
            et, rt, vt = e.sum(), r.sum(), volume.sum()
            summary = {key: grouped(e, r, volume, *group, et) for key, group in rollup.items()}
            for metrics in summary.values():
                np.testing.assert_allclose(
                    [sum(m[k] for m in metrics) for k in ("error_squared_l2", "reference_squared_l2")],
                    [et, rt], atol=0, rtol=1e-12, err_msg=f"Spatial partition closure at step {step}",
                )
            full = metric(et, rt, vt, et)
            l2, independent_rms = independent_mass.norms(diff)
            ref_l2, _ = independent_mass.norms(ref_field)
            np.testing.assert_allclose([np.sqrt(et), full["rms"], np.sqrt(rt)],
                                       [l2, independent_rms, ref_l2], atol=0, rtol=1e-12)
            max_mass_delta = max(max_mass_delta, abs(full["rms"] - independent_rms))
            joint_energy = np.bincount(joint, e, minlength=len(REGIONS) * args.axial_bins)
            profiles.append(joint_energy / et if et > 0 else joint_energy)
            rows.append({"step": step, "time": float(ref.times[i]), "full": full, **summary,
                         "axial_centroid_of_error": float(e @ mesh["normalized_axial"] / et) if et > 0 else None})
        fixed, extra, scores = select_step(steps, rows, np.array(profiles))
        picked = sorted(fixed + ([extra] if extra is not None else []))
        cells = mesh["cells"]
        flat = cells.ravel()
        node_sort = np.argsort(flat, kind="stable")
        offsets = np.searchsorted(flat[node_sort], np.arange(len(registered.ids) + 1))
        incidence = np.split(node_sort // 4, offsets[1:-1])
        samples = {}
        for i in picked:
            diff = inputs[1][i] - inputs[0][i]
            samples[str(steps[i])] = select_samples(
                mesh, element_energy(diff, cells, volume), element_energy(inputs[0][i], cells, volume), incidence
            )
        peak_rms_row = max(rows, key=lambda row: row["full"]["rms"])
        peak_rel_row = max(rows, key=lambda row: row["full"]["relative_l2"] or 0)
        threshold = args.rms_fraction * peak_rms_row["full"]["rms"]
        first_above = next((row["step"] for row in rows if row["full"]["rms"] >= threshold > 0), None)
        history = check_history(args.history, args.history_candidate, rows) if args.history else None
        counts = {name: np.bincount(group[0], minlength=group[1]).tolist() for name, group in rollup.items()}
        volumes = {name: np.bincount(group[0], weights=volume, minlength=group[1]).tolist() for name, group in rollup.items()}
        receipt = {
            "evidence": "registered endpoint nodal P1 velocities on original lumen",
            "inputs": {role: {"path": str(path), "sha256": r.sha256, **r.metadata["source"]}
                       for role, path, r in (("reference", args.reference, ref), ("candidate", args.candidate, cand))},
            "registration": ref.metadata["registration"], "fluid": ref.metadata["meshes"]["fluid"],
            "velocity_metadata": ref.metadata["fields"]["fluid_velocity"],
            "official_mesh_file_sha256": mesh["files"], "reader_module_sha256": {
                file: digest(args.reader_dir / file) for file in
                ("compare_fields.py", "audit_svfsi_fields.py", "audit_official_mesh.py")
            },
            "tool_sha256": digest(Path(__file__)), "numpy_version": np.__version__,
            "step_size": str(args.step_size), "full_official_window": steps == list(range(1, 81))
            and args.step_size == Decimal("1e-4"),
            "region_order": REGIONS, "region_definition": "any original vertex on boundary; inlet > outlet > interface; otherwise interior",
            "touch_mask_bits": dict(zip(BOUNDARIES, (1, 2, 4))),
            "axial_coordinate": "projection onto area-weighted reference inlet-to-outlet cap centers; Tet4 centroid",
            "axial_cap_centers": {key: mesh["cap_centers"][key].tolist() for key in ("inlet", "outlet")},
            "axial_bin_edges": mesh["bins"].tolist(), "region_axial_bin_order": "region-major, then axial bin",
            "cell_counts": counts, "reference_volumes": volumes, "full_volume": float(volume.sum()),
            "closure": {"status": "PASS", "max_absolute_rms_difference_vs_repository_mass": max_mass_delta,
                        "rollup_relative_tolerance": 1e-12},
            "historical_global_check": history, "peak_absolute_rms_step": peak_rms_row["step"],
            "peak_relative_l2_step": peak_rel_row["step"] if peak_rel_row["full"]["relative_l2"] is not None else None,
            "descriptive_rms_onset": {"fraction_of_window_peak": args.rms_fraction, "rms_threshold": threshold,
                                      "first_sample_at_or_above": first_above},
            "rows": rows,
        }
        sample_report = {
            "id_convention": "official one-based lumen VTU point/cell row and original VTP IDs; VTP polygons use one-based file row",
            "fixed_requested_steps": FIXED_STEPS, "fixed_available_steps": [steps[i] for i in fixed],
            "additional_step": steps[extra] if extra is not None else None,
            "additional_step_rule": "maximize nearest-fixed total variation of normalized region-by-axial squared error, multiplied by whole-lumen RMS / peak RMS",
            "additional_step_scores_descending": scores,
            "sampling_rule": "per region choose largest squared error plus largest relative error above 1% of regional mean reference energy density; separate real boundary face for each tag by parent error; patch has one face-sharing neighbor and lists full node incidence",
            "by_step": samples,
        }
        args.output.mkdir(parents=True, exist_ok=False)
        write_json(args.output / "spatial.json", receipt)
        write_json(args.output / "samples.json", sample_report)
        if all_cell_error is not None:
            np.savez_compressed(args.output / "cell-series.npz", steps=steps, times=ref.times,
                                lumen_element_ids=np.arange(1, len(volume) + 1), lumen_node_ids=cells + 1,
                                reference_volume=volume, region_index=mesh["region"], axial_bin_index=mesh["axial"],
                                boundary_touch_mask=mesh["overlap"], error_squared_l2=all_cell_error,
                                reference_squared_l2=all_cell_reference)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("reader-dir", "official-repo", "reference", "candidate", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--steps", type=int, nargs="+", help="Common endpoint labels, default 1 through 80")
    parser.add_argument("--step-size", type=Decimal, default=Decimal("1e-4"), help="Common endpoint spacing")
    parser.add_argument("--axial-bins", type=int, default=10)
    parser.add_argument("--rms-fraction", type=float, default=0.1)
    parser.add_argument("--history", type=Path, help="Historical compare_fields or compact full80 JSON")
    parser.add_argument("--history-candidate", default="827", choices=("827", "796"))
    parser.add_argument("--cell-series", action="store_true", help="Also write all per-cell integrals in an NPZ")
    args = parser.parse_args()
    sys.path.insert(0, str(args.reader_dir.resolve()))
    import audit_svfsi_fields as official
    import compare_fields as comparison

    run(args, comparison, official)


if __name__ == "__main__":
    main()
