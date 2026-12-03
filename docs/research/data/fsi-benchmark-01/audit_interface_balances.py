"""Compare pipe_3D recovered forces, fluxes and geometry from registered endpoint fields."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svfsi_fields import (
    CASE,
    COMMIT,
    canonical_tets,
    face_area_vectors,
    fluid_flux_and_interface_force,
    original_mesh,
    read_face,
    require,
    tet_determinants,
    wall_interface_force,
)


def native_nodal_fields(archive, name, points, cells, times, quantities):
    ids = archive[f"{name}_node_ids"]
    order = np.argsort(ids)
    require(ids.dtype.kind in "iu" and np.array_equal(ids[order], np.arange(1, len(points) + 1)),
            f"Unexpected canonical {name} point IDs")
    require(np.array_equal(archive[f"{name}_reference_xyz"][order], points),
            f"Unexpected source {name} coordinates")
    supplied = archive[f"{name}_cells"]
    require(supplied.dtype.kind in "iu" and supplied.shape == cells.shape
            and np.array_equal(canonical_tets(supplied), canonical_tets(cells + 1)),
            f"Unexpected source {name} topology")
    fields = {}
    for quantity, components in quantities:
        array = archive[f"field_{quantity}"]
        shape = (len(times), len(ids)) if components == 1 else (len(times), len(ids), components)
        require(array.shape == shape and array.dtype.kind == "f" and np.isfinite(array).all(),
                f"Invalid {quantity} field in {name}")
        fields[quantity] = array[:, order].astype(np.float64, copy=False)
    return fields


def interval_balance(x0, x1, u0, u1, volume_change, dt, faces):
    """Integrate boundary flux along a piecewise linear endpoint reconstruction."""
    midpoint = (x0 + x1) / 2
    mesh_sweep = {}
    relative_volume = {}
    for tag, (_, triangles, _) in faces.items():
        start_area = face_area_vectors(x0, triangles)
        midpoint_area = face_area_vectors(midpoint, triangles)
        end_area = face_area_vectors(x1, triangles)
        mesh_motion = (x1 - x0)[triangles].mean(axis=1)
        start_flow = dt * u0[triangles].mean(axis=1) - mesh_motion
        end_flow = dt * u1[triangles].mean(axis=1) - mesh_motion
        mesh_sweep[tag] = float(np.einsum("ij,ij->", mesh_motion, start_area + 4*midpoint_area + end_area) / 6)
        relative_volume[tag] = float((np.einsum("ij,ij->", start_flow, start_area + 2*midpoint_area)
                                    + np.einsum("ij,ij->", end_flow, end_area + 2*midpoint_area)) / 6)
    return {
        "dt": dt,
        "lumen_volume_change": volume_change,
        "outward_mesh_swept_volume": mesh_sweep,
        "outward_relative_fluid_volume": relative_volume,
        "volume_change_minus_mesh_sweep": volume_change - sum(mesh_sweep.values()),
        "volume_change_plus_relative_fluid_volume": volume_change + sum(relative_volume.values()),
    }


def inspect_run(path, fluid, lumen_tets, wall, wall_tets, faces, wall_face):
    with np.load(path, allow_pickle=False) as archive:
        metadata = json.loads(archive["metadata"].item())
        require(COMMIT in metadata["registration"]["reference_configuration"], "Different reference configuration")
        times = archive["times"]
        require(times.ndim == 1 and times.size and np.isfinite(times).all()
                and times[0] > 0 and np.all(np.diff(times) > 0), "Expected finite, increasing endpoint times after zero")
        front = native_nodal_fields(archive, "fluid", fluid, lumen_tets, times,
                                    (("fluid_velocity", 3), ("fluid_pressure", 1), ("ale_displacement", 3)))
        back = native_nodal_fields(archive, "wall", wall, wall_tets, times, (("wall_displacement", 3),))
    with path.open("rb") as stream:
        signature = hashlib.file_digest(stream, "sha256").hexdigest()
    reference_det = (tet_determinants(fluid, lumen_tets), tet_determinants(wall, wall_tets))
    require(all(np.all(det > 0) for det in reference_det), "Invalid reference tetrahedron")
    results = []
    previous_time = 0.0
    previous_lumen = fluid
    previous_velocity = np.zeros_like(fluid)
    previous_volume = float(reference_det[0].sum() / 6)
    for i, time in enumerate(times):
        x_fluid = fluid + front["ale_displacement"][i]
        x_wall = wall + back["wall_displacement"][i]
        det_fluid = tet_determinants(x_fluid, lumen_tets)
        det_wall = tet_determinants(x_wall, wall_tets)
        require(np.all(det_fluid > 0) and np.all(det_wall > 0), f"Nonpositive Jacobian at {time}")
        volume = float(det_fluid.sum() / 6)
        velocity = front["fluid_velocity"][i]
        flux, fluid_force = fluid_flux_and_interface_force(x_fluid, velocity, front["fluid_pressure"][i], lumen_tets, faces)
        wall_force = wall_interface_force(wall, x_wall, wall_tets, wall_face)
        results.append({
            "lumen_volume": volume,
            "lumen_min_jacobian": float((det_fluid/reference_det[0]).min()),
            "wall_min_jacobian": float((det_wall/reference_det[1]).min()),
            "fluid_outward_absolute_flux": flux,
            "fluid_net_absolute_flux": sum(flux.values()),
            "fluid_outward_interface_force": fluid_force.tolist(),
            "wall_outward_interface_force": wall_force.tolist(),
            "recovered_force_sum": (fluid_force+wall_force).tolist(),
            "linear_endpoint_interval": interval_balance(previous_lumen, x_fluid, previous_velocity, velocity,
                                                          volume - previous_volume, float(time) - previous_time, faces),
        })
        previous_time, previous_lumen, previous_velocity, previous_volume = float(time), x_fluid, velocity, volume
    return times, metadata, {"sha256": signature, "source": metadata["source"], "series": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True, help="pinned svFSI-Tests checkout")
    parser.add_argument("--reference", type=Path, required=True, help="normalized svFSI NPZ")
    parser.add_argument("--candidate", type=Path, required=True, help="normalized EONSim NPZ")
    args = parser.parse_args()
    case = args.repo / CASE
    fluid, lumen_tets = original_mesh(case, "lumen")
    wall, wall_tets = original_mesh(case, "wall")
    faces = {f"lumen_{tag}": read_face(case, "lumen", f"lumen_{tag}") for tag in ("inlet", "outlet", "wall")}
    wall_face = read_face(case, "wall", "wall_inner")
    geometry = (fluid, lumen_tets, wall, wall_tets, faces, wall_face)
    times, ref_meta, reference = inspect_run(args.reference, *geometry)
    cand_times, cand_meta, candidate = inspect_run(args.candidate, *geometry)
    require(np.array_equal(times, cand_times), "Different endpoint times")
    require(all(ref_meta[key] == cand_meta[key] for key in ("registration", "meshes", "fields")),
            "Different registration or field definitions")
    force_error = {}
    for name in ("fluid_outward_interface_force", "wall_outward_interface_force"):
        rows = []
        for ref, cand in zip(reference["series"], candidate["series"]):
            norm = float(np.linalg.norm(ref[name]))
            difference = np.array(cand[name]) - ref[name]
            error = float(np.linalg.norm(difference))
            rows.append({"absolute_l2": error, "maximum_component_error": float(np.abs(difference).max()),
                         "relative_l2": error/norm if norm > 0 else None, "difference": difference.tolist()})
        force_error[name] = rows
    print(json.dumps({"status": "PASS", "mesh_commit": COMMIT, "times": times.tolist(),
        "scope": "recovered stresses and linear-in-time flux reconstruction from endpoints of the cold-start case",
        "reference": reference, "candidate": candidate, "force_error": force_error}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
