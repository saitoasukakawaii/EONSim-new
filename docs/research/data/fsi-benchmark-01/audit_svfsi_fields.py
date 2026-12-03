"""Check original pipe_3D snapshots against the source mesh and execution hashes."""
import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_official_mesh import CASE, COMMIT, input_blocks, mesh_arrays, read_vtk, require


def max_vector(values):
    return float(np.linalg.norm(values, axis=1).max())


def read_field(arrays, name, shape):
    values = arrays["PointData", name]
    require(values.shape == shape and values.dtype.kind == "f" and np.isfinite(values).all(),
            f"Missing or invalid tuples for {name}")
    return values.astype(np.float64, copy=False)


def tet_determinants(points, cells):
    corners = points[cells]
    edges = corners[:, 1:] - corners[:, :1]
    return np.einsum("ij,ij->i", edges[:, 0], np.cross(edges[:, 1], edges[:, 2]))


def canonical_tets(cells):
    vertices = np.sort(cells, axis=1)
    return vertices[np.lexsort(vertices.T[::-1])]


def original_mesh(case, domain):
    points, cells, _ = mesh_arrays(case / "mesh" / domain / "mesh-complete.mesh.vtu", False)
    return points.astype(np.float64), cells.astype(np.int64)


def read_face(case, domain, face):
    path = case / "mesh" / domain / "mesh-surfaces" / f"{face}.vtp"
    _, triangles, arrays = mesh_arrays(path, True)
    nodes = arrays["PointData", "GlobalNodeID"].astype(np.int64) - 1
    parents = arrays["CellData", "GlobalElementID"].astype(np.int64) - 1
    return nodes, nodes[triangles], parents


def face_area_vectors(points, triangles):
    a, b, c = points[triangles].transpose(1, 0, 2)
    return .5 * np.cross(b - a, c - a)


def gradients(coordinates, values, tets):
    x = coordinates[tets]
    u = values[tets]
    return np.linalg.solve(x[:, 1:] - x[:, :1], u[:, 1:] - u[:, :1]).transpose(0, 2, 1)


def fluid_flux_and_interface_force(current, velocity, pressure, tets, faces):
    flux = {}
    for tag, (_, triangles, parents) in faces.items():
        area = face_area_vectors(current, triangles)
        flux[tag] = float(np.einsum("ij,ij->", velocity[triangles].mean(axis=1), area))
        if tag == "lumen_wall":
            grad = gradients(current, velocity, tets[parents])
            stress = .04 * (grad + grad.transpose(0, 2, 1))
            stress -= pressure[triangles].mean(axis=1)[:, None, None] * np.eye(3)
            interface_force = np.einsum("ent,et->n", stress, area)
    return flux, interface_force


def wall_interface_force(reference, current, wall_tets, face):
    _, triangles, parents = face
    F = gradients(reference, current, wall_tets[parents])
    J = np.linalg.det(F)
    G = np.linalg.inv(F).transpose(0, 2, 1)
    invariant = np.einsum("ijk,ijk->i", F, F)
    mu = 1e7 / (2 * (1 + .3))
    bulk = 1e7 / (3 * (1 - 2 * .3))
    shear = mu * np.power(J, -2 / 3)
    volume = bulk * (J - 1) - shear * invariant / 3
    first_piola = shear[:, None, None] * F + volume[:, None, None] * G
    return np.einsum("ent,et->n", first_piola, face_area_vectors(reference, triangles))


def normalized_metadata(run_id, audit_id):
    fields = {
        "fluid_velocity": ("native length/time", "lumen endpoint material velocity"),
        "fluid_pressure": ("native force/area", "lumen endpoint Cauchy pressure"),
        "wall_velocity": ("native length/time", "wall endpoint material velocity"),
        "wall_displacement": ("native length", "wall endpoint displacement from source configuration"),
        "ale_displacement": ("native length", "lumen endpoint ALE displacement from source configuration"),
        "interface_motion": ("native length", "wall-side endpoint displacement on the lumen-wall interface"),
    }
    metadata = {
        "schema_version": 1,
        "source": {"run_id": run_id, "audit_id": audit_id},
        "registration": {"coordinate_frame": "official global x,y,z", "coordinate_unit": "native length",
                         "reference_configuration": f"svFSI-Tests {COMMIT} {CASE}",
                         "time_origin": "cold start 0", "time_unit": "native time"},
        "meshes": {name: {"node_id_namespace": f"official 1-based {region} point row",
                          "original_topology_id": f"{COMMIT}:{CASE}:{name}"}
                   for name, region in (("fluid", "lumen"), ("wall", "wall"), ("interface", "lumen"))},
        "fields": {name: {"unit": unit, "definition": meaning} for name, (unit, meaning) in fields.items()},
    }
    metadata["fields"]["fluid_pressure"]["gauge"] = "native pressure with zero prescribed outlet traction"
    return metadata


def write_normalized(output, metadata, times, domains, field_series):
    arrays = {"metadata": np.array(json.dumps(metadata)), "times": np.array(times)}
    for domain, (ids, coordinates, connectivity) in domains.items():
        arrays[f"{domain}_node_ids"] = ids
        arrays[f"{domain}_reference_xyz"] = coordinates
        arrays[f"{domain}_cells"] = connectivity
    for name, series in field_series.items():
        arrays[f"field_{name}"] = np.stack(series)
    with output.open("xb") as stream:
        np.savez(stream, **arrays)


def time_schedule(original_input, run_input):
    original = input_blocks(original_input)
    run = input_blocks(run_input)
    total = int(run.pop("Number of time steps"))
    dt = Decimal(run.pop("Time step size"))
    end = int(original.pop("Number of time steps")) * Decimal(original.pop("Time step size"))
    require(total > 0 and dt.is_finite() and dt > 0 and total * dt == end,
            "Run must cover the original pipe_3D time interval")
    for equation in ("FSI", "mesh"):
        key = f"Add equation: {equation}"
        for config in (original[key], run[key]):
            config.pop("Tolerance")
            config.pop("Max iterations")
            solver = config["LS type: GMRES" if equation == "FSI" else "LS type: CG"]
            solver.pop("Tolerance")
            solver.pop("Max iterations", None)
            solver.pop("Absolute tolerance", None)
    require(run == original, "Case differs from the official model beyond time and solver controls")
    return total, dt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", required=True, type=Path, help="pinned svFSI-Tests checkout")
    parser.add_argument("--snapshots", required=True, type=Path)
    parser.add_argument("--hash-manifest", required=True, type=Path)
    parser.add_argument("--run-input", type=Path, help="actual input for a tighter or time-refined derivative")
    schedule = parser.add_mutually_exclusive_group()
    schedule.add_argument("--steps", nargs="+", type=int)
    schedule.add_argument("--stride", type=int, default=1, help="select every Nth step, starting with step N")
    parser.add_argument("--normalized", type=Path, help="write a new normalized NPZ for compare_fields.py")
    parser.add_argument("--run-id")
    parser.add_argument("--audit-id")
    args = parser.parse_args()
    case = args.repo / CASE
    official_input = case / "svFSI.inp"
    total, dt = time_schedule(official_input, args.run_input or official_input)
    require(args.stride > 0, "Expected a positive stride")
    steps = args.steps or list(range(args.stride, total + 1, args.stride))
    require(steps and sorted(set(steps)) == steps and 1 <= steps[0] <= steps[-1] <= total,
            "Expected distinct ascending steps within the input schedule")
    if args.normalized and (not args.run_id or not args.audit_id):
        parser.error("--normalized requires --run-id and --audit-id")
    metadata = normalized_metadata(args.run_id, args.audit_id) if args.normalized else None
    field_series = {name: [] for name in metadata["fields"]} if metadata else {}
    fluid, lumen_tets = original_mesh(case, "lumen")
    wall, wall_tets = original_mesh(case, "wall")
    xyz = np.concatenate((fluid, wall))
    tets = np.concatenate((lumen_tets, wall_tets + len(fluid)))
    reference_topology = {1: canonical_tets(lumen_tets), 2: canonical_tets(wall_tets + len(fluid))}
    reference_dets = tet_determinants(xyz, tets)
    require(np.all(reference_dets > 0), "Original tetrahedral orientation is invalid")
    offsets = np.arange(4, 4 * len(tets) + 1, 4)
    lumen_faces = {f"lumen_{tag}": read_face(case, "lumen", f"lumen_{tag}")
                   for tag in ("inlet", "outlet", "wall")}
    wall_inner = read_face(case, "wall", "wall_inner")
    interface_f, interface_s = lumen_faces["lumen_wall"][0], wall_inner[0]
    solid_by_xyz = {tuple(wall[i]): i for i in interface_s}
    require(len(solid_by_xyz) == len(interface_s), "Duplicate wall interface coordinate")
    paired_wall = np.array([solid_by_xyz[tuple(fluid[i])] for i in interface_f])
    require(np.array_equal(np.sort(paired_wall), np.sort(interface_s)), "Interface is not a bijection")
    cap_nodes = {end: lumen_faces[f"lumen_{end}"][0] for end in ("inlet", "outlet")}
    cap_rows = {end: np.isin(interface_f, nodes) for end, nodes in cap_nodes.items()}
    cap_only = {end: np.setdiff1d(nodes, interface_f) for end, nodes in cap_nodes.items()}
    require(all(int(np.count_nonzero(mask)) == 64 for mask in cap_rows.values()), "Unexpected cap intersection")
    interior = ~np.logical_or(cap_rows["inlet"], cap_rows["outlet"])
    manifest = {}
    for row in args.hash_manifest.read_text(encoding="utf-8").splitlines():
        digest, rel = row.split(maxsplit=1)
        name = Path(rel).name
        if name.endswith(".vtu"):
            require(name not in manifest, f"Duplicate hash receipt for {name}")
            manifest[name] = digest

    results = []
    for step in steps:
        path = args.snapshots / f"result_{step:03d}.vtu"
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        require(digest == manifest.get(path.name), f"Snapshot hash mismatch for {path.name}")
        _, arrays = read_vtk(path, "UnstructuredGrid")
        require(np.array_equal(arrays["Points", "Points"], xyz), f"{path.name} changed the source coordinate order")
        connectivity = arrays["Cells", "connectivity"]
        mesh_ids = arrays["CellData", "Mesh_ID"]
        require(connectivity.shape == (4 * len(tets),) and connectivity.dtype.kind == "i"
                and np.array_equal(arrays["Cells", "offsets"], offsets)
                and np.array_equal(arrays["Cells", "types"], np.full(len(tets), 10))
                and mesh_ids.shape == (len(tets),) and set(np.unique(mesh_ids)) == {1, 2},
                f"{path.name} has invalid tetrahedral arrays")
        output_cells = connectivity.reshape(-1, 4)
        require(all(np.array_equal(canonical_tets(output_cells[mesh_ids == region]), original)
                    for region, original in reference_topology.items()),
                f"{path.name} changed the source connectivity or mesh membership")

        velocity = read_field(arrays, "Velocity", xyz.shape)
        pressure = read_field(arrays, "Pressure", (len(xyz),))[:len(fluid)]
        ale = read_field(arrays, "Displacement", xyz.shape)[:len(fluid)]
        solid = read_field(arrays, "FS_Displacement", xyz.shape)[len(fluid):]
        current = np.concatenate((fluid + ale, wall + solid))
        current_dets = tet_determinants(current, tets)
        jacobian = current_dets / reference_dets
        require(np.isfinite(jacobian).all() and np.all(jacobian > 0), f"{path.name} invalid deformation Jacobian")
        flux, fluid_force = fluid_flux_and_interface_force(current[:len(fluid)], velocity[:len(fluid)],
                                                          pressure, lumen_tets, lumen_faces)
        wall_force = wall_interface_force(wall, current[len(fluid):], wall_tets, wall_inner)
        gap = ale[interface_f] - solid[paired_wall]
        if metadata:
            selected = {
                "fluid_velocity": velocity[:len(fluid)], "fluid_pressure": pressure,
                "wall_velocity": velocity[len(fluid):], "wall_displacement": solid,
                "ale_displacement": ale, "interface_motion": solid[paired_wall],
            }
            for name, values in selected.items():
                field_series[name].append(values)
        row = {
            "step": step, "time_from_input_dt": float(step * dt), "sha256": digest,
            "original_cell_order": bool(np.array_equal(output_cells, tets)),
            "fluid_velocity_max": max_vector(velocity[:len(fluid)]),
            "fluid_pressure_range": [float(pressure.min()), float(pressure.max())],
            "solid_velocity_max": max_vector(velocity[len(fluid):]),
            "solid_displacement_max": max_vector(solid), "ale_displacement_max": max_vector(ale),
            "lumen_jacobian_min": float(jacobian[:len(lumen_tets)].min()),
            "wall_jacobian_min": float(jacobian[len(lumen_tets):].min()),
            "interface_velocity_gap_max": max_vector(velocity[interface_f] - velocity[len(fluid) + paired_wall]),
            "interior_interface_mesh_wall_gap_max": max_vector(gap[interior]),
            "lumen_volume": float(current_dets[:len(lumen_tets)].sum() / 6),
            "fluid_absolute_outward_flux": flux,
            "fluid_net_absolute_outward_flux": sum(flux.values()),
            "interface_integrated_cauchy_traction_fluid_outward": fluid_force.tolist(),
            "interface_integrated_piola_traction_wall_outward": wall_force.tolist(),
            "interface_recovered_traction_resultant_sum": (fluid_force + wall_force).tolist(),
        }
        if ("CellData", "Proc_ID") in arrays:
            partitions, counts = np.unique(arrays["CellData", "Proc_ID"], return_counts=True)
            row["partition_ids"] = partitions.tolist()
            row["cells_per_partition_range"] = [int(counts.min()), int(counts.max())]
        for end, mask in cap_rows.items():
            row[end] = {
                "interface_mesh_wall_gap_max": max_vector(gap[mask]),
                "ale_displacement_max": max_vector(ale[interface_f[mask]]),
                "ale_noninterface_nodes": len(cap_only[end]),
                "ale_noninterface_displacement_max": max_vector(ale[cap_only[end]]),
                "wall_axial_displacement_max": float(np.abs(solid[paired_wall[mask], 2]).max()),
                "wall_transverse_displacement_max": max_vector(solid[paired_wall[mask], :2]),
            }
        results.append(row)
    if metadata:
        domains = {
            "fluid": (np.arange(1, len(fluid) + 1), fluid, lumen_tets + 1),
            "wall": (np.arange(1, len(wall) + 1), wall, wall_tets + 1),
            "interface": (interface_f + 1, fluid[interface_f], lumen_faces["lumen_wall"][1] + 1),
        }
        write_normalized(args.normalized, metadata, [row["time_from_input_dt"] for row in results], domains, field_series)
    print(json.dumps({"mesh_commit": COMMIT, "status": "PASS", "checked_native_snapshots": len(results),
                      "fields": results}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
