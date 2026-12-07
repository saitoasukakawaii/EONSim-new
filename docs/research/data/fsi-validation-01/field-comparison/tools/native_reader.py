#!/usr/bin/env python3
"""Read native pipe_3D output and integrate errors on the official P1 meshes."""

import argparse
import csv
import hashlib
import json
import re
import struct
import sys
import zlib
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np


TYPES = {"Float32": "<f4", "Float64": "<f8", "Int32": "<i4", "Int64": "<i8", "UInt8": "u1"}
FIELD_KEYS = ("mesh", "pressure", "structure", "velocity")


def check(condition, message):
    if not condition:
        raise ValueError(message)


class Inputs:
    def __init__(self):
        self.fingerprints = {}

    def read(self, path):
        path = path.resolve()
        raw = path.read_bytes()
        receipt = {"sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw)}
        previous = self.fingerprints.setdefault(str(path), receipt)
        check(previous == receipt, f"{path}: changed during the audit")
        return raw

    def xml(self, path):
        return ET.fromstring(self.read(path))

    def vtk(self, path, requested):
        raw = self.read(path)
        marker = re.search(rb'<AppendedData\s+encoding="raw"\s*>\s*_', raw)
        root = ET.fromstring(raw[:marker.start()] + b"</VTKFile>" if marker else raw)
        check(root.get("byte_order") == "LittleEndian", f"{path}: unexpected byte order")
        if marker:
            check(root.get("compressor") == "vtkZLibDataCompressor"
                  and root.get("header_type", "UInt32") == "UInt32", f"{path}: unsupported binary encoding")
        pieces = root.findall("./*/Piece")
        check(len(pieces) == 1, f"{path}: expected a single VTK piece")
        piece = pieces[0]
        data = {}
        for section in piece:
            for item in section.findall("DataArray"):
                key = section.tag, item.get("Name", "")
                if key not in requested and not (section.tag == "Points" and ("Points", "") in requested):
                    continue
                dtype = np.dtype(TYPES[item.attrib["type"]])
                if item.get("format") == "ascii":
                    values = np.fromstring(item.text or "", sep=" ", dtype=dtype)
                else:
                    check(marker and item.get("format") == "appended", f"{path}: unsupported VTK array")
                    start = marker.end() + int(item.attrib["offset"])
                    count, block_size, tail_size = struct.unpack_from("<3I", raw, start)
                    cursor = start + 12 + count * 4
                    blocks = []
                    for index, (size,) in enumerate(struct.iter_unpack("<I", raw[start + 12:cursor])):
                        decoded = zlib.decompress(raw[cursor:cursor + size])
                        expected = (tail_size or block_size) if index == count - 1 else block_size
                        check(len(decoded) == expected, f"{path}: inconsistent compressed block")
                        blocks.append(decoded)
                        cursor += size
                    values = np.frombuffer(b"".join(blocks), dtype=dtype)
                width = int(item.get("NumberOfComponents", "1"))
                data[("Points", "") if section.tag == "Points" else key] = (
                    values.reshape(-1, width) if width > 1 else values
                )
        check(requested <= data.keys(), f"{path}: missing arrays {requested - data.keys()}")
        return piece, data


def point_arrays(*names):
    return {("PointData", name) for name in names}


def topology_arrays(section):
    return {("Points", ""), (section, "connectivity"), (section, "offsets")}


def grid(piece, data, section="Cells"):
    width = 4 if section == "Cells" else 3
    count = int(piece.attrib["NumberOfCells" if width == 4 else "NumberOfPolys"])
    xyz = data["Points", ""].astype(float)
    cells = data[section, "connectivity"].reshape(count, width)
    offsets = data[section, "offsets"]
    check(len(xyz) == int(piece.attrib["NumberOfPoints"]), "point count")
    check(np.array_equal(offsets, np.arange(1, count + 1) * width), "cell offsets")
    check(np.all((cells >= 0) & (cells < len(xyz))), "cell node range")
    if section == "Cells":
        check(np.array_equal(data[section, "types"], np.full(count, 10)), "expected Tet4 cells")
    return xyz, cells


def cell_keys(cells):
    orderless = np.sort(cells, axis=1)
    return orderless[np.lexsort(orderless.T[::-1])]


def coord_index(xyz):
    indices = {tuple(row): index for index, row in enumerate(xyz)}
    check(len(indices) == len(xyz), "duplicate same-domain coordinates")
    return indices


def tetra_edges(xyz, cells):
    points = xyz[cells]
    return points[:, 1:] - points[:, :1]


def load_mesh(inputs, official):
    mesh = {}
    for name in ("lumen", "wall"):
        root = official / "mesh" / name
        piece, data = inputs.vtk(root / "mesh-complete.mesh.vtu", topology_arrays("Cells") | {("Cells", "types")})
        xyz, cells = grid(piece, data)
        det = np.linalg.det(tetra_edges(xyz, cells))
        check(np.all(det != 0), f"{name}: degenerate official tetrahedron")
        faces = {}
        for path in sorted((root / "mesh-surfaces").glob(f"{name}_*.vtp")):
            face, values = inputs.vtk(path, topology_arrays("Polys") | point_arrays("GlobalNodeID")
                                      | {("CellData", "GlobalElementID")})
            face_xyz, triangles = grid(face, values, "Polys")
            rows = values["PointData", "GlobalNodeID"] - 1
            parents = values["CellData", "GlobalElementID"] - 1
            mapped = rows[triangles]
            check(len(np.unique(rows)) == len(rows) and np.all((rows >= 0) & (rows < len(xyz)))
                  and np.array_equal(face_xyz, xyz[rows]), f"{path}: official face node IDs")
            check(np.all((parents >= 0) & (parents < len(cells)))
                  and np.all(np.any(mapped[:, :, None] == cells[parents, None, :], axis=2)),
                  f"{path}: official parent tetrahedra")
            faces[path.stem] = (rows, mapped)
        mesh[name] = dict(xyz=xyz, cells=cells, det=det, weights=np.abs(det) / 6, faces=faces)
    wall = mesh["wall"]
    lumen = mesh["lumen"]
    on_lumen, lumen_tri = lumen["faces"]["lumen_wall"]
    on_wall, wall_tri = wall["faces"]["wall_inner"]
    lookup = coord_index(lumen["xyz"])
    pairs = np.array([lookup[tuple(row)] for row in wall["xyz"][on_wall]])
    check(np.array_equal(np.sort(pairs), np.sort(on_lumen)), "official interface point correspondence")
    transfer = np.full(len(wall["xyz"]), -1)
    transfer[on_wall] = pairs
    check(np.array_equal(cell_keys(lumen_tri), cell_keys(transfer[wall_tri])), "official interface face correspondence")
    exclusive_wall = transfer < 0
    lumen_count = len(lumen["xyz"])
    transfer[exclusive_wall] = lumen_count + np.arange(np.count_nonzero(exclusive_wall))
    joined_count = lumen_count + np.count_nonzero(exclusive_wall)
    for domain, joined_rows in ((lumen, np.arange(lumen_count)), (wall, transfer)):
        domain["from_joined"] = np.full(joined_count, -1)
        domain["from_joined"][joined_rows] = np.arange(len(joined_rows))
    tri_xyz = wall["xyz"][wall_tri]
    area = 0.5 * np.linalg.norm(np.cross(tri_xyz[:, 1] - tri_xyz[:, 0], tri_xyz[:, 2] - tri_xyz[:, 0]), axis=1)
    inlet = np.intersect1d(on_wall, wall["faces"]["wall_inlet"][0])
    outlet = np.intersect1d(on_wall, wall["faces"]["wall_outlet"][0])
    rims = np.union1d(inlet, outlet)
    check(len(rims) == len(inlet) + len(outlet), "inlet and outlet intersections overlap")
    all_wall = np.arange(len(wall["xyz"]))
    boundary = np.unique(np.concatenate([face[0] for face in wall["faces"].values()]))
    groups = dict(wall_volume_interior=np.setdiff1d(all_wall, boundary),
                  wall_off_interface=np.setdiff1d(all_wall, on_wall),
                  wall_all=all_wall, interface_without_rims=np.setdiff1d(on_wall, rims),
                  interface_all=on_wall, end_rims=rims, inlet_rim=inlet, outlet_rim=outlet)
    return mesh, groups, pairs, wall_tri, area


def sv_snapshot(inputs, path, mesh):
    names = ("Velocity", "Pressure", "FS_Displacement", "Displacement")
    piece, data = inputs.vtk(path, topology_arrays("Cells") | {("Cells", "types"), ("CellData", "Mesh_ID")}
                             | point_arrays(*names))
    xyz, cells = grid(piece, data)
    fields = {}
    mesh_id = data["CellData", "Mesh_ID"]
    check(set(np.unique(mesh_id)) == {1, 2}, f"{path}: volume labels")
    for ident, name in enumerate(("lumen", "wall"), 1):
        domain = mesh[name]
        indices = np.unique(cells[mesh_id == ident])
        lookup = coord_index(xyz[indices])
        rows = indices[[lookup[tuple(row)] for row in domain["xyz"]]]
        to_official = np.full(len(xyz), -1)
        to_official[rows] = np.arange(len(rows))
        check(len(indices) == len(rows) and np.array_equal(
            cell_keys(to_official[cells[mesh_id == ident]]), cell_keys(domain["cells"])), f"{path}: {name} topology")
        keys = {"velocity": "Velocity", "pressure": "Pressure", "mesh_displacement": "Displacement"}
        if name == "wall":
            keys = {"velocity": "Velocity", "displacement": "FS_Displacement", "mesh_displacement": "Displacement"}
        fields[name] = {key: data["PointData", val][rows] for key, val in keys.items()}
    return fields


def sv_restart(inputs, path, step, values=None):
    """Decode the native 772 direct-access, little-endian restart records."""
    raw = inputs.read(path)
    ranks = struct.unpack_from("<i", raw)[0]
    check(ranks > 0 and len(raw) % ranks == 0, f"{path}: invalid record stride")
    stride = len(raw) // ranks
    times = set()
    lookup = {}
    for rank in range(ranks):
        offset = rank * stride
        nproc, equations, domains, points, cplbc, dofs, displ, saved_step, time = struct.unpack_from(
            "<8id", raw, offset)
        check((nproc, equations, domains, cplbc, dofs, displ, saved_step) == (ranks, 2, 2, 0, 7, 1, step),
              f"{path}: rank {rank} restart stamp")
        times.add(time)
        # 8 integers, time and elapsed, two initial residual norms, and no cplBC state.
        check(points > 0 and 64 + 3 * points * dofs * 8 <= stride, f"{path}: rank {rank} restart dimensions")
        if values is None:
            continue
        velocity, acceleration, displacement = np.frombuffer(
            raw, "<f8", 3 * points * dofs, offset + 64).reshape(3, points, dofs)
        # These seven values also appear in VTU. Use the native mesh velocity and
        # acceleration only after the decoded fields register to the VTU tuples.
        for y, a, d in zip(velocity, acceleration, displacement):
            key = (*y[:4], *d[4:])
            existing = lookup.setdefault(key, np.r_[y[4:], a[4:]])
            check(np.array_equal(existing[:3], y[4:]) and np.array_equal(existing[3:], a[4:]),
                  f"{path}: ambiguous VTU tuple for restart velocity or acceleration")
    check(len(times) == 1, f"{path}: restart time differs across ranks")
    time = times.pop()
    if values is None:
        return time, ranks, None
    all_keys = np.column_stack((values["velocity"], values["pressure"], values["mesh_displacement"]))
    matched = np.array([lookup[tuple(row)] for row in all_keys])
    return time, ranks, {"mesh_velocity": matched[:, :3], "mesh_acceleration": matched[:, 3:]}


def eon_snapshot(inputs, file, name, domain):
    pieces = inputs.xml(file).findall(".//PUnstructuredGrid/Piece")
    files = [file.parent / part.attrib["Source"] for part in pieces]
    check(files and len(set(files)) == len(files), f"{file}: invalid parallel piece roster")
    if name == "lumen":
        names = ("velocity", "pressure", "mesh_displacement", "mesh_velocity")
        disp = "mesh_displacement"
    else:
        names = ("velocity", "displacement")
        disp = "displacement"
    req = topology_arrays("Cells") | {("Cells", "types")} | point_arrays("mesh_node_id", *names)
    present = np.zeros(len(domain["xyz"]), dtype=bool)
    fields = {}
    connectivities = []
    for path in files:
        piece, data = inputs.vtk(path, req)
        xyz, connectivity = grid(piece, data)
        joined = data["PointData", "mesh_node_id"] - 1
        from_joined = domain["from_joined"]
        check(len(np.unique(joined)) == len(joined) and np.all((joined >= 0) & (joined < len(from_joined))),
              f"{path}: node IDs")
        rows = from_joined[joined]
        selected = rows >= 0
        nodes = rows[selected]
        check(np.all(rows[connectivity] >= 0), f"{path}: wrong-domain cell")
        # EONSim writes current coordinates, as well as the displacement from the official mesh.
        np.testing.assert_allclose(xyz[selected], domain["xyz"][nodes] + data["PointData", disp][selected],
                                   rtol=0, atol=4e-13,
                                   err_msg=f"{path}: official node registration")
        connectivities.append(rows[connectivity])
        for key in names:
            values = data["PointData", key][selected]
            combined = fields.setdefault(key, np.full((len(present),) + values.shape[1:], np.nan))
            np.testing.assert_array_equal(combined[nodes[present[nodes]]], values[present[nodes]],
                                          err_msg=f"{path}: shared-rank field {key}")
            combined[nodes] = values
        present[nodes] = True
    check(np.all(present) and np.array_equal(cell_keys(np.concatenate(connectivities)), cell_keys(domain["cells"])),
          f"{file}: official volume topology")
    return fields


def fit(displacement, velocity, dt, rows):
    x = (dt * velocity[rows]).ravel()
    y = displacement[rows].ravel()
    h2 = float(x @ x)
    dnorm = float(np.linalg.norm(y))
    c = float(y @ x) / h2 if h2 else None
    return {"nodes": len(rows), "components": len(x),
            "nonzero_velocity_nodes": int(np.count_nonzero(np.any(velocity[rows] != 0, axis=1))),
            "c": c, "normalized_remainder": float(np.linalg.norm(y - c * x) / dnorm) if c is not None and dnorm else None,
            "displacement_l2_nodes": dnorm, "dt_times_velocity_l2_nodes": h2**0.5}


def mass_norm2(values, cells, weights):
    value_at_nodes = values.reshape(len(values), -1)[cells]
    squared_nodes = np.sum(value_at_nodes**2, axis=(1, 2))
    squared_sum = np.sum(value_at_nodes.sum(axis=1)**2, axis=1)
    width = cells.shape[1]
    return float(weights @ (squared_nodes + squared_sum) / (width * (width + 1)))


def error_norms(reference, candidate, cells, weights):
    l2 = mass_norm2(candidate - reference, cells, weights)**0.5
    reference_l2 = mass_norm2(reference, cells, weights)**0.5
    return {"absolute_rms": l2 / float(np.sum(weights))**0.5,
            "relative_l2": l2 / reference_l2 if reference_l2 else None,
            "absolute_l2": l2, "reference_l2": reference_l2}


def jacobian(displacement, domain):
    cells = domain["cells"]
    gradients = tetra_edges(domain["xyz"], cells) + tetra_edges(displacement, cells)
    values = np.linalg.det(gradients) / domain["det"]
    return {"min": float(np.min(values)), "max": float(np.max(values)),
            "nonpositive": int(np.count_nonzero(values <= 0)),
            "argmin_official_cell_1based": int(np.argmin(values)) + 1}


def max_norm(values):
    return float(np.max(np.linalg.norm(values, axis=1)))


def normalized_defect(observed, predicted):
    scale = np.linalg.norm(observed.ravel())
    return float(np.linalg.norm((observed - predicted).ravel()) / scale) if scale else None


def parse_eon_history(inputs, run, stem):
    history = list(csv.DictReader(inputs.read(run / f"{stem}.csv").decode().splitlines()))
    pending = {}
    accepted = {}
    for line in inputs.read(run / "solver.stdout").decode().splitlines():
        if line.startswith("field_residual "):
            values = dict(word.split("=", 1) for word in line.split()[1:])
            name = values.pop("name")
            pending[name] = {key: float(value) for key, value in values.items()}
        elif line.startswith("fsi_step="):
            values = dict(word.split("=", 1) for word in line.split() if "=" in word)
            step = int(values["fsi_step"])
            row = history[step - 1]
            check(step == len(accepted) + 1 and int(row["step"]) == step and set(pending) == set(FIELD_KEYS),
                  f"step {step}: solver field reports or history indexing")
            for key in ("time", "accepted_dt", "evaluation_time", "endpoint_min_fluid_j",
                        "endpoint_min_solid_j", "residual"):
                check(float(row[key]) == float(values[key]), f"step {step}: CSV/log disagreement on {key}")
            for name, field in pending.items():
                check(field["accepted"] == 1 and field["rms"] <= field["limit"]
                      and field["constraint_max"] <= field["constraint_limit"],
                      f"step {step}: {name} field gate failed")
            accepted[step] = {**{key: float(value) for key, value in row.items() if value},
                              "field_residual": pending}
            pending = {}
    check(len(accepted) == len(history), "EONSim CSV/log accepted count disagreement")
    return accepted


def parse_sv_history(inputs, run, official):
    deck = inputs.read(run.parent / "svFSI.inp").decode()
    check(deck == inputs.read(official / "svFSI.inp").decode(), "svFSI run deck differs from pinned official deck")
    dt = float(re.search(r"^Time step size:\s*([^\s]+)", deck, re.M)[1])
    rho = float(re.search(r"^Spectral radius of infinite time step:\s*([^\s]+)", deck, re.M)[1])
    check(re.search(r"^Continue previous simulation:\s*0\s*$", deck, re.M), "expected cold-start svFSI")
    check(re.search(r"^Increment in saving VTK files:\s*1\s*$", deck, re.M), "expected svFSI output every step")
    terminal = {}
    for line in inputs.read(run / "histor.dat").decode().splitlines():
        match = re.match(r"^\s*(FS|MS)\s+(\d+)-(\d+)(s?)\s+\S+\s+\[([^\]]+)\]", line)
        if match:
            name, step, count, wrote, metrics = match.groups()
            _, residual, relative_to_first_step, linear = map(float, metrics.split())
            terminal.setdefault(int(step), {})[name] = {
                "iterations": int(count), "saved_vtu": bool(wrote), "step_relative_residual": residual,
                "relative_to_first_step": relative_to_first_step, "linear_relative_residual": linear}
    return dt, rho, terminal


def pvd_series(inputs, file):
    result = {}
    for data in inputs.xml(file).findall(".//Collection/DataSet"):
        path = file.parent / data.attrib["file"]
        step = int(re.search(r"_step(\d+)(?:_solid)?\.pvtu$", path.name)[1])
        check(step not in result, f"{file}: duplicate step")
        result[step] = (float(data.attrib["timestep"]), path)
    return result


def interface_motion(reference, candidate, groups, pairs):
    wall_interface = groups["interface_all"]
    outputs = {}
    for label, fields in (("svfsi", reference), ("eonsim", candidate)):
        src = fields["lumen"]
        wall = fields["wall"]
        wall_local = {node: row for row, node in enumerate(wall_interface)}
        outputs[label] = {}
        for region in ("interface_all", "interface_without_rims", "inlet_rim", "outlet_rim"):
            right = groups[region]
            left = pairs[[wall_local[node] for node in right]]
            data = {"nodes": len(right), "wall_displacement_max": max_norm(wall["displacement"][right]),
                    "ale_displacement_max": max_norm(src["mesh_displacement"][left]),
                    "wall_speed_max": max_norm(wall["velocity"][right]),
                    "ale_wall_displacement_jump_max": max_norm(src["mesh_displacement"][left] - wall["displacement"][right]),
                    "fluid_wall_velocity_jump_max": max_norm(src["velocity"][left] - wall["velocity"][right]),
                    "wall_axial_displacement_max": float(np.max(np.abs(wall["displacement"][right, 2])))}
            if "mesh_velocity" in src:
                data["ale_wall_velocity_jump_max"] = max_norm(src["mesh_velocity"][left] - wall["velocity"][right])
            outputs[label][region] = data
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--official-case", type=Path, required=True)
    parser.add_argument("--sv-output", type=Path, required=True, help="svFSI 32-procs directory")
    parser.add_argument("--eon-output", type=Path, required=True, help="EONSim run directory")
    parser.add_argument("--eon-stem", default="eonsim_pipe3d")
    parser.add_argument("--steps", type=int, default=8, help="number of reference endpoints")
    parser.add_argument("--eon-stride", type=int, default=1, help="candidate steps per reference step")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    check(args.steps > 0 and args.eon_stride > 0, "steps and stride must be positive")
    inputs = Inputs()
    mesh, groups, pairs, triangles, area = load_mesh(inputs, args.official_case)
    lumen = mesh["lumen"]
    lumen_boundary = np.unique(np.concatenate([face[0] for face in lumen["faces"].values()]))
    interior = np.setdiff1d(np.arange(len(lumen["xyz"])), lumen_boundary)
    reference_dt, rho, sv_history = parse_sv_history(inputs, args.sv_output, args.official_case)
    history = parse_eon_history(inputs, args.eon_output, args.eon_stem)
    series = {name: pvd_series(inputs, args.eon_output / f"{args.eon_stem}{suffix}.pvd")
              for name, suffix in (("lumen", ""), ("wall", "_solid"))}
    report = {"python": sys.version.split()[0], "numpy": np.__version__, "sv_dt": reference_dt,
              "sv_rho_infinity": rho, "eon_stride": args.eon_stride, "endpoints": []}
    for step in range(1, args.steps + 1):
        target = step * reference_dt
        eon_step = step * args.eon_stride
        erow = history[eon_step]
        check(erow["time_order"] > 0 and abs(erow["time"] - target) <= 1e-14, "unmatched EONSim endpoint")
        srow = sv_history[step]
        check(set(srow) == {"FS", "MS"} and any(row["saved_vtu"] for row in srow.values()),
              "svFSI history does not record this endpoint write")
        reference = sv_snapshot(inputs, args.sv_output / f"result_{step:03d}.vtu", mesh)
        sv_time, ranks, restart = sv_restart(inputs, args.sv_output / f"stFile_{step:03d}.bin", step,
                                             reference["lumen"] if step == 1 else None)
        check(abs(sv_time - target) <= 1e-14, f"step {step}: svFSI restart endpoint mismatch")
        candidate = {}
        for name, records in series.items():
            time, file = records[eon_step]
            check(abs(time - target) <= 1e-14, f"{file}: PVD endpoint mismatch")
            candidate[name] = eon_snapshot(inputs, file, name, mesh[name])
        if step == 1:
            report["first_shared_endpoint_wall_fit"] = {
                "svfsi": {key: fit(reference["wall"]["displacement"], reference["wall"]["velocity"], reference_dt, rows)
                          for key, rows in groups.items()},
                "eonsim": {key: fit(candidate["wall"]["displacement"], candidate["wall"]["velocity"], target, rows)
                           for key, rows in groups.items()},
            }
            report["first_shared_endpoint_ale_on_interface_fit"] = {
                "svfsi_ale_d_against_wall_endpoint_v": fit(reference["lumen"]["mesh_displacement"],
                                                            reference["lumen"]["velocity"], reference_dt, pairs),
                "eonsim_ale_d_against_mesh_endpoint_v": fit(candidate["lumen"]["mesh_displacement"],
                                                           candidate["lumen"]["mesh_velocity"], target, pairs),
            }
            src = reference["lumen"]
            src["mesh_velocity"] = restart["mesh_velocity"]
            eon = candidate["lumen"]
            alpha_f = 1 / (1 + rho)
            audits = {}
            for region, rows, alpha_m in (("strict_lumen_interior", interior, (2 - rho) / (1 + rho)),
                                           ("interface", pairs, 0.5 * (3 - rho) / (1 + rho))):
                gamma = 0.5 + alpha_m - alpha_f
                beta = 0.25 * (1 + alpha_m - alpha_f)**2
                a = restart["mesh_acceleration"][rows]
                w = src["mesh_velocity"][rows]
                d = src["mesh_displacement"][rows]
                audits[region] = {
                    "svfsi_restart_fit": fit(src["mesh_displacement"], src["mesh_velocity"], reference_dt, rows),
                    "eonsim_vtu_fit": fit(eon["mesh_displacement"], eon["mesh_velocity"], target, rows),
                    "svfsi_beta_over_gamma": beta / gamma,
                    "svfsi_d_minus_beta_dt2_a_relative": normalized_defect(d, beta * reference_dt**2 * a),
                    "svfsi_w_minus_gamma_dt_a_relative": normalized_defect(w, gamma * reference_dt * a),
                }
            report["first_ale_restart_check"] = audits
        fields = {}
        for label, name, key in (
            ("fluid_velocity", "lumen", "velocity"), ("pressure", "lumen", "pressure"),
            ("wall_velocity", "wall", "velocity"), ("wall_displacement", "wall", "displacement"),
            ("ale_displacement", "lumen", "mesh_displacement"), ("interface_displacement", "wall", "displacement"),
        ):
            cells, weights = (triangles, area) if label == "interface_displacement" else (
                mesh[name]["cells"], mesh[name]["weights"])
            fields[label] = error_norms(reference[name][key], candidate[name][key], cells, weights)
        quality = {}
        for label, values in (("svfsi", reference), ("eonsim", candidate)):
            quality[label] = {name: jacobian(values[name][key], mesh[name])
                              for name, key in (("lumen", "mesh_displacement"), ("wall", "displacement"))}
            check(all(row["nonpositive"] == 0 for row in quality[label].values()), f"negative endpoint J in {label}")
        for name, log_key in (("lumen", "endpoint_min_fluid_j"), ("wall", "endpoint_min_solid_j")):
            check(abs(erow[log_key] - quality["eonsim"][name]["min"]) <= 2e-11,
                  f"step {step}: disagreeing endpoint J for {name}")
        report["endpoints"].append(dict(sv_step=step, eon_step=eon_step, time=target, sv_restart_time=sv_time,
                                         sv_restart_ranks=ranks, fields=fields,
                                         jacobian=quality, interface=interface_motion(reference, candidate, groups, pairs),
                                         eon_reported_history=erow, sv_reported_residual=srow))
    report["inputs"] = inputs.fingerprints
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
