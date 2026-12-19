"""Stream endpoint observables and same-mesh P1 metrics from native pipe_3D VTK."""

import argparse
import csv
import io
import json
import math
import struct
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np

import native_reader as vtk
from section_pressure import section_weights


FACE_TAGS = dict(lumen_inlet=1, lumen_wall=2, lumen_outlet=3, wall_inlet=11,
                 wall_inner=12, wall_outlet=13, wall_outer=14)
SECTIONS = (1, 5, 9)
ANCHORS = (1, 4, 20, 80)
TIME_ATOL = 1e-14


class Inputs(vtk.Inputs):
    """Apply the volume-label check while reusing the vetted native decoder."""

    region_tag = None

    def vtk(self, path, requested):
        key = ("CellData", "physical_tag")
        if self.region_tag is not None:
            requested = requested | {key}
        piece, data = super().vtk(path, requested)
        if self.region_tag is not None:
            tags = data[key]
            vtk.check(len(tags) == int(piece.attrib["NumberOfCells"]) and np.all(tags == self.region_tag),
                      f"{path}: expected physical region {self.region_tag}")
        return piece, data


def restart_clock(path, step):
    """Check each rank's native restart header by seeking directly to its record."""
    stride, rem = divmod(path.stat().st_size, 32)
    vtk.check(not rem and stride >= 64, f"{path}: restart length")
    stamps = []
    with path.open("rb") as stream:
        for rank in range(32):
            stream.seek(rank * stride)
            nproc, neq, ndom, npts, cpl, dofs, disp, index, time = struct.unpack("<8id", stream.read(40))
            vtk.check((nproc, neq, ndom, cpl, dofs, disp, index) == (32, 2, 2, 0, 7, 1, step)
                      and npts > 0 and 64 + npts * dofs * 24 <= stride, f"{path}: rank {rank} restart stamp")
            stamps.append(time)
    vtk.check(len(set(stamps)) == 1, f"{path}: different times across ranks")
    return stamps[0]


def oriented_faces(inputs, official, mesh):
    """Orient the triangles using their opposite tetrahedron vertex."""
    result = {}
    request = {("CellData", "GlobalElementID")}
    all_names = {face for domain in mesh.values() for face in domain["faces"]}
    vtk.check(all_names == FACE_TAGS.keys(), f"unexpected official boundary names: {all_names}")
    for name, domain in mesh.items():
        xyz, cells = domain["xyz"], domain["cells"]
        for label, (rows, triangles) in domain["faces"].items():
            path = official / "mesh" / name / "mesh-surfaces" / f"{label}.vtp"
            _, arrays = inputs.vtk(path, request)
            parents = arrays["CellData", "GlobalElementID"] - 1
            corners = cells[parents]
            opposite = ~np.any(corners[:, :, None] == triangles[:, None, :], axis=2)
            vtk.check(np.all(opposite.sum(axis=1) == 1), f"{label}: boundary parent")
            vectors = area_vectors(xyz, triangles)
            inward = np.einsum("ij,ij->i", vectors, xyz[corners[opposite]] - xyz[triangles[:, 0]]) > 0
            oriented = triangles.copy()
            oriented[inward] = oriented[inward][:, [0, 2, 1]]
            result[label] = dict(rows=rows, triangles=oriented, parents=parents,
                                 input_orientation_flips=int(inward.sum()))
    return result


def cut_section(xyz, cells, height):
    """Build a reference-plane triangulation with explicit edge interpolation."""
    all_z = xyz[cells, 2]
    cut = cells[(all_z.min(axis=1) < height) & (all_z.max(axis=1) >= height)]
    by_edge, coordinates, nodes, fractions, tris = {}, [], [], [], []
    for cell in cut:
        z = xyz[cell, 2]
        polygon = set()
        for first in cell[z < height]:
            for second in cell[z >= height]:
                key = tuple(sorted((int(first), int(second)))) if xyz[second, 2] != height else (int(second), int(second))
                if key not in by_edge:
                    by_edge[key] = len(coordinates)
                    a, b = key
                    f = (height - xyz[a, 2]) / (xyz[b, 2] - xyz[a, 2]) if a != b else 0.0
                    coordinates.append((1 - f) * xyz[a, :2] + f * xyz[b, :2])
                    nodes.append(key)
                    fractions.append(f)
                polygon.add(by_edge[key])
        if len(polygon) < 3:
            continue
        indices = np.array(sorted(polygon))
        positions = np.asarray([coordinates[idx] for idx in indices])
        delta = positions - positions.mean(axis=0)
        corners = indices[np.argsort(np.arctan2(delta[:, 1], delta[:, 0]))]
        tris.extend((corners[0], corners[i], corners[i + 1]) for i in range(1, len(corners) - 1))
    xy, nodes, f, triangles = map(np.asarray, (coordinates, nodes, fractions, tris))
    delta = xy[triangles[:, 1:]] - xy[triangles[:, :1]]
    area = abs(delta[:, 0, 0] * delta[:, 1, 1] - delta[:, 0, 1] * delta[:, 1, 0]) / 2
    good = area > 0
    triangles, area = triangles[good], area[good]
    nodal = np.bincount(triangles.ravel(), np.repeat(area / 3, 3), minlength=len(nodes))
    weight = (np.bincount(nodes[:, 0], nodal * (1 - f), minlength=len(xyz))
              + np.bincount(nodes[:, 1], nodal * f, minlength=len(xyz)))
    independent = section_weights(xyz, cells, height)
    np.testing.assert_allclose(weight, independent, atol=2e-14, rtol=1e-11)
    return dict(xy=xy, nodes=nodes, fraction=f, triangles=triangles,
                weight=weight, independent=independent, area=float(area.sum()))


def area_vectors(xyz, faces):
    a, b, c = xyz[faces].transpose(1, 0, 2)
    return 0.5 * np.cross(b - a, c - a)


def interval_flux(initial, final, u_initial, u_final, triangles, dt):
    """Integrate P1 boundary flux and mesh sweep along straight endpoint paths."""
    a0, a1 = (area_vectors(x, triangles) for x in (initial, final))
    am = area_vectors(0.5 * (initial + final), triangles)
    displacement = (final - initial)[triangles].mean(axis=1)
    f0 = dt * u_initial[triangles].mean(axis=1) - displacement
    f1 = dt * u_final[triangles].mean(axis=1) - displacement
    sweep = np.sum(displacement * (a0 + 4 * am + a1)) / 6
    relative = np.sum(f0 * (a0 + 2 * am) + f1 * (a1 + 2 * am)) / 6
    return float(sweep), float(relative)


def record(fields, previous, mesh, wall_rows, fluid_rows, faces, sections, time, last_time):
    """Integrate physical quantities with reference or current measures as labelled."""
    for name, domain in fields.items():
        for key, values in domain.items():
            shape = (len(mesh[name]["xyz"]),) + (() if key == "pressure" else (3,))
            vtk.check(values.shape == shape and np.isfinite(values).all(), f"{name}/{key}: invalid field")
    fluid, wall = fields["lumen"], fields["wall"]
    p, u = fluid["pressure"], fluid["velocity"]
    d, dm = wall["displacement"], fluid["mesh_displacement"]
    geom, old_geom, volumes = {}, {}, {}
    for name, displacement, key in (("lumen", dm, "mesh_displacement"), ("wall", d, "displacement")):
        domain = mesh[name]
        geom[name] = domain["xyz"] + displacement
        old_geom[name] = domain["xyz"] + (previous[name][key] if previous else 0)
        det = np.linalg.det(vtk.tetra_edges(geom[name], domain["cells"]))
        ratio = det / domain["det"]
        vtk.check(np.isfinite(ratio).all() and np.min(ratio) > 0, f"{name}: folded tetrahedron at {time}")
        volumes[name] = dict(current=float(np.abs(det).sum() / 6), min_j=float(np.min(ratio)),
                             max_j=float(np.max(ratio)))
    prior_velocity = previous["lumen"]["velocity"] if previous else np.zeros_like(u)
    surfaces = {}
    for label, face in faces.items():
        name = label.split("_", 1)[0]
        tri = face["triangles"]
        vectors = area_vectors(geom[name], tri)
        areas = np.linalg.norm(vectors, axis=1)
        wall_motion = dm if name == "lumen" else d
        value = dict(area=float(areas.sum()), displacement_max=vtk.max_norm(wall_motion[face["rows"]]))
        velocity = u if name == "lumen" else wall["velocity"]
        value["outward_velocity_flux"] = float(np.sum(velocity[tri].mean(axis=1) * vectors))
        if name == "lumen":
            pressure = p[tri].mean(axis=1)
            value["current_area_pressure_mean"] = float(areas @ pressure / areas.sum())
            value["pressure_traction_resultant"] = np.sum(-pressure[:, None] * vectors, axis=0).tolist()
            if label == "lumen_wall":
                parent_cells = mesh[name]["cells"][face["parents"]]
                grad = np.linalg.solve(vtk.tetra_edges(geom[name], parent_cells),
                                       vtk.tetra_edges(u, parent_cells)).transpose(0, 2, 1)
                viscous = 0.04 * (grad + grad.transpose(0, 2, 1))
                stress_force = np.einsum("ijk,ik->j", viscous, vectors)
                value["viscous_traction_resultant"] = stress_force.tolist()
                value["total_fluid_traction_resultant"] = (stress_force + value["pressure_traction_resultant"]).tolist()
            if last_time is not None:
                sweep, relative = interval_flux(old_geom[name], geom[name], prior_velocity, u,
                                                tri, time - last_time)
                value.update(interval_mesh_sweep=sweep, interval_relative_fluid_volume=relative)
        surfaces[label] = value
    jumps = dict(wall_displacement_max=vtk.max_norm(d[wall_rows]),
                 ale_wall_displacement_jump_max=vtk.max_norm(dm[fluid_rows] - d[wall_rows]),
                 fluid_wall_velocity_jump_max=vtk.max_norm(u[fluid_rows] - wall["velocity"][wall_rows]))
    if "mesh_velocity" in fluid:
        jumps["ale_wall_velocity_jump_max"] = vtk.max_norm(fluid["mesh_velocity"][fluid_rows] - wall["velocity"][wall_rows])
    for end in ("inlet", "outlet"):
        rim = np.intersect1d(wall_rows, faces[f"wall_{end}"]["rows"])
        vtk.check(len(rim) > 0, f"{end}: empty wall rim")
        jumps[f"{end}_rim_wall_axial_displacement_max"] = float(np.max(abs(d[rim, 2])))
    means = {}
    for z, cut in sections.items():
        q = float(cut["weight"] @ p / cut["area"])
        cross = float(cut["independent"] @ p / cut["independent"].sum())
        vtk.check(math.isclose(q, cross, abs_tol=2e-10, rel_tol=1e-11), f"Z={z}: pressure quadrature disagrees")
        means[str(z)] = dict(area_mean=q, crosscheck_difference=q - cross)
    return dict(volumes=volumes, faces=surfaces, interface=jumps, wall_displacement_max=vtk.max_norm(d),
                sections=means)


def boundary_manifest(inputs, grid, name, domain):
    """Audit the PVTU boundary triangulation in official per-domain node IDs."""
    file = grid.with_name(f"{grid.stem}_boundary.pvtu")
    root = inputs.xml(file)
    files = [file.parent / piece.attrib["Source"] for piece in root.findall(".//PUnstructuredGrid/Piece")]
    vtk.check(len(set(files)) == len(files) == 32, f"{file}: boundary roster")
    req = {(section, label) for section, label in (("Cells", "types"), ("Cells", "offsets"),
           ("Cells", "connectivity"), ("CellData", "physical_tag"), ("PointData", "mesh_node_id"))}
    tags = defaultdict(list)
    for path in files:
        piece, data = inputs.vtk(path, req)
        count = int(piece.attrib["NumberOfCells"])
        if count == 0:
            continue
        cells = data["Cells", "connectivity"].reshape(count, 3)
        ids = data["PointData", "mesh_node_id"] - 1
        labels = data["CellData", "physical_tag"]
        vtk.check(np.all((ids >= 0) & (ids < len(domain["from_joined"])))
                  and len(ids) == int(piece.attrib["NumberOfPoints"])
                  and np.all((cells >= 0) & (cells < len(ids)))
                  and np.array_equal(data["Cells", "offsets"], 3 * np.arange(1, count + 1))
                  and np.all(data["Cells", "types"] == 5) and len(labels) == count, f"{path}: Tri3 schema")
        rows = domain["from_joined"][ids[cells]]
        vtk.check(np.all(rows >= 0), f"{path}: boundary contains foreign node")
        for tag in np.unique(labels):
            tags[int(tag)].append(rows[labels == tag])
    expected = {FACE_TAGS[label]: label for label in domain["faces"]}
    coupled = FACE_TAGS["lumen_wall" if name == "lumen" else "wall_inner"]
    vtk.check(set(tags) in (set(expected), set(expected) - {coupled}), f"{file}: boundary tags {sorted(tags)}")
    for tag in tags:
        label = expected[tag]
        actual = vtk.cell_keys(np.concatenate(tags[tag]))
        target = vtk.cell_keys(domain["faces"][label][1])
        vtk.check(np.array_equal(actual, target), f"{file}: triangle registration for {label}")
    return {expected[tag]: len(domain["faces"][expected[tag]][1]) for tag in tags}


def gmsh_boundary(inputs, path, domain):
    """Check the input labels, including the FSI interface omitted from exterior VTK."""
    lines = inputs.read(path).decode("ascii").splitlines()
    start = lines.index("$Nodes") + 1
    count = int(lines[start])
    nodes = [line.split() for line in lines[start + 1:start + count + 1]]
    xyz = np.asarray([row[1:] for row in nodes], dtype=float)
    index = vtk.coord_index(domain["xyz"])
    convert = {int(row[0]): index[tuple(coord)] for row, coord in zip(nodes, xyz)}
    vtk.check(count == len(domain["xyz"]) == len(set(convert.values())), f"{path}: Gmsh node registration")
    triangles = defaultdict(list)
    start = lines.index("$Elements") + 1
    for line in lines[start + 1:start + int(lines[start]) + 1]:
        _, kind, ntag, *data = map(int, line.split())
        if kind == 2:
            vtk.check(ntag >= 1 and len(data) == ntag + 3, f"{path}: invalid labelled input triangle")
            triangles[data[0]].append([convert[i] for i in data[ntag:]])
    expected = {FACE_TAGS[label]: label for label in domain["faces"]}
    vtk.check(triangles.keys() == expected.keys(), f"{path}: Gmsh face tags")
    for tag, label in expected.items():
        np.testing.assert_array_equal(vtk.cell_keys(np.asarray(triangles[tag])),
                                      vtk.cell_keys(domain["faces"][label][1]), err_msg=f"{path}: {label}")
    return {label: len(triangles[tag]) for tag, label in expected.items()}


def error_metrics(reference, candidate, mesh, interface_cells, interface_area, wall_rows, fluid_rows):
    fields = {}
    specifications = [
        ("fluid_velocity", "lumen", "velocity"),
        ("fluid_pressure", "lumen", "pressure"),
        ("wall_velocity", "wall", "velocity"),
        ("wall_displacement", "wall", "displacement"),
        ("ale_displacement", "lumen", "mesh_displacement"),
        ("interface_motion", "wall", "displacement"),
    ]
    for label, name, key in specifications:
        r, c = (source[name][key] for source in (reference, candidate))
        cells, measure = mesh[name]["cells"], mesh[name]["weights"]
        if label == "interface_motion":
            cells, measure = interface_cells, interface_area
        diff = c - r
        result = vtk.error_norms(r, c, cells, measure)
        nodal = np.linalg.norm(diff, axis=1) if diff.ndim == 2 else abs(diff)
        if label == "interface_motion":
            ordered_rows = np.argsort(fluid_rows)
            index = int(np.argmax(nodal[wall_rows[ordered_rows]]))
            fid, wid = fluid_rows[ordered_rows[index]], wall_rows[ordered_rows[index]]
            node, maximum = fid + 1, nodal[wid]
        else:
            idx = int(np.argmax(nodal))
            node, maximum = idx + 1, nodal[idx]
        result.update(maximum_absolute_error=float(maximum), maximum_node_id=int(node))
        fields[label] = result
    return fields


def eon_endpoints(inputs, spec, dt, steps):
    endpoints = {}
    if spec.get("build_receipt"):
        for key, expected in (("source.commit", spec["commit"]), ("eonsim.sha256", spec["binary_sha256"])):
            value = inputs.read(Path(spec["build_receipt"]) / key).decode().split()[0]
            vtk.check(value == expected, f"{spec['label']}: unexpected {key}")
    for segment in spec["segments"]:
        run = Path(segment["path"])
        stage = Path(segment.get("stage", run.parent))
        stem = segment.get("stem", spec.get("stem", "eonsim_pipe3d"))
        exit_raw = inputs.read(run / "run.exit").decode().strip()
        vtk.check(exit_raw == "0", f"{run}: run.exit {exit_raw!r}")
        csv_rows = {int(r["step"]): r for r in csv.DictReader(inputs.read(run / f"{stem}.csv").decode().splitlines())}
        series = {name: vtk.pvd_series(inputs, run / f"{stem}{suffix}.pvd")
                  for name, suffix in (("lumen", ""), ("wall", "_solid"))}
        source = run / "source.commit"
        if source.exists():
            commit = inputs.read(source).decode().strip()
            vtk.check(commit == spec["commit"], f"{run}: source.commit differs")
        for path in (run / "official_pipe3d_comparison.yaml", run / "launch-command.txt", run / "step-evidence.sha256",
                     stage / "stage-complete.sha256", stage / "start-receipt.txt", run / "start-receipt.txt"):
            if path.exists():
                inputs.read(path)
        for step in steps:
            if not segment["first"] <= step <= segment["last"]:
                continue
            row = csv_rows[step]
            when = float(row["time"])
            vtk.check(abs(when - dt * step) <= TIME_ATOL and step not in endpoints, f"{run}: CSV time at step {step}")
            grids = {}
            for domain, records in series.items():
                pvd_time, grid = records[step]
                vtk.check(abs(pvd_time - when) <= TIME_ATOL, f"{grid}: PVD time vs CSV")
                grids[domain] = grid
            endpoints[step] = (when, grids)
    vtk.check(endpoints.keys() == set(steps), f"{spec['label']}: missing EONSim endpoints")
    return endpoints


def native_eon(inputs, mesh, grids, audit_boundary):
    result, labels = {}, {}
    for name, grid in grids.items():
        inputs.region_tag = 10 if name == "lumen" else 20
        result[name] = vtk.eon_snapshot(inputs, grid, name, mesh[name])
        inputs.region_tag = None
        if audit_boundary:
            labels[name] = boundary_manifest(inputs, grid, name, mesh[name])
    return result, labels


def stage_provenance(inputs, segment, spec):
    run = Path(segment["path"])
    stage = Path(segment.get("stage", run.parent))
    published = "published_evidence_sha256" in segment
    status = run / "job.exit" if published else stage / "stage.exit"
    vtk.check(inputs.read(status).decode().strip() == "0", f"{stage}: stage did not exit successfully")
    receipt = run / "start-receipt.txt"
    receipt = receipt if receipt.is_file() else stage / receipt.name
    planned = dict(line.split("=", 1) for line in inputs.read(receipt).decode().splitlines())
    vtk.check(planned["source"] == spec["commit"] and planned["binary"] == spec["binary_sha256"],
              f"{stage}: launch source or executable differs")
    if spec.get("yaml_sha256"):
        vtk.check(planned["yaml"] == spec["yaml_sha256"], f"{stage}: launch YAML differs")
    evidence = run / "step-evidence.sha256"
    raw = inputs.read(evidence).decode()
    if published:
        sha = inputs.fingerprints[str(evidence.resolve())]["sha256"]
        publication = json.loads(inputs.read(run / "publication.json"))
        vtk.check(sha == publication["evidence_sha256"] == segment["published_evidence_sha256"],
                  f"{run}: publication digest mismatch")
        inputs.read(run / "predecessor.json")
    checked = 0
    for line in raw.splitlines():
        digest, name = line.split(maxsplit=1)
        key = str((run / name.removeprefix("./")).resolve())
        if key in inputs.fingerprints:
            vtk.check(inputs.fingerprints[key]["sha256"] == digest, f"{run}: input changed: {name}")
            checked += 1
    vtk.check(checked >= 68, f"{run}: too few audited endpoint inputs in the stage manifest ({checked})")
    return dict(matching_inputs=checked, start_receipt=planned, job=segment.get("job", "848"))


def save_sections(dest, sections, fields, step):
    for z, cut in sections.items():
        p = fields["lumen"]["pressure"][cut["nodes"]]
        f = cut["fraction"]
        dest[f"p{step:03d}_z{z}"] = p[:, 0] * (1 - f) + p[:, 1] * f


def run(config):
    inputs = Inputs()
    saved = {}
    official, sv = Path(config["official"]), Path(config["sv_output"])
    mesh, groups, fluid_rows, triangles, area = vtk.load_mesh(inputs, official)
    faces = oriented_faces(inputs, official, mesh)
    wall_rows = groups["interface_all"]
    dt, rho, sv_history = vtk.parse_sv_history(inputs, sv, official)
    vtk.check(abs(dt - 1e-4) < 1e-16 and set(sv_history) == set(range(1, 81)), "772: incorrect schedule")
    sections = {height: cut_section(mesh["lumen"]["xyz"], mesh["lumen"]["cells"], height) for height in SECTIONS}
    geometry = {f"{key}_z{z}": cut[key] for z, cut in sections.items() for key in ("xy", "triangles")}
    summary = {
        "numpy": np.__version__, "dt": dt, "rho_infinity_772": rho,
        "official_case": str(official), "sv_output": str(sv),
        "domains": {name: dict(nodes=len(domain["xyz"]), cells=len(domain["cells"]),
                   measure=float(domain["weights"].sum())) for name, domain in mesh.items()},
        "faces": {label: dict(triangles=len(face["triangles"]), nodes=len(face["rows"]),
                  vtk_orientation_flips=face["input_orientation_flips"], physical_tag=FACE_TAGS[label])
                  for label, face in faces.items()},
        "sections": {str(z): dict(area=cut["area"], vertices=len(cut["xy"]), triangles=len(cut["triangles"]),
                     weight_max_difference=float(np.max(abs(cut["weight"] - cut["independent"]))))
                     for z, cut in sections.items()},
        "runs": {},
    }
    references = {}
    needed = {step for spec in config["runs"] for step in spec["norm_steps"]}
    if config["reference_history"]:
        summary["runs"]["772"] = {"rows": []}
        saved["772"] = {}
        previous = None
        previous_time = 0.0
        # Retain the published surface statistics as an independent diagnostic.
        for name in ("B_FS_Pressure_average.txt", "B_FS_Velocity_flux.txt"):
            raw = inputs.read(sv / name)
            summary["runs"]["772"][name] = {
                "columns": raw.decode().splitlines()[0].split(),
                "data": np.loadtxt(io.BytesIO(raw), skiprows=1).tolist()}
    selected_steps = sorted(set(range(1, 81) if config["reference_history"] else ()) | needed)
    for step in selected_steps:
        when = restart_clock(sv / f"stFile_{step:03d}.bin", step)
        vtk.check(abs(when - step * dt) <= TIME_ATOL and set(sv_history[step]) == {"FS", "MS"}
                  and any(row["saved_vtu"] for row in sv_history[step].values()), f"772: step {step} time or save flag")
        fields = vtk.sv_snapshot(inputs, sv / f"result_{step:03d}.vtu", mesh)
        if step in needed:
            references[step] = (when, fields)
        if config["reference_history"]:
            values = record(fields, previous, mesh, wall_rows, fluid_rows, faces, sections, when, previous_time)
            summary["runs"]["772"]["rows"].append(dict(step=step, time=when, **values))
            if step in ANCHORS:
                save_sections(saved["772"], sections, fields, step)
            previous, previous_time = fields, when
        if step % 20 == 0 or step == 1:
            print(f"772: step {step}", file=sys.stderr, flush=True)
    for spec in config["runs"]:
        label = spec["label"]
        rows, previous = [], None
        first, last = spec["segments"][0]["first"], spec["segments"][-1]["last"]
        steps = range(first, last + 1)
        previous_time = 0.0 if first == 1 else None
        prior = spec.get("previous_segment")
        if prior:
            previous_step = first - 1
            previous_time, grids = eon_endpoints(
                inputs, dict(spec, segments=[prior]), dt, [previous_step])[previous_step]
            previous, _ = native_eon(inputs, mesh, grids, False)
        endpoints = eon_endpoints(inputs, spec, dt, steps)
        job_for_step = {step: segment.get("job", label) for segment in spec["segments"]
                        for step in range(segment["first"], segment["last"] + 1)}
        mesh_labels = {}
        for directory in {Path(segment["path"]) for segment in spec["segments"]}:
            for name, domain in mesh.items():
                mesh_labels[str(directory / f"{name}.msh")] = gmsh_boundary(inputs, directory / f"{name}.msh", domain)
        saved[label] = {}
        for step in steps:
            when, grids = endpoints[step]
            fields, boundary = native_eon(inputs, mesh, grids, step in ANCHORS or step == last)
            values = record(fields, previous, mesh, wall_rows, fluid_rows, faces, sections, when, previous_time)
            row = dict(step=step, job=str(job_for_step[step]), time=when, **values)
            if boundary:
                row["native_boundary"] = boundary
                save_sections(saved[label], sections, fields, step)
            if step in spec["norm_steps"]:
                ref_time, ref = references[step]
                vtk.check(abs(when - ref_time) <= TIME_ATOL, f"{label}: unmatched time at {step}")
                row["vs_772"] = error_metrics(ref, fields, mesh, triangles, area, wall_rows, fluid_rows)
            rows.append(row)
            previous, previous_time = fields, when
            if step % 20 == 0 or step in (first, last):
                print(f"{label}: step {step}", file=sys.stderr, flush=True)
        summary["runs"][label] = dict(spec=spec, rows=rows, gmsh_boundary_tags=mesh_labels)
        if spec.get("build_receipt"):
            summary["runs"][label]["stage_receipts"] = {
                segment["path"]: stage_provenance(inputs, segment, spec) for segment in spec["segments"]}
    return summary, inputs.fingerprints, geometry, saved


def write_bundle(config, stream):
    summary, inputs, geometry, samples = run(config)
    with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=3) as bundle:
        for name, payload in (("observables", summary), ("native-inputs", inputs)):
            bundle.writestr(f"{name}.json", json.dumps(payload, allow_nan=False, separators=(",", ":")))
        for name, payload in (("section-mesh", geometry), *samples.items()):
            stream = io.BytesIO()
            np.savez(stream, **payload)
            bundle.writestr(f"section-{name}.npz" if name != "section-mesh" else "section-mesh.npz", stream.getvalue())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", nargs="?", type=Path)
    args = parser.parse_args()
    config = json.loads(args.config.read_text(encoding="utf-8")) if args.config else CONFIG
    write_bundle(config, sys.stdout.buffer)


if __name__ == "__main__":
    main()
