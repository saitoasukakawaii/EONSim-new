"""Audit the pinned svFSI ALE pipe_3D input in place using Python and NumPy."""

import argparse
from collections import Counter
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import zlib

import numpy as np


COMMIT = "c38514ff7d7128583ec530971080dd0fac8026bf"
CASE = "07-fsi/ale/03-pipe_3D"
GROUPS = {
    "lumen": (0, ("lumen_inlet", "lumen_outlet", "lumen_wall")),
    "wall": (1, ("wall_inlet", "wall_outlet", "wall_inner", "wall_outer")),
}
HERE = Path(__file__).resolve().parent
# Outward local face orders of a positive Tet4, indexed by opposite vertex.
TET_FACES = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]
TRI_EDGES = [[0, 1], [1, 2], [2, 0]]
DTYPES = {"Float32": "<f4", "Float64": "<f8", "Int32": "<i4", "Int64": "<i8", "UInt8": "u1"}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def status(ok):
    return "PASS" if ok else "FAIL"


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def array_hash(values, dtype):
    return sha256(np.asarray(values, dtype=dtype).tobytes())


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args])


def volume_path(name):
    return f"mesh/{name}/mesh-complete.mesh.vtu"


def surface_path(name, face):
    return f"mesh/{name}/mesh-surfaces/{face}.vtp"


def input_blocks(path):
    """Read key/value pairs and line-delimited blocks in this case's input."""
    stack = [{}]
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.partition("#")[0].strip()
        if not line:
            continue
        if line == "}":
            require(len(stack) > 1, "Unmatched closing brace in svFSI.inp")
            stack.pop()
            continue
        key, separator, value = line.partition(":")
        require(separator, f"Unrecognized svFSI.inp line: {line}")
        value = value.strip()
        if value.endswith("{"):
            key = f"{key}: {value[:-1].strip()}"
            value = {}
        require(key not in stack[-1], f"Duplicate key in svFSI.inp: {key}")
        stack[-1][key] = value
        if isinstance(value, dict):
            stack.append(value)
    require(len(stack) == 1, "Unclosed block in svFSI.inp")
    return stack[0]


def file_references(block):
    for key, value in block.items():
        if isinstance(value, dict):
            yield from file_references(value)
        elif key.lower().endswith("file path"):
            yield value


def provenance(repo, config, reference_path):
    expected_paths = set()
    for name, (domain, faces) in GROUPS.items():
        block = config[f"Add mesh: {name}"]
        require(int(block["Domain"]) == domain, f"Unexpected domain for {name}")
        require(block["Mesh file path"] == volume_path(name), f"Unexpected volume path for {name}")
        expected_paths.add(volume_path(name))
        for face in faces:
            path = surface_path(name, face)
            require(block[f"Add face: {face}"]["Face file path"] == path, f"Unexpected path for {face}")
            expected_paths.add(path)
    paths = list(file_references(config))
    require(Counter(paths) == Counter(expected_paths), f"Unexpected runtime file inventory: {paths}")
    runtime = {"svFSI.inp", *paths}
    head = git(repo, "rev-parse", "HEAD").decode().strip()
    files = {}
    for record in git(repo, "ls-tree", "-r", "-z", COMMIT, "--", CASE).decode().split("\0"):
        if not record:
            continue
        header, full_path = record.split("\t", 1)
        _, kind, oid = header.split()
        require(kind == "blob", f"Expected a Git blob: {full_path}")
        rel = full_path.removeprefix(CASE + "/")
        role = "runtime_input" if rel in runtime else "readme" if rel == "README.md" else "supplemental"
        committed = git(repo, "cat-file", "blob", oid)
        local = repo / full_path
        working = local.read_bytes() if local.is_file() else None
        if working == committed:
            comparison = "identical"
        elif working is None:
            comparison = "missing"
        elif working == committed.replace(b"\n", b"\r\n"):
            comparison = "checkout_lf_to_crlf"
        else:
            comparison = "different"
        files[rel] = {
            "role": role, "git_blob": oid, "committed_bytes": len(committed),
            "committed_sha256": sha256(committed), "checkout_comparison": comparison,
            "checkout_bytes": len(working) if working is not None else None,
            "checkout_sha256": sha256(working) if working is not None else None,
        }
    require(runtime | {"README.md"} <= files.keys(), "A required input is absent from the commit tree")
    stop_file = config["Searched file name to trigger stop"]
    stop_file_exists = (repo / CASE / stop_file).exists()
    exact_runtime = all(files[path]["checkout_comparison"] == "identical" for path in runtime)
    reference = {"status": "NOT RUN"}
    if reference_path:
        expected = json.loads(reference_path.read_text(encoding="utf-8"))
        mismatches = []
        if (expected["commit"] != COMMIT or expected["case"].rstrip("/") != CASE
                or set(expected["input_dependencies"]) != {f"{CASE}/{path}" for path in paths}):
            mismatches.append("commit, case, or dependency list")
        for rel, details in files.items():
            ref = expected["files"].get(f"{CASE}/{rel}", {})
            if (details["committed_sha256"], details["committed_bytes"]) != (ref.get("sha256"), ref.get("bytes")):
                mismatches.append(rel)
        reference = {"status": status(not mismatches), "file": reference_path.name,
                     "sha256": sha256(reference_path.read_bytes()), "mismatches": mismatches}
    changed = [path for path, entry in files.items() if entry["checkout_comparison"] != "identical"]
    readme_ok = files["README.md"]["checkout_comparison"] in {"identical", "checkout_lf_to_crlf"}
    return {
        "status": status(head == COMMIT and exact_runtime and readme_ok and not stop_file_exists
                         and reference["status"] != "FAIL"),
        "repository": "https://github.com/SimVascular/svFSI-Tests", "expected_commit": COMMIT,
        "checkout_head": head, "case": CASE,
        "runtime_files_byte_identical": exact_runtime, "runtime_file_count": len(runtime),
        "stop_sentinel": {"path": stop_file, "exists": stop_file_exists},
        "checkout_byte_deviations": changed, "reference_manifest": reference, "files": files,
    }


def read_vtk(path, kind):
    """Decode the official single-piece, raw-appended, zlib VTK XML variant."""
    raw = path.read_bytes()
    marker = re.search(rb'<AppendedData\s+encoding="raw"\s*>\s*_', raw)
    require(marker is not None, f"{path}: missing raw appended data")
    root = ET.fromstring(raw[:marker.start()] + b"</VTKFile>")
    require(root.tag == "VTKFile" and root.get("type") == kind
            and root.get("byte_order") == "LittleEndian"
            and root.get("compressor") == "vtkZLibDataCompressor"
            and root.get("header_type", "UInt32") == "UInt32", f"{path}: unsupported VTK encoding")
    pieces = root.findall(f"./{kind}/Piece")
    require(len(pieces) == 1, f"{path}: expected exactly one piece")
    piece = pieces[0]
    payload = memoryview(raw)[marker.end():]
    cursor = 0
    arrays = {}
    for section in piece:
        for array in section.findall("DataArray"):
            key = section.tag, array.get("Name", "")
            require(key not in arrays and array.get("format") == "appended"
                    and int(array.get("offset")) == cursor, f"{path}: invalid array {key}")
            require(cursor + 12 <= len(payload), f"{path}: truncated compression header for {key}")
            blocks, block_size, last_size = map(int, np.frombuffer(payload, "<u4", 3, cursor))
            cursor += 12
            require(cursor + 4 * blocks <= len(payload), f"{path}: truncated block table for {key}")
            sizes = np.frombuffer(payload, "<u4", blocks, cursor)
            cursor += 4 * blocks
            decoded = bytearray()
            for i, size in enumerate(sizes):
                end = cursor + int(size)
                require(end <= len(payload), f"{path}: truncated compressed block for {key}")
                block = zlib.decompress(payload[cursor:end])
                expected_size = (last_size or block_size) if i == blocks - 1 else block_size
                require(len(block) == expected_size, f"{path}: wrong decompressed block length for {key}")
                decoded.extend(block)
                cursor = end
            dtype = DTYPES[array.attrib["type"]]
            width = int(array.get("NumberOfComponents", "1"))
            values = np.frombuffer(decoded, dtype)
            require(width > 0 and values.size % width == 0, f"{path}: incomplete tuple in {key}")
            arrays[key] = values.reshape(-1, width) if width > 1 else values
    require(re.fullmatch(rb"\s*</AppendedData>\s*</VTKFile>\s*", payload[cursor:]),
            f"{path}: unexpected bytes after VTK arrays")
    return piece.attrib, arrays


def mesh_arrays(path, surface):
    attrs, arrays = read_vtk(path, "PolyData" if surface else "UnstructuredGrid")
    size = 3 if surface else 4
    section = "Polys" if surface else "Cells"
    count = int(attrs["NumberOfPolys" if surface else "NumberOfCells"])
    points = arrays["Points", "Points"]
    require(points.shape == (int(attrs["NumberOfPoints"]), 3) and points.dtype == np.dtype("<f4")
            and len(points) > 0 and np.isfinite(points).all(), f"{path}: invalid Float32 coordinates")
    entries = arrays[section, "connectivity"]
    offsets = arrays[section, "offsets"]
    require(count > 0 and entries.dtype.kind == offsets.dtype.kind == "i"
            and entries.shape == (size * count,)
            and np.array_equal(offsets, np.arange(size, size * (count + 1), size))
            and entries.min() >= 0 and entries.max() < len(points), f"{path}: invalid connectivity/offsets")
    cells = entries.reshape(-1, size)
    if surface:
        for other in ("Verts", "Lines", "Strips"):
            require(int(attrs.get(f"NumberOf{other}", 0)) == 0
                    and all(not arrays.get((other, key), np.empty(0)).size
                            for key in ("connectivity", "offsets")), f"{path}: unexpected {other}")
        require(set(arrays) == {("Points", "Points"), ("Polys", "connectivity"), ("Polys", "offsets"),
                                ("PointData", "GlobalNodeID"), ("CellData", "GlobalElementID")}
                | {(other, key) for other in ("Verts", "Lines", "Strips")
                   for key in ("connectivity", "offsets") if (other, key) in arrays},
                f"{path}: unexpected surface array")
    else:
        types = arrays["Cells", "types"]
        require(types.shape == (count,) and np.all(types == 10), f"{path}: expected VTK_TETRA only")
        require(set(arrays) == {("Points", "Points"), ("Cells", "connectivity"), ("Cells", "offsets"),
                                ("Cells", "types")}, f"{path}: unexpected volume array")
    return points, cells, arrays


@dataclass
class Surface:
    points: np.ndarray
    nodes: np.ndarray  # VTP point row -> one-based VTU point row
    cells: np.ndarray  # zero-based VTP point rows in source winding
    parents: np.ndarray  # VTP polygon row -> one-based VTU cell row

    @property
    def triangles(self):
        return self.nodes[self.cells]


@dataclass
class Volume:
    points: np.ndarray
    tets: np.ndarray  # one-based VTU point rows in source order
    faces: dict


def crosscheck_vtk(case, volumes):
    """Read the raw official files again using VTK's independent XML readers."""
    from vtkmodules.util.numpy_support import vtk_to_numpy
    from vtkmodules.vtkCommonCore import vtkVersion
    from vtkmodules.vtkIOXML import vtkXMLPolyDataReader, vtkXMLUnstructuredGridReader

    def read(path, reader, points, connectivity):
        reader.SetFileName(str(path))
        reader.Update()
        dataset = reader.GetOutput()
        require(reader.GetErrorCode() == 0 and dataset.GetNumberOfPoints() == len(points)
                and dataset.GetNumberOfCells() == len(connectivity), f"VTK read or count mismatch: {path.name}")
        vtk_points = vtk_to_numpy(dataset.GetPoints().GetData())
        cells = dataset.GetPolys() if path.suffix == ".vtp" else dataset.GetCells()
        width = connectivity.shape[1]
        require(vtk_points.dtype == points.dtype
                and np.array_equal(vtk_points.view("<u4"), points.view("<u4"))
                and np.array_equal(vtk_to_numpy(cells.GetConnectivityArray()), connectivity.ravel())
                and np.array_equal(vtk_to_numpy(cells.GetOffsetsArray()), np.arange(0, connectivity.size + 1, width)),
                f"VTK coordinate or ordered connectivity mismatch: {path.name}")
        return dataset

    files = []
    for name, volume in volumes.items():
        path = volume_path(name)
        grid = read(case / path, vtkXMLUnstructuredGridReader(), volume.points, volume.tets - 1)
        require(all(grid.GetCellType(i) == 10 for i in range(len(volume.tets))), f"VTK cell types differ: {path}")
        files.append(path)
        for label, face in volume.faces.items():
            path = surface_path(name, label)
            poly = read(case / path, vtkXMLPolyDataReader(), face.points, face.cells)
            require(np.array_equal(vtk_to_numpy(poly.GetPointData().GetArray("GlobalNodeID")), face.nodes)
                    and np.array_equal(vtk_to_numpy(poly.GetCellData().GetArray("GlobalElementID")), face.parents),
                    f"VTK node or parent IDs differ: {path}")
            files.append(path)
    return {"status": "PASS", "vtk_version": vtkVersion.GetVTKVersion(), "files": files,
            "compared": ["bitwise coordinates", "ordered connectivity", "offsets", "cell types",
                         "GlobalNodeID", "GlobalElementID"]}


def keys(rows):
    return list(map(tuple, rows.tolist()))


def set_delta(expected, observed):
    missing = expected - observed
    extra = observed - expected
    return {"missing": len(missing), "extra": len(extra),
            "first_missing": sorted(missing)[:5], "first_extra": sorted(extra)[:5]}


def samples(mask):
    return (np.flatnonzero(mask)[:5] + 1).tolist()


def normals(points, cells):
    xyz = points[cells - 1].astype(np.float64)
    return np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0])


def dot(a, b):
    return np.einsum("ij,ij->i", a, b)


def audit_surface(face, points, exterior):
    triangles = face.triangles
    face_keys = keys(np.sort(triangles, axis=1))
    expected = np.array([exterior.get(key, (0, 0)) for key in face_keys])
    parent_ok = (face.parents == expected[:, 0]) & (expected[:, 0] != 0)
    mapped_points = points[face.nodes - 1]
    point_ok = np.all(face.points == mapped_points, axis=1)
    bit_ok = np.all(face.points.view("<u4") == mapped_points.view("<u4"), axis=1)
    n = normals(face.points, face.cells + 1)
    area = 0.5 * np.linalg.norm(n, axis=1)
    on_exterior = expected[:, 0] != 0
    inward_test = dot(n[on_exterior], points[expected[on_exterior, 1] - 1].astype(np.float64)
                      - face.points[face.cells[on_exterior, 0]].astype(np.float64))
    non_outward = np.zeros(len(triangles), dtype=bool)
    non_outward[on_exterior] = inward_test >= 0
    repeated_vertices = np.any(np.diff(np.sort(triangles, axis=1), axis=1) == 0, axis=1)
    duplicate_nodes = len(face.nodes) - len(np.unique(face.nodes))
    duplicate_triangles = len(face_keys) - len(set(face_keys))
    unused_points = len(face.nodes) - len(np.unique(face.cells))
    ok = (bit_ok.all() and parent_ok.all() and not non_outward.any() and np.all(area > 0)
          and not repeated_vertices.any() and not (duplicate_nodes or duplicate_triangles or unused_points))
    return {
        "status": status(ok), "points": len(face.nodes), "triangles": len(triangles),
        "exact_coordinate_rows": int(point_ok.sum()), "bitwise_coordinate_rows": int(bit_ok.sum()),
        "max_abs_coordinate_delta": float(np.abs(face.points.astype(np.float64) - mapped_points).max()),
        "coordinate_bit_mismatch_vtp_point_rows_1based_sample": samples(~bit_ok),
        "duplicate_global_node_ids": duplicate_nodes, "unused_vtp_points": unused_points,
        "triangles_with_repeated_vertices": int(repeated_vertices.sum()), "duplicate_triangles": duplicate_triangles,
        "triangles_not_on_unique_exterior_face": int((~on_exterior).sum()),
        "correct_parent_ids": int(parent_ok.sum()), "incorrect_parent_vtp_rows_1based_sample": samples(~parent_ok),
        "outward": int((inward_test < 0).sum()), "inward": int((inward_test > 0).sum()),
        "zero_normal_dot": int((inward_test == 0).sum()), "non_outward_vtp_rows_1based_sample": samples(non_outward),
        "area_min": float(area.min()), "area_max": float(area.max()), "area_total": float(area.sum()),
        "ordered_volume_node_ids_sha256_int64le": array_hash(triangles, "<i8"),
        "parent_ids_sha256_int64le": array_hash(face.parents, "<i8"),
    }, face_keys


def audit_volume(case, name, domain, faces):
    points, conn, _ = mesh_arrays(case / volume_path(name), False)
    tets = conn + 1
    xyz = points[conn].astype(np.float64)
    det = dot(np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]), xyz[:, 3] - xyz[:, 0])
    sorted_tets = np.sort(tets, axis=1)
    repeats = int(np.any(np.diff(sorted_tets, axis=1) == 0, axis=1).sum())
    duplicates = len(tets) - len(np.unique(sorted_tets, axis=0))
    unused = len(points) - len(np.unique(tets))
    face_nodes = tets[:, TET_FACES].reshape(-1, 3)
    face_keys, first, order, counts = np.unique(np.sort(face_nodes, axis=1), axis=0,
                                               return_index=True, return_inverse=True, return_counts=True)
    exterior = {key: (int(i) // 4 + 1, int(tets[i // 4, i % 4]))
                for key, i in zip(keys(face_keys[counts == 1]), first[counts == 1])}
    # Opposite parity is required on interior neighbors of positively oriented tets.
    parity = winding_parity(face_nodes)
    parity_sum = np.bincount(order.reshape(-1), weights=parity, minlength=len(counts))
    wrong_interior = int(np.count_nonzero((counts == 2) & (parity_sum != 0)))
    nonmanifold = int(np.count_nonzero(counts > 2))

    results, surfaces, tagged = {}, {}, Counter()
    for face_name in faces:
        path = surface_path(name, face_name)
        s_points, s_cells, arrays = mesh_arrays(case / path, True)
        nodes = arrays["PointData", "GlobalNodeID"]
        parents = arrays["CellData", "GlobalElementID"]
        require(nodes.shape == (len(s_points),) and nodes.dtype.kind == "i"
                and nodes.min() >= 1 and nodes.max() <= len(points), f"{path}: invalid GlobalNodeID mapping")
        require(parents.shape == (len(s_cells),) and parents.dtype.kind == "i",
                f"{path}: invalid GlobalElementID array")
        face = Surface(s_points, nodes, s_cells, parents)
        results[face_name], tagged_keys = audit_surface(face, points, exterior)
        results[face_name]["out_of_range_parent_ids"] = int(((parents < 1) | (parents > len(tets))).sum())
        surfaces[face_name] = face
        tagged.update(tagged_keys)
    coverage = set_delta(set(exterior), set(tagged))
    multiply_tagged = sum(count > 1 for count in tagged.values())
    ok = (np.all(det > 0) and not (repeats or duplicates or unused or nonmanifold or wrong_interior
                                  or multiply_tagged or coverage["missing"] or coverage["extra"])
          and all(result["status"] == "PASS" for result in results.values()))
    return {
        "status": status(ok), "official_domain": domain, "points": len(points), "tet4": len(tets),
        "bounds_min": points.min(axis=0).tolist(), "bounds_max": points.max(axis=0).tolist(),
        "coordinates_sha256_float32le": array_hash(points, "<f4"),
        "ordered_tet_node_ids_sha256_int64le": array_hash(tets, "<i8"),
        "signed_six_volume": {"min": float(det.min()), "max": float(det.max()), "positive": int((det > 0).sum()),
                              "negative": int((det < 0).sum()), "zero": int((det == 0).sum()),
                              "nonpositive_vtu_cell_rows_1based_sample": samples(det <= 0)},
        "tets_with_repeated_vertices": repeats, "duplicate_tets": duplicates, "unused_points": unused,
        "exterior_triangles": len(exterior), "interior_triangles": int(np.count_nonzero(counts == 2)),
        "nonmanifold_faces": nonmanifold, "interior_winding_conflicts": wrong_interior,
        "boundary_coverage": {**coverage, "multiply_tagged": multiply_tagged}, "faces": results,
    }, Volume(points, tets, surfaces)


def winding_parity(triangles):
    a, b, c = triangles.T
    return 1 - 2 * (((a > b).astype(int) + (a > c) + (b > c)) % 2)


def edge_set(triangles):
    return Counter(keys(np.sort(triangles[:, TRI_EDGES].reshape(-1, 2), axis=1)))


def perimeter(triangles):
    return {edge for edge, count in edge_set(triangles).items() if count == 1}


def bc_summary(config, equation, name):
    values = config[f"Add equation: {equation}"][f"Add BC: {name}"]
    mask = tuple(int(x) for x in re.findall(r"-?\d+", values.get("Effective direction", "(0,0,0)")))
    require(len(mask) == 3, f"Invalid Effective direction on {name}")
    kind = values["Type"]
    return {"type": kind, "value": float(values["Value"]),
            "components": [c for c, active in zip("xyz", mask) if kind == "Dir" and (active or not any(mask))],
            "state_variable_integral": values.get("Impose on state variable integral", "t" if equation == "mesh" else "f") == "t",
            "zero_out_perimeter_profile": values.get("Zero out perimeter", "t" if kind == "Dir" else "f") == "t"}


def audit_interface(volumes, config):
    fluid = volumes["lumen"].faces["lumen_wall"]
    solid = volumes["wall"].faces["wall_inner"]
    fl_points, so_points = keys(fluid.points), keys(solid.points)
    fl_lookup = dict(zip(fl_points, fluid.nodes.tolist()))
    so_lookup = dict(zip(so_points, solid.nodes.tolist()))
    common = fl_lookup.keys() & so_lookup.keys()
    pairs = np.asarray(sorted((fl_lookup[p], so_lookup[p]) for p in common), dtype=np.int64).reshape(-1, 2)
    to_fluid = {right: left for left, right in pairs.tolist()}
    fl_to_row = dict(zip(fluid.nodes.tolist(), range(len(fluid.nodes))))
    so_to_row = dict(zip(solid.nodes.tolist(), range(len(solid.nodes))))
    a = fluid.points[[fl_to_row[x] for x in pairs[:, 0]]]
    b = solid.points[[so_to_row[x] for x in pairs[:, 1]]]
    differing_bits = int(np.count_nonzero(np.any(a.view("<u4") != b.view("<u4"), axis=1)))
    fluid_tri = fluid.triangles
    solid_tri = np.array([[to_fluid.get(node, -node) for node in row] for row in solid.triangles.tolist()])
    fl_tri_lookup = dict(zip(keys(np.sort(fluid_tri, axis=1)), range(len(fluid_tri))))
    so_tri_lookup = dict(zip(keys(np.sort(solid_tri, axis=1)), range(len(solid_tri))))
    tri_delta = set_delta(fl_tri_lookup.keys(), so_tri_lookup.keys())
    tri_pairs = np.asarray(sorted((row, so_tri_lookup[k]) for k, row in fl_tri_lookup.items() if k in so_tri_lookup),
                           dtype=np.int64).reshape(-1, 2)
    i, j = tri_pairs.T
    opposite = int((winding_parity(fluid_tri[i]) != winding_parity(solid_tri[j])).sum())
    fl_normals = normals(fluid.points, fluid.cells[i] + 1)
    so_normals = normals(solid.points, solid.cells[j] + 1)
    fl_area = np.linalg.norm(fl_normals, axis=1) / 2
    so_area = np.linalg.norm(so_normals, axis=1) / 2
    nonzero = (fl_area > 0) & (so_area > 0)
    cosine = dot(fl_normals[nonzero], so_normals[nonzero]) / (4 * fl_area[nonzero] * so_area[nonzero])
    node_ok = len(pairs) == len(fluid.nodes) == len(solid.nodes) and differing_bits == 0
    tri_ok = (len(tri_pairs) == len(fluid_tri) == len(solid_tri) == opposite
              and nonzero.all() and np.all(np.abs(cosine + 1) <= 1e-12)
              and np.allclose(fl_area, so_area, rtol=1e-12, atol=0))
    target = config.get("Add projection: wall_inner", {})
    projection_ok = target.get("Project from face") == "lumen_wall"
    return {
        "status": status(node_ok and tri_ok and projection_ok),
        "projection": {"from": target.get("Project from face"), "to": "wall_inner", "matches_input": projection_ok},
        "node_pairs": len(pairs), "lumen_unmatched_points": len(fl_points) - len(pairs),
        "wall_unmatched_points": len(so_points) - len(pairs), "bitwise_coordinate_mismatch_pairs": differing_bits,
        "same_numeric_id_pairs": int((pairs[:, 0] == pairs[:, 1]).sum()),
        "triangle_pairs": len(tri_pairs), "triangle_set_delta": tri_delta, "opposite_winding_pairs": opposite,
        "normal_dot_min": float(cosine.min()) if len(cosine) else None,
        "normal_dot_max": float(cosine.max()) if len(cosine) else None,
        "max_abs_triangle_area_delta": float(np.max(np.abs(fl_area - so_area))) if len(fl_area) else None,
        "node_pairs_sha256_int64le": array_hash(pairs, "<i8"),
        "vtp_row_pairs_1based_sha256_int64le": array_hash(tri_pairs + 1, "<i8"),
    }, pairs, tri_pairs


def audit_perimeter(volumes, config, pairs):
    fluid, solid = volumes["lumen"].faces, volumes["wall"].faces
    to_fluid = {right: left for left, right in pairs.tolist()}
    fl_rim = perimeter(fluid["lumen_wall"].triangles)
    so_rim = perimeter(solid["wall_inner"].triangles)
    fl_union, so_union = set(), set()
    ends = {}
    for end in ("inlet", "outlet"):
        fl_name, so_name = f"lumen_{end}", f"wall_{end}"
        fl = fluid[fl_name]
        so = solid[so_name]
        fl_edges = fl_rim & perimeter(fl.triangles)
        so_edges = so_rim & perimeter(so.triangles)
        fl_union |= fl_edges
        so_union |= so_edges
        fl_nodes = set(fl.nodes.tolist()) & set(fluid["lumen_wall"].nodes.tolist())
        so_nodes = set(so.nodes.tolist()) & set(solid["wall_inner"].nodes.tolist())
        mapped_nodes = {to_fluid.get(n, -n) for n in so_nodes}
        mapped_edges = {tuple(sorted(to_fluid.get(n, -n) for n in edge)) for edge in so_edges}
        deg = Counter(n for edge in fl_edges for n in edge)
        rim_ok = (bool(fl_edges) and fl_edges == mapped_edges and fl_nodes == mapped_nodes == deg.keys()
                  and all(count == 2 for count in deg.values())
                  and so_nodes == {n for edge in so_edges for n in edge})
        mesh = bc_summary(config, "mesh", fl_name)
        fsi = bc_summary(config, "FSI", so_name)
        bcs_ok = (mesh == {"type": "Dir", "value": 0.0, "components": ["x", "y", "z"],
                            "state_variable_integral": True, "zero_out_perimeter_profile": True}
                  and fsi == {"type": "Dir", "value": 0.0, "components": ["z"],
                              "state_variable_integral": True, "zero_out_perimeter_profile": False})
        ends[end] = {"status": status(rim_ok and bcs_ok), "lumen_shared_nodes": len(fl_nodes),
                     "wall_shared_nodes": len(so_nodes), "mapped_node_delta": set_delta(fl_nodes, mapped_nodes),
                     "lumen_shared_edges": len(fl_edges), "wall_shared_edges": len(so_edges),
                     "mapped_edge_delta": set_delta(fl_edges, mapped_edges),
                     "lumen_coordinates_z": np.unique(volumes["lumen"].points[np.array(sorted(fl_nodes), dtype=int) - 1, 2]).tolist(),
                     "ale_mesh_constraint": mesh, "fsi_solid_constraint": fsi,
                     "shared_zero_displacement_components": [c for c in fsi["components"] if c in mesh["components"]]}
    partition_ok = (len(fl_union) == sum(e["lumen_shared_edges"] for e in ends.values()) == len(fl_rim)
                    and len(so_union) == sum(e["wall_shared_edges"] for e in ends.values()) == len(so_rim))
    return {"status": status(partition_ok and all(e["status"] == "PASS" for e in ends.values())),
            "interface_rim_partitioned_by_caps": partition_ok,
            "lumen_interface_perimeter_edges": len(fl_rim), "wall_interface_perimeter_edges": len(so_rim),
            "svfsi_semantics": "The projection shares node IDs. Dirichlet enforcement visits every cap node. "
                               "Zero out perimeter changes the spatial profile, whose prescribed value is already zero here.",
            "ends": ends}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", required=True, type=Path, help="pinned svFSI-Tests checkout")
    parser.add_argument("--output", required=True, type=Path, help="new run's mesh-audit JSON")
    parser.add_argument("--reference-manifest", type=Path, help="Optional independent official-inputs.json")
    parser.add_argument("--vtk-crosscheck", action="store_true", help="Read the same arrays again with installed VTK")
    parser.add_argument("--eonsim", type=Path, help="Convert and verify using this EONSim source checkout")
    parser.add_argument("--compiler", default="g++", help="g++, clang++, or cl from a Visual Studio developer shell")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("choose a new output path for this audit")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    report = {"schema_version": 1, "benchmark": "FSI-BENCHMARK-01", "case": CASE, "commit": COMMIT,
              "status": "FAIL", "numpy_version": np.__version__, "conversion": {"status": "NOT RUN"},
              "independent_source_readback": {"status": "NOT RUN"}}
    case = args.repo / CASE
    try:
        config = input_blocks(case / "svFSI.inp")
        report["provenance"] = provenance(args.repo, config, args.reference_manifest)
        report["volumes"] = {}
        volumes = {}
        for name, (domain, faces) in GROUPS.items():
            report["volumes"][name], volumes[name] = audit_volume(case, name, domain, faces)
        report["interface"], pairs, tri_pairs = audit_interface(volumes, config)
        report["perimeter_constraints"] = audit_perimeter(volumes, config, pairs)
        passed = all(report[key]["status"] == "PASS" for key in ("provenance", "interface", "perimeter_constraints"))
        passed &= all(result["status"] == "PASS" for result in report["volumes"].values())
        if args.vtk_crosscheck:
            try:
                report["independent_source_readback"] = crosscheck_vtk(case, volumes)
            except (ImportError, RuntimeError, ValueError) as error:
                report["independent_source_readback"] = {"status": "FAIL", "error": str(error)}
                passed = False
        report["source_mesh_status"] = status(passed)
        if args.eonsim and passed:
            from gmsh_conversion import write_and_verify

            try:
                report["conversion"] = write_and_verify(args.output.parent / "gmsh", args.eonsim, args.compiler,
                                                         volumes, pairs, tri_pairs)
            except (OSError, ValueError, subprocess.CalledProcessError) as error:
                report["conversion"] = {"status": "FAIL", "error": str(error)}
                if isinstance(error, subprocess.CalledProcessError):
                    diagnostics = "\n".join(part.strip() for part in (error.stderr, error.stdout) if part)
                    report["conversion"]["diagnostics"] = "\n".join(diagnostics.splitlines()[:20])
                passed = False
        elif args.eonsim:
            report["conversion"] = {"status": "BLOCKED", "reason": "Source mesh audit did not pass"}
        report["status"] = status(passed)
    except (OSError, ValueError, KeyError, ET.ParseError, zlib.error, subprocess.CalledProcessError) as error:
        report["error"] = str(error)
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(f"{report['status']} {args.output}")
    return int(report["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
