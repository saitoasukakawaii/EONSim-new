"""Normalize accepted EONSim pipe_3D VTU/PVTU snapshots for compare_fields.py.

Use the audited fixed-step, cold-start run and its native pressure convention.
The audit ID must identify evidence for that run configuration. Reads ASCII or
uncompressed raw-appended VTU. Use the paired native PVD filenames as written.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import warnings
import xml.etree.ElementTree as ET
import zipfile

import numpy as np

import audit_svfsi_fields as official
from gmsh_conversion import REGION_TAG

AUDIT_DIR = Path(__file__).resolve().parent

NATIVE_FIELDS = {
    "fluid": {"velocity": "fluid_velocity", "pressure": "fluid_pressure", "mesh_displacement": "ale_displacement"},
    "wall": {"velocity": "wall_velocity", "displacement": "wall_displacement"},
}
DTYPES = {"Float64": "<f8", "Int64": "<i8", "Int32": "<i4", "UInt8": "u1"}
POINT_IDS = {"mesh_node_id": ("Int64", 1), "owner": ("Int32", 1), "algebra_node_id": ("Int64", 1)}
CELL_IDS = {"physical_tag": ("Int32", 1), "mesh_element_id": ("Int64", 1)}
CELL_ARRAYS = {"connectivity": ("Int64", 1), "offsets": ("Int64", 1), "types": ("UInt8", 1)}
RAW_MARKER = re.compile(rb'<AppendedData encoding="raw">\s*_')
require = official.require


@dataclass
class Domain:
    joined_ids: np.ndarray
    expected_cells: np.ndarray
    first_element_id: int
    physical_tag: int


@dataclass
class Registration:
    meshes: dict
    joined_xyz: np.ndarray
    domains: dict[str, Domain]
    wall_interface_rows: np.ndarray


def _digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def _checked_maps(path, receipt_path):
    audit = json.loads(receipt_path.read_text(encoding="utf-8"))
    conversion = audit["conversion"]
    require(audit["case"] == official.CASE and audit["commit"] == official.COMMIT and audit["status"] == "PASS"
            and conversion["status"] == conversion["readback"]["status"] == "PASS",
            "Expected a passing conversion receipt for the pinned official case")
    require(_digest(path) == conversion["files"]["official_mesh_maps.npz"]["sha256"],
            "Mesh map SHA-256 differs from the tested conversion receipt")


def _registration(case, maps):
    fluid_xyz, fluid_tets = official.original_mesh(case, "lumen")
    wall_xyz, wall_tets = official.original_mesh(case, "wall")
    fluid_face, fluid_tris, fluid_parents = official.read_face(case, "lumen", "lumen_wall")
    wall_face, wall_tris, wall_parents = official.read_face(case, "wall", "wall_inner")
    for key, nodes, parents in (("lumen_wall", fluid_face, fluid_parents), ("wall_inner", wall_face, wall_parents)):
        require(np.array_equal(maps[f"{key}_point_node_ids"], nodes + 1)
                and np.array_equal(maps[f"{key}_parent_ids"], parents + 1), f"{key}: changed audited face map")
    pairs = maps["interface_node_ids_lumen_wall"]
    require(pairs.dtype.kind == "i" and pairs.shape == (len(fluid_face), 2) and len(fluid_face) > 0
            and np.array_equal(np.sort(pairs[:, 0]), np.sort(fluid_face + 1))
            and np.array_equal(np.sort(pairs[:, 1]), np.sort(wall_face + 1)),
            "Expected a bijection on the original interface stable IDs")
    require(np.array_equal(fluid_xyz[pairs[:, 0] - 1], wall_xyz[pairs[:, 1] - 1]),
            "Interface reference coordinates differ across paired stable IDs")

    fluid_ids = np.arange(1, len(fluid_xyz) + 1, dtype=np.int64)
    wall_ids = np.arange(1, len(wall_xyz) + 1, dtype=np.int64)
    # read_fsi_domains keeps lumen order, reuses paired lumen rows, then
    # appends unpaired wall rows in original wall order before assigning n+1.
    wall_joined = np.zeros_like(wall_ids)
    wall_joined[pairs[:, 1] - 1] = pairs[:, 0]
    unpaired = wall_joined == 0
    wall_joined[unpaired] = len(fluid_ids) + np.arange(1, np.count_nonzero(unpaired) + 1)
    require(np.array_equal(official.canonical_tets(fluid_tris + 1),
                           official.canonical_tets(wall_joined[wall_tris])),
            "Mapped interface Tri3 connectivity differs")
    wall_by_lumen = np.full(len(fluid_ids), -1, dtype=np.int64)
    wall_by_lumen[pairs[:, 0] - 1] = pairs[:, 1] - 1
    meshes = {
        "fluid": (fluid_ids, fluid_xyz, fluid_tets + 1),
        "wall": (wall_ids, wall_xyz, wall_tets + 1),
        "interface": (fluid_face + 1, fluid_xyz[fluid_face], fluid_tris + 1),
    }
    domains = {
        "fluid": Domain(fluid_ids, np.sort(fluid_ids[fluid_tets], axis=1), 1, REGION_TAG["lumen"]),
        "wall": Domain(wall_joined, np.sort(wall_joined[wall_tets], axis=1), len(fluid_tets) + 1, REGION_TAG["wall"]),
    }
    return Registration(meshes, np.concatenate((fluid_xyz, wall_xyz[unpaired])), domains, wall_by_lumen[fluid_face])


def _collection(path, stem, solid, ranks):
    root = ET.parse(path).getroot()
    collection = root.find("Collection")
    require(path.suffix == ".pvd" and root.tag == "VTKFile" and root.get("type") == "Collection"
            and collection is not None and list(root) == [collection], f"{path}: expected native VTK Collection")
    suffix = "_solid" if solid else ""
    ext = ".vtu" if ranks == 1 else ".pvtu"
    dataset = re.compile(rf"{re.escape(stem)}_step([1-9][0-9]*){suffix}{re.escape(ext)}")
    entries = {}
    previous_time = 0.0
    previous_step = 0
    for entry in collection:
        name = entry.get("file", "")
        match = dataset.fullmatch(name)
        require(entry.tag == "DataSet" and entry.get("group") == "" and entry.get("part") == "0" and match,
                f"{path}: invalid accepted endpoint dataset {name!r}")
        step = int(match[1])
        token = entry.attrib["timestep"]
        time = float(token)
        require(math.isfinite(time) and time > previous_time and step > previous_step,
                f"{path}: steps and native endpoint times must increase strictly")
        entries[step] = (token, time, path.with_name(name))
        previous_time, previous_step = time, step
    return entries


def _endpoints(fluid_pvd, wall_pvd, ranks, steps, dt):
    require(ranks > 0 and wall_pvd.stem == fluid_pvd.stem + "_solid", "Expected ranks > 0 and paired native PVD names")
    fluid = _collection(fluid_pvd, fluid_pvd.stem, False, ranks)
    wall = _collection(wall_pvd, fluid_pvd.stem, True, ranks)
    require(list(fluid) == list(wall) == list(steps), "PVD endpoint steps differ from the expected schedule")
    for step in steps:
        fluid_token, native, fluid_grid = fluid[step]
        wall_token, wall_time, wall_grid = wall[step]
        require(native == wall_time, f"Step {step}: fluid and solid native endpoint times differ")
        canonical = float(step * dt)
        # Conservative binary64 accumulation bound for positive fixed dt.
        # Allow step additions plus conversion, endpoint clipping and rounding
        # the decimal target. The audited clock uses compensated accumulation.
        roundoff = (step + 4) * (sys.float_info.epsilon / 2)
        require(roundoff < 1 and math.isfinite(canonical) and canonical >= sys.float_info.min,
                "Fixed-step schedule is outside normal binary64 range")
        bound = canonical * (roundoff / (1 - roundoff))
        require(bound < float(dt) / 4 and abs(native - canonical) <= bound,
                f"Step {step}: native endpoint {fluid_token} differs from {canonical:.17g} beyond roundoff ({bound:.3g})")
        yield fluid_grid, wall_grid, {"step": step, "fluid_timestep": fluid_token,
                                     "solid_timestep": wall_token, "canonical_time": canonical}


def _vtk_root(root, kind, path):
    require(root.tag == "VTKFile" and root.get("type") == kind and root.get("byte_order") == "LittleEndian"
            and "compressor" not in root.attrib, f"{path}: expected uncompressed native {kind} LittleEndian XML")


def _schema(container, tags, array_tag, path):
    require(sorted(child.tag for child in container) == sorted(tags), f"{path}: unexpected VTK array sections")
    definitions = {}
    for section in container:
        name = section.tag if array_tag == "DataArray" else section.tag[1:]
        for array in section:
            key = (name, array.get("Name", ""))
            dtype = array.get("type")
            width = int(array.get("NumberOfComponents", "1"))
            require(array.tag == array_tag and key not in definitions and dtype in DTYPES and width > 0,
                    f"{path}: invalid or duplicate array {key}")
            definitions[key] = ((dtype, width), array)
    return definitions


def _pieces(path, ranks):
    if ranks == 1:
        return [(path, None)]
    root = ET.parse(path).getroot()
    _vtk_root(root, "PUnstructuredGrid", path)
    grid = root.find("PUnstructuredGrid")
    require(grid is not None and list(root) == [grid] and grid.get("GhostLevel") == "0",
            f"{path}: expected one PUnstructuredGrid with GhostLevel 0")
    declarations = ET.Element("declarations")
    sources = []
    for child in grid:
        if child.tag == "Piece":
            sources.append(child.get("Source"))
        else:
            declarations.append(child)
    names = [f"{path.stem}_rank{rank}.vtu" for rank in range(ranks)]
    require(len(sources) == ranks and set(sources) == set(names), f"{path}: missing, duplicate or unexpected rank pieces")
    schema = _schema(declarations, ("PPoints", "PPointData", "PCellData"), "PDataArray", path)
    return [(path.with_name(name), {key: spec for key, (spec, _) in schema.items()}) for name in names]


def _ascii(array, dtype):
    text = (array.text or "").strip()
    if dtype.kind == "f":
        # Older NumPy warns on an unparsed suffix. Treat it as malformed XML data.
        with warnings.catch_warnings():
            warnings.simplefilter("error", DeprecationWarning)
            return np.fromstring(text, dtype=dtype, sep=" ")
    integers = np.fromiter(map(int, text.split()), dtype=np.int64)
    limits = np.iinfo(dtype)
    require(np.all((integers >= limits.min) & (integers <= limits.max)), "VTU integers exceed their declared type")
    return integers.astype(dtype, copy=False)


def _read_piece(path, declared, domain):
    raw = path.read_bytes()
    marker = RAW_MARKER.search(raw)
    root = ET.fromstring(raw if marker is None else raw[:marker.start()] + b"</VTKFile>")
    _vtk_root(root, "UnstructuredGrid", path)
    grid = root.find("UnstructuredGrid")
    pieces = root.findall("./UnstructuredGrid/Piece")
    require(grid is not None and list(root) == [grid] and len(pieces) == 1 and list(grid) == pieces,
            f"{path}: expected one native VTU Piece")
    if marker:
        require(root.get("header_type") == "UInt64", f"{path}: expected raw-appended UInt64 headers")
    piece = pieces[0]
    points, cells = (int(piece.attrib[name]) for name in ("NumberOfPoints", "NumberOfCells"))
    require(points >= 0 and cells >= 0, f"{path}: negative piece counts")
    schema = _schema(piece, ("Points", "Cells", "PointData", "CellData"), "DataArray", path)
    point_fields = {name: ("Float64", 1 if name == "pressure" else 3) for name in NATIVE_FIELDS[domain]}
    required = {("Points", ""): ("Float64", 3)}
    for group, definitions in (("PointData", POINT_IDS | point_fields), ("Cells", CELL_ARRAYS), ("CellData", CELL_IDS)):
        required.update({(group, name): spec for name, spec in definitions.items()})
    for key, spec in required.items():
        require(key in schema and schema[key][0] == spec, f"{path}: missing or invalid {key} array")
    payload = memoryview(raw)[marker.end():] if marker else None
    association = {name: group for group, name in required}
    arrays, cursor = {}, 0
    for key, ((kind, width), array) in schema.items():
        group, name = key
        require(not list(array) and (key in required or group in {"CellData", "PointData"}
                and name and association.get(name, group) == group), f"{path}: unexpected association for {key}")
        count = points if group in {"Points", "PointData"} else cells
        if key == ("Cells", "connectivity"):
            count *= 4
        dtype = np.dtype(DTYPES[kind])
        if payload is None:
            require(array.get("format") == "ascii" and "offset" not in array.attrib, f"{path}: expected ASCII {key}")
            try:
                values = _ascii(array, dtype)
            except (ValueError, OverflowError, DeprecationWarning) as exc:
                raise ValueError(f"{path}: malformed ASCII {key}: {exc}") from exc
        else:
            size = count * width * dtype.itemsize
            end = cursor + 8 + size
            require(array.get("format") == "appended" and int(array.attrib["offset"]) == cursor
                    and not (array.text or "").strip() and end <= len(payload)
                    and int.from_bytes(payload[cursor:cursor + 8], "little") == size,
                    f"{path}: invalid appended payload for {key}")
            values = np.frombuffer(payload, dtype, count * width, cursor + 8)
            cursor = end
        require(values.size == count * width and (dtype.kind != "f" or np.isfinite(values).all()),
                f"{path}: wrong tuple count or nonfinite values in {key}")
        arrays[key] = values if width == 1 else values.reshape(count, width)
    if payload is not None:
        require(re.fullmatch(rb"\s*</AppendedData>\s*</VTKFile>\s*", payload[cursor:]),
                f"{path}: unexpected bytes after native arrays")
    if declared is not None:
        signatures = {key: spec for key, (spec, _) in schema.items() if key[0] != "Cells"}
        require(signatures == declared, f"{path}: piece array declarations differ from PVTU")
    return arrays


def _check_piece(path, declared, domain, registration, seen_cells):
    arrays = _read_piece(path, declared, domain)
    ids = arrays["PointData", "mesh_node_id"]
    require(np.all((ids >= 1) & (ids <= len(registration.joined_xyz))) and np.unique(ids).size == len(ids),
            f"{path}: unknown or duplicate joined mesh_node_id")
    disp_name = "mesh_displacement" if domain == "fluid" else "displacement"
    current = registration.joined_xyz[ids - 1] + arrays["PointData", disp_name]
    require(np.array_equal(arrays["Points", ""], current), f"{path}: current Points differ from registered reference + displacement")
    local = arrays["Cells", "connectivity"].reshape(-1, 4)
    require(np.all((local >= 0) & (local < len(ids))) and np.all(arrays["Cells", "types"] == 10)
            and np.array_equal(arrays["Cells", "offsets"], 4 * np.arange(1, len(local) + 1)),
            f"{path}: invalid local Tet4 connectivity, offsets or cell types")
    expected = registration.domains[domain]
    cell_rows = arrays["CellData", "mesh_element_id"] - expected.first_element_id
    require(np.all(arrays["CellData", "physical_tag"] == expected.physical_tag)
            and np.all((cell_rows >= 0) & (cell_rows < len(seen_cells))), f"{path}: unexpected physical tag or mesh_element_id")
    require(np.unique(cell_rows).size == len(cell_rows) and not seen_cells[cell_rows].any(),
            f"{path}: duplicate partition cell IDs")
    joined_cells = ids[local]
    require(np.array_equal(np.sort(joined_cells, axis=1), expected.expected_cells[cell_rows]),
            f"{path}: partition Tet4 connectivity differs from the official topology")
    seen_cells[cell_rows] = True
    order = np.argsort(ids)
    links = tuple(arrays["PointData", name][order] for name in ("mesh_node_id", "owner", "algebra_node_id"))
    fields = {name: arrays["PointData", native][order] for native, name in NATIVE_FIELDS[domain].items()}
    return links, joined_cells.ravel(), fields


def _frame(fluid_grid, wall_grid, ranks, registration):
    n = len(registration.joined_xyz)
    owners = np.full(n, -1, dtype=np.int64)
    algebra = np.empty(n, dtype=np.int64)
    fields = {}
    seen = {domain: np.zeros(len(mesh.expected_cells), dtype=bool) for domain, mesh in registration.domains.items()}
    domain_nodes = {domain: np.isin(np.arange(1, n + 1), mesh.joined_ids)
                    for domain, mesh in registration.domains.items()}
    for rank, (fluid, wall) in enumerate(zip(_pieces(fluid_grid, ranks), _pieces(wall_grid, ranks))):
        fl, fcells, ffields = _check_piece(*fluid, "fluid", registration, seen["fluid"])
        so, scells, sfields = _check_piece(*wall, "wall", registration, seen["wall"])
        require(all(np.array_equal(left, right) for left, right in zip(fl, so)),
                f"Rank {rank}: fluid and solid joined IDs or ownership differ")
        ids, owner, algebra_ids = fl
        require(np.array_equal(ids, np.union1d(fcells, scells)), f"Rank {rank}: joined point inventory differs from cell incidence")
        rows = ids - 1
        owned = owners[rows] == -1
        # The native owner is the lowest rank with an incident joined cell.
        owners[rows[owned]] = rank
        algebra[rows[owned]] = algebra_ids[owned]
        require(np.array_equal(owners[rows], owner) and np.array_equal(algebra[rows], algebra_ids),
                f"Rank {rank}: inconsistent owner or algebra_node_id across partition copies")
        for domain, data in (("fluid", ffields), ("wall", sfields)):
            ghosts = ~owned & domain_nodes[domain][rows]
            for name, values in data.items():
                if rank == 0:
                    fields[name] = np.empty((n, *values.shape[1:]), dtype=np.float64)
                require(np.array_equal(fields[name][rows[ghosts]], values[ghosts]),
                        f"Rank {rank}: ghost copies differ from owners for {name}")
                fields[name][rows[owned]] = values[owned]
    require(all(mask.all() for mask in seen.values()), "Incomplete partition Tet4 coverage")
    require(np.all(owners >= 0) and np.array_equal(np.sort(algebra), np.arange(n)),
            "Joined owners or algebra node IDs do not form complete unique coverage")
    selected = {name: fields[name][mesh.joined_ids - 1] for domain, mesh in registration.domains.items()
                for name in NATIVE_FIELDS[domain].values()}
    selected["interface_motion"] = selected["wall_displacement"][registration.wall_interface_rows]
    return selected


def normalize(fluid_pvd, wall_pvd, ranks, steps, dt, registration, output, run_id, audit_id):
    """Validate all requested endpoints, then write one new normalized NPZ."""
    require(bool(steps) and bool(run_id.strip()) and bool(audit_id.strip()), "Expected endpoints, run ID and audit ID")
    metadata = official.normalized_metadata(run_id, audit_id)
    series = {field: [] for field in metadata["fields"]}
    endpoints = []
    for fluid, wall, endpoint in _endpoints(fluid_pvd, wall_pvd, ranks, steps, dt):
        try:
            with np.errstate(over="raise", invalid="raise"):
                fields = _frame(fluid, wall, ranks, registration)
        except (ValueError, OSError, KeyError, ET.ParseError, FloatingPointError) as exc:
            raise ValueError(f"Step {endpoint['step']}: {exc}") from exc
        for name, values in fields.items():
            series[name].append(values)
        endpoints.append(endpoint)
    official.write_normalized(output, metadata, [entry["canonical_time"] for entry in endpoints], registration.meshes, series)
    return endpoints


def _load_official(repo, maps_path, receipt):
    manifest = json.loads((AUDIT_DIR / "official-inputs.json").read_text(encoding="utf-8"))
    require(manifest["commit"] == official.COMMIT and manifest["case"].rstrip("/") == official.CASE,
            "Wrong official input manifest")
    for name in [f"{official.CASE}/svFSI.inp", *manifest["input_dependencies"]]:
        require(_digest(repo / name) == manifest["files"][name]["sha256"], f"Official input SHA-256 mismatch: {name}")
    _checked_maps(maps_path, receipt)
    with np.load(maps_path, allow_pickle=False) as maps:
        return _registration(repo / official.CASE, maps)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fluid-pvd", required=True, type=Path)
    parser.add_argument("--solid-pvd", required=True, type=Path)
    parser.add_argument("--ranks", required=True, type=int, help="MPI size from the run receipt")
    parser.add_argument("--repo", required=True, type=Path, help="pinned svFSI-Tests checkout")
    parser.add_argument("--mesh-maps", required=True, type=Path, help="audited official_mesh_maps.npz")
    parser.add_argument("--mesh-audit", type=Path, default=AUDIT_DIR / "official_mesh_audit.json")
    parser.add_argument("--run-input", type=Path, help="audited svFSI input for a fixed-step derivative")
    parser.add_argument("--steps", type=int, nargs="+", help="exact endpoint inventory if output was sparse")
    parser.add_argument("--normalized", required=True, type=Path, help="new output NPZ")
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--audit-id", required=True, help="evidence for run configuration and pressure convention")
    args = parser.parse_args(argv)
    try:
        registration = _load_official(args.repo, args.mesh_maps, args.mesh_audit)
        original_input = args.repo / official.CASE / "svFSI.inp"
        total, dt = official.time_schedule(original_input, args.run_input or original_input)
        steps = args.steps or list(range(1, total + 1))
        require(steps == sorted(set(steps)) and 1 <= steps[0] <= steps[-1] <= total,
                "Expected distinct ascending steps within the fixed schedule")
        endpoints = normalize(args.fluid_pvd, args.solid_pvd, args.ranks, steps, dt, registration,
                              args.normalized, args.run_id, args.audit_id)
    except (ValueError, OSError, KeyError, ET.ParseError, zipfile.BadZipFile, ArithmeticError) as exc:
        print(f"EONSim normalization refused: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({"ranks": args.ranks, "normalized": str(args.normalized), "endpoints": endpoints}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
