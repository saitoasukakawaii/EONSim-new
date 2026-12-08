"""Replay archived first-step Newton vectors and reconstruct Tet4 geometry."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import tarfile
from xml.etree import ElementTree as ET

import h5py
import numpy as np


N = 288326
NNODES = 53297
NPARTS = 32
H = 1e-4
BLOCKS = {"velocity": (0, 3, 92760), "pressure": (3, 1, 38214),
          "mesh": (4, 3, 90666), "structure": (7, 3, 66686)}
CONFIG = {
    "845": ("aadcccc8a2ca415e7c3b23b6bab54e58d2612455", 1.0, 1.0, 1.0,
            "dat", "raw-outputs.sha256", "correction-solution.dat"),
    "848": ("a82ca9d839f7e8a780e71fabab9af6aae99dec7e", 2 / 3, 49 / 96, 8 / 15,
            "petsc", "step-evidence.sha256", "direct-stream.petsc.gz"),
}
PUB_HASH = "9b0c180a4441f3070113a0db06b7a28e8122b4cbfd9ca0c00c0db40afd66a56d"
FLUID = {"velocity": (0, 3), "pressure": (3, 1), "mesh_displacement": (4, 3)}
SOLID = {"velocity": (7, 3)}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path, opener=open):
    with opener(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def manifest(data):
    table = {}
    for line in data.splitlines():
        digest, name = line.split(maxsplit=1)
        name = name.removeprefix("*").removeprefix("./")
        require(re.fullmatch("[0-9a-f]{64}", digest) is not None and name not in table,
                f"Invalid or duplicate manifest entry: {line}")
        table[name] = digest
    return table


def record_files(root, names, expected):
    found = {name: sha(root / name) for name in names}
    for name, digest in found.items():
        require(expected.get(name, digest) == digest, f"{root}/{name}: hash mismatch")
    return found


def rows_in(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def map_roots(root, acquisition):
    arm = json.loads((root / "arm-receipt.json").read_text())
    capture = json.loads((root / "capture.json").read_text())
    capture_hash = sha(root / "capture.json")
    parts = capture["partition_sha256"]
    require(arm["job_id"] == "823" and arm["schema"] == capture["schema"] == 2
            and arm["capture_sha256"] == capture_hash and capture["rows"] == N
            and set(parts) == {"manifest.yaml"} | {f"rank_{i}.h5" for i in range(NPARTS)}
            and arm["partition_sha256"] == parts
            and acquisition["partition_sha256_by_job"] == {"845": parts, "848": parts},
            "823 map, capture and both actual run partitions must agree")
    rootmap = np.full((NNODES, 10), -2, dtype=np.int64)
    flags = np.full((NNODES, 3), -1, dtype=np.int64)
    tags = np.zeros(NNODES, dtype=np.int64)
    block_masks = {key: np.zeros(N, dtype=bool) for key in BLOCKS}
    owners, root_ranges, map_hashes = [], [], {}
    next_root = 0
    for rank in range(NPARTS):
        rowfile, slotfile = f"rows-{rank}.csv", f"slots-{rank}.csv"
        map_hashes.update(record_files(root, (rowfile, slotfile), arm["output_sha256"]))
        require(rowfile in arm["output_sha256"] and slotfile in arm["output_sha256"],
                f"823 rank {rank}: missing authenticated row or slot file")
        slots = rows_in(root / slotfile)
        entity = np.array([int(row["entity"]) - 1 for row in slots])
        column = np.array([int(row["slot"]) for row in slots])
        roots = np.array([int(row["root"]) for row in slots]).reshape(-1, 10)
        nodes = entity[::10]
        require(np.array_equal(entity, np.repeat(nodes, 10))
                and np.array_equal(column, np.tile(np.arange(10), len(nodes)))
                and len(np.unique(nodes)) == len(nodes)
                and np.all((nodes >= 0) & (nodes < NNODES)) and np.all(rootmap[nodes] == -2)
                and np.all((roots >= -1) & (roots < N)), f"823 rank {rank}: invalid slots")
        first = slots[::10]
        keys = ("interface", "fluid", "solid")
        flag_data = np.array([[int(row[key]) for key in keys] for row in slots]).reshape(-1, 10, 3)
        require(np.all((flag_data == 0) | (flag_data == 1))
                and np.all(flag_data == flag_data[:, :1])
                and all(row["tags"] == slots[10 * (i // 10)]["tags"] for i, row in enumerate(slots)),
                f"823 rank {rank}: inconsistent node metadata")
        flags[nodes] = flag_data[:, 0]
        tags[nodes] = [sum(1 << int(tag) for tag in row["tags"].split("|") if tag) for row in first]
        rootmap[nodes] = roots
        owners.append(nodes)

        rows = sorted(rows_in(root / rowfile), key=lambda row: int(row["root"]))
        limits = slice(next_root, next_root + len(rows))
        require([int(row["root"]) for row in rows] == list(range(limits.start, limits.stop)),
                f"823 rank {rank}: root range")
        known = set(nodes)
        for row in rows:
            block = "structure" if row["block"] == "solid" else row["block"]
            start, width, _ = BLOCKS[block]
            gid, comp, rid = int(row["entity"]) - 1, int(row["component"]), int(row["root"])
            require(gid in known and 0 <= comp < width and rootmap[gid, start + comp] == rid
                    and flags[gid, 0] == int(row["interface"]),
                    f"823 rank {rank}: row/slot mismatch at root {rid}")
            block_masks[block][rid] = True
        root_ranges.append(limits)
        next_root = limits.stop
    require(next_root == N and np.all(rootmap >= -1)
            and all(int(block_masks[k].sum()) == v[2] for k, v in BLOCKS.items()),
            "823 map coverage or field cardinalities")
    return rootmap, flags.astype(bool), tags, owners, root_ranges, block_masks, {
        "job": 823, "capture_job": capture["job_id"], "capture_sha256": capture_hash,
        "arm_receipt_sha256": sha(root / "arm-receipt.json"), "partition_sha256": parts,
        "files": map_hashes,
    }


def gmsh(path, volume_tag):
    data = path.read_text().splitlines()
    require(data[:3] == ["$MeshFormat", "2.2 0 8", "$EndMeshFormat"], f"{path}: Gmsh type")
    nb = data.index("$Nodes") + 1
    eb = data.index("$Elements") + 1
    nodes = np.loadtxt(data[nb + 1:nb + 1 + int(data[nb])])
    require(np.array_equal(nodes[:, 0], np.arange(1, len(nodes) + 1)), f"{path}: node order")
    cells, cell_ids, faces = [], [], {}
    for line in data[eb + 1:eb + 1 + int(data[eb])]:
        ident, kind, ntags, physical, *values = map(int, line.split())
        connectivity = [i - 1 for i in values[ntags - 1:]]
        require(ntags >= 1 and all(0 <= i < len(nodes) for i in connectivity),
                f"{path}: invalid element {ident}")
        if kind == 4:
            require(physical == volume_tag and len(connectivity) == 4, f"{path}: Tet4 cell")
            cells.append(connectivity)
            cell_ids.append(ident)
        else:
            require(kind == 2 and len(connectivity) == 3, f"{path}: boundary triangle")
            faces.setdefault(physical, []).extend(connectivity)
    return nodes[:, 1:], np.asarray(cells), np.asarray(cell_ids), {
        tag: np.unique(ids) for tag, ids in faces.items()
    }


def ordered_cells(cells):
    orderless = np.sort(cells, axis=1)
    return orderless[np.lexsort(orderless.T[::-1])]


def edges(values, cells):
    tet = values[cells]
    return tet[:, 1:] - tet[:, :1]


def load_geometry(root, rootmap, flags, tags):
    fluid_x, fc, fi, fb = gmsh(root / "lumen.msh", 10)
    solid_x, sc, si, sb = gmsh(root / "wall.msh", 20)
    xyz_to_fluid = {tuple(x): i for i, x in enumerate(fluid_x)}
    fids = np.arange(len(fluid_x))
    sids = np.full(len(solid_x), -1)
    sids[sb[12]] = [xyz_to_fluid[tuple(x)] for x in solid_x[sb[12]]]
    require(np.array_equal(np.sort(sids[sb[12]]), fb[2]), "Interface pairing")
    own_solid = sids < 0
    sids[own_solid] = len(fluid_x) + np.arange(np.count_nonzero(own_solid))
    xyz = np.vstack((fluid_x, solid_x[own_solid]))
    nodes = {"fluid": fids, "solid": sids}
    iface = np.zeros(NNODES, dtype=bool)
    iface[fb[2]] = True
    require(len(xyz) == NNODES and np.array_equal(flags[:, 0], iface)
            and np.array_equal(np.flatnonzero(flags[:, 1]), fids)
            and np.array_equal(np.flatnonzero(flags[:, 2]), np.sort(sids)), "Domain membership")
    tags_from_mesh = np.zeros(NNODES, dtype=np.int64)
    for face, ids in [(1, fb[1]), (3, fb[3]), (11, sids[sb[11]]),
                      (13, sids[sb[13]]), (14, sids[sb[14]])]:
        tags_from_mesh[ids] |= 1 << face
    require(np.array_equal(tags, tags_from_mesh), "823 boundary tags differ from raw meshes")
    fcap = ((tags & ((1 << 1) | (1 << 3))) != 0) & ~iface
    scap = (tags & ((1 << 11) | (1 << 13))) != 0
    require(np.array_equal(rootmap[iface, :3], rootmap[iface, 4:7])
            and np.array_equal(rootmap[iface, :3], rootmap[iface, 7:10])
            and np.all(rootmap[fcap, 4:7] == -1) and np.all(rootmap[scap, 9] == -1)
            and np.all(rootmap[flags[:, 1], 3] >= 0)
            and np.all(rootmap[~flags[:, 1], :7] == -1)
            and np.all(rootmap[~flags[:, 2], 7:10] == -1),
            "Shared interface roots or homogeneous constraint slots")
    domains = {}
    for key, cells, ids in (("fluid", fids[fc], fi), ("solid", sids[sc], si)):
        ref = edges(xyz, cells)
        det = np.linalg.det(ref)
        require(np.all(np.isfinite(det) & (det != 0)), f"{key}: degenerate reference cell")
        domains[key] = (cells, ids, ref, det)
    groups = {"all": iface, "excluding_end_rims": iface & ~scap, "end_rims": iface & scap,
              "inlet_rim": iface & ((tags & (1 << 11)) != 0),
              "outlet_rim": iface & ((tags & (1 << 13)) != 0)}
    return xyz, domains, nodes, groups, (fcap, scap)


def vectors(path, count):
    dtype = np.dtype([("header", ">i4", 2), ("vec", ">f8", N)])
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as stream:
        data = stream.read()
    require(len(data) == count * dtype.itemsize, f"{path}: wrong vector count or width")
    records = np.frombuffer(data, dtype)
    x = records["vec"].astype(np.float64)
    require(np.all(records["header"] == (1211214, N)) and np.isfinite(x).all(),
            f"{path}: invalid or nonfinite PETSc Vec")
    return x


def norms(v, masks):
    result = {}
    for label, x in [("global", v), *((key, v[mask]) for key, mask in masks.items())]:
        l2 = float(np.linalg.norm(x))
        result[label] = {"rows": len(x), "l2": l2, "rms": l2 / math.sqrt(len(x)),
                         "linf": float(np.max(np.abs(x)))}
    return result


def maxabs(values):
    return float(np.max(np.abs(values), initial=0.0))


def bit_equal(a, b):
    return np.array_equal(a.view(np.uint64), b.view(np.uint64))


def j_stats(displacement, domain):
    cells, ids, ref, det = domain
    ratio = np.linalg.det(ref + edges(displacement, cells)) / det
    require(np.isfinite(ratio).all(), "Nonfinite Tet4 Jacobian")
    index = np.argmin(ratio)
    return {"min": float(ratio[index]), "min_gmsh_cell_id": int(ids[index]),
            "nonpositive_cells": int(np.count_nonzero(ratio <= 0)), "cells": len(cells)}


def interface_errors(groups, fluid_v, ale_v, wall_v, ale_d, wall_d):
    result = {}
    for name, mask in groups.items():
        stats = {"nodes": int(mask.sum())}
        for key, delta in (("fluid_minus_wall_velocity", fluid_v - wall_v),
                           ("ale_minus_wall_velocity", ale_v - wall_v),
                           ("ale_minus_wall_displacement", ale_d - wall_d)):
            length = np.linalg.norm(delta[mask], axis=1)
            stats[key] = {"max_node_l2": float(length.max()), "rms_node_l2":
                          float(np.sqrt(np.mean(length**2)))}
        result[name] = stats
    return result


def check_close(actual, expected, label, *, rtol=0.0, atol=0.0):
    require(np.allclose(actual, expected, rtol=rtol, atol=atol),
            f"{label}: max absolute difference {maxabs(np.asarray(actual) - expected):.17g}")


def parse_monitor(text):
    norm_rows = [(line_no, int(m[1]), float(m[2]))
                 for line_no, line in enumerate(text.splitlines(), 1)
                 if (m := re.fullmatch(r"\s*(\d+) SNES Function norm (\S+)\s*", line))]
    searches = [(line_no, float(m[1]), float(m[2]))
                for line_no, line in enumerate(text.splitlines(), 1)
                if (m := re.fullmatch(
                    r"\s*Line search: Using full step: fnorm (\S+) gnorm (\S+)\s*", line))]
    all_search_lines = [line for line in text.splitlines() if "Line search:" in line]
    require([row[1] for row in norm_rows] == list(range(4))
            and len(searches) == len(all_search_lines) == 3,
            "Expected four SNES states and precisely three accepted full-step messages")
    require("CONVERGED_FNORM_RELATIVE iterations 3" in text, "Unexpected SNES terminal reason")
    return norm_rows, searches


def gates(text, states, masks):
    found = {}
    for line_no, line in enumerate(text.splitlines(), 1):
        if not line.startswith("field_residual "):
            continue
        tokens = dict(word.split("=") for word in line.split()[1:])
        label = tokens["name"]
        require(label in masks and label not in found, f"Duplicate or unknown gate {label}")
        a = states[0]["residual"][label]["rms"]
        b = states[-1]["residual"][label]["rms"]
        limit = float(tokens["limit"])
        require(tokens["accepted"] == "1" and int(tokens["equation_rows"]) == int(masks[label].sum())
                and int(tokens["constraint_rows"]) == 0 and float(tokens["residual_scale"]) == 1
                and b <= limit, f"{label}: terminal field gate")
        check_close([a, b, 1e-12 + 1e-8 * a],
                    [float(tokens["initial_rms"]), float(tokens["rms"]), limit],
                    label, rtol=2e-13)
        found[label] = {"stdout_line": line_no, "initial_rms": a, "terminal_rms": b, "limit": limit}
    require(set(found) == set(masks), "Missing terminal field gates")
    return found


def xml_array(piece, section, name, dtype):
    arrays = piece.find(section).findall("DataArray")
    array, = [a for a in arrays if a.get("Name") == name]
    require(array.get("format") == "ascii", f"{name}: expected ASCII VTU")
    x = np.fromstring(array.text or "", sep=" ", dtype=dtype)
    width = int(array.get("NumberOfComponents", "1"))
    return x.reshape(-1, width) if width > 1 else x


def verify_native(run, endpoint, coefficients, fields, geometry, mapping):
    xyz, domains, nodes, groups, _ = geometry
    rootmap, _, _, owners, root_ranges, masks, _ = mapping
    wall_d, mesh_v = fields
    used = {"checkpoint/current"}
    version, generation = (run / "checkpoint/current").read_text().split()
    require(version == "EONSim_checkpoint_v3" and re.fullmatch(r"generation_\d+", generation),
            "Checkpoint pointer")
    checkpoint = run / "checkpoint" / generation
    used.add((checkpoint / "manifest").relative_to(run).as_posix())
    require((checkpoint / "manifest").read_text().split() == [version, "32", "1", "0.0001", "0.0001"],
            "Checkpoint step and time")
    require({x.name for x in checkpoint.glob("state_rank*.h5")} ==
            {f"state_rank{i}.h5" for i in range(NPARTS)}, "Checkpoint rank roster")
    node_offset = 0
    checkpoints = []
    for rank in range(NPARTS):
        path = checkpoint / f"state_rank{rank}.h5"
        used.add(path.relative_to(run).as_posix())
        with h5py.File(path, "r") as file:
            meta = file["metadata"][:]
            require(meta.shape == (9,) and meta[:7].tolist() ==
                    [3, rank, NPARTS, len(owners[rank]), node_offset, NNODES, 289925]
                    and int(meta[7]) != 0 and int(meta[8]) == 1
                    and file["clock"][:].tolist() == [H, H],
                    f"{path}: checkpoint metadata or clock")
            node_offset += len(owners[rank])
            cp = {key: file[key][:] for key in
                  ("physical", "reduced", "solid_displacement", "mesh_velocity")}
            segment = coefficients[root_ranges[rank]]
            require(bit_equal(cp["reduced"][:len(segment)], segment),
                    f"{path}: reconstructed reduced endpoint differs from checkpoint")
            checkpoints.append(cp)
    require(node_offset == NNODES, "Checkpoint owner count")
    measurements = {}
    native = {}
    verified_roots = np.zeros(N, dtype=bool)
    for label, suffix, names, disp_key in (
            ("fluid", "", tuple(FLUID) + ("mesh_velocity",), "mesh_displacement"),
            ("solid", "_solid", ("velocity", "displacement"), "displacement")):
        pvd_name = f"eonsim_pipe3d{suffix}.pvd"
        pvtu_name = f"eonsim_pipe3d_step1{suffix}.pvtu"
        used.update((pvd_name, pvtu_name))
        dataset, = ET.parse(run / pvd_name).findall(".//DataSet")
        require(float(dataset.attrib["timestep"]) == H and dataset.attrib["file"] == pvtu_name,
                f"{pvd_name}: first-step clock or PVTU path")
        files = [p.attrib["Source"] for p in ET.parse(run / pvtu_name).findall(".//Piece")]
        require(len(files) == NPARTS and set(files) ==
                {f"eonsim_pipe3d_step1{suffix}_rank{i}.vtu" for i in range(NPARTS)}, "VTU roster")
        has_node = np.isin(np.arange(NNODES), nodes[label])
        native[label] = {}
        maxima = {}
        point_closed = np.zeros(NNODES, dtype=bool)
        pieces = []
        for rank in range(NPARTS):
            file = f"eonsim_pipe3d_step1{suffix}_rank{rank}.vtu"
            used.add(file)
            piece, = ET.parse(run / file).findall(".//Piece")
            ids = xml_array(piece, "PointData", "mesh_node_id", np.int64) - 1
            own = xml_array(piece, "PointData", "owner", np.int64)
            tet = xml_array(piece, "Cells", "connectivity", np.int64).reshape(-1, 4)
            count = int(piece.attrib["NumberOfCells"])
            require(len(ids) == int(piece.attrib["NumberOfPoints"]) and len(ids) == len(np.unique(ids))
                    and np.all((ids >= 0) & (ids < NNODES)) and len(tet) == count
                    and np.all((tet >= 0) & (tet < len(ids)))
                    and np.array_equal(ids[own == rank], owners[rank])
                    and np.array_equal(xml_array(piece, "Cells", "offsets", np.int64),
                                       np.arange(1, count + 1) * 4)
                    and np.array_equal(xml_array(piece, "Cells", "types", np.int64),
                                       np.full(count, 10)), f"{file}: native owner/point/Tet4 topology")
            selected = has_node[ids]
            idx = ids[selected]
            require(np.all(selected[tet]), f"{file}: wrong-domain cell")
            pieces.append(ids[tet])
            cp = checkpoints[rank]
            physical = cp["physical"].reshape(-1, 10)
            require(len(physical) == len(ids), f"{file}: checkpoint point count")
            for key in names:
                values = xml_array(piece, "PointData", key, np.float64)[selected]
                direct = FLUID if label == "fluid" else SOLID
                if key in direct:
                    start, width = direct[key]
                    rebuilt = endpoint[idx, start:start + width].reshape(values.shape)
                    saved = physical[selected, start:start + width].reshape(values.shape)
                    exact_nodes = ~groups["all"][idx] if key == "mesh_displacement" else np.ones(len(idx), bool)
                    require(np.array_equal(rebuilt[exact_nodes], values[exact_nodes]),
                            f"{file}: {key} expanded endpoint")
                    check_close(rebuilt[~exact_nodes], values[~exact_nodes],
                                f"{file}: {key} eliminated trace", rtol=8 * np.finfo(float).eps)
                    field = ("structure" if label == "solid" else
                             "mesh" if key == "mesh_displacement" else key)
                    rids = rootmap[idx, start:start + width].reshape(values.shape)
                    mask = (np.broadcast_to((own[selected] == rank).reshape(-1, 1), rids.shape)
                            if rids.ndim == 2 else own[selected] == rank)
                    actual_root = mask & (rids >= 0) & masks[field][rids]
                    rids = rids[actual_root]
                    require(not verified_roots[rids].any()
                            and bit_equal(coefficients[rids], values[actual_root]),
                            f"{file}: {key} representative root/VTU bit mismatch")
                    verified_roots[rids] = True
                else:
                    saved_key = "solid_displacement" if key == "displacement" else key
                    rebuilt = (wall_d if key == "displacement" else mesh_v)[idx]
                    saved = cp[saved_key].reshape(-1, 3)[selected]
                    tolerance = maxabs(values) * 8 * np.finfo(float).eps
                    check_close(rebuilt, values, f"{file}: {key} expanded endpoint", atol=tolerance)
                require(bit_equal(saved, values), f"{file}: {key} checkpoint/VTU bit mismatch")
                maxima[key] = max(maxima.get(key, 0.0), maxabs(rebuilt - values))
                full = native[label].setdefault(key, np.full((NNODES, *values.shape[1:]), np.nan))
                known = point_closed[idx]
                require(bit_equal(full[idx[known]], values[known]), f"{file}: inconsistent ghost VTU")
                full[idx] = values
            point_closed[idx] = True
            written_xyz = xml_array(piece, "Points", None, np.float64)[selected]
            check_close(written_xyz, xyz[idx] + native[label][disp_key][idx],
                        f"{file}: displaced coordinates", atol=5e-14)
        require(np.array_equal(point_closed, has_node) and np.array_equal(
            ordered_cells(np.concatenate(pieces)), ordered_cells(domains[label][0])),
            f"{label}: native point coverage or Gmsh topology mismatch")
        measurements[label] = {
            "pieces": len(files), "points": int(has_node.sum()), "max_abs_field_delta": maxima,
            "jacobian": j_stats(native[label][disp_key], domains[label]),
        }
    fluid, solid = native["fluid"], native["solid"]
    require(verified_roots.all(), "Missing representative owner roots in endpoint VTUs")
    return {"reduced_checkpoint_rows_bitwise": N, "representative_vtu_rows_bitwise": N,
            "native_checkpoint_field_agreement": "bitwise",
            "domains": measurements, "native_interface": interface_errors(
                groups, fluid["velocity"], fluid["mesh_velocity"], solid["velocity"],
                fluid["mesh_displacement"], solid["displacement"])}, used


def audit_run(root, job, mapping, geometry):
    source, alpha, wall_ratio, mesh_ratio, ext, manifest_file, direct_file = CONFIG[job]
    table = manifest((root / manifest_file).read_text())
    run = root
    used = {manifest_file, "solver.stdout", "solver.stderr", "launch-command.txt", "run.exit",
            "eonsim_pipe3d.csv", "official_pipe3d_comparison.yaml", direct_file}
    filenames = {name: f"snes-{name}.{ext}" for name in ("state", "residual", "update")}
    used.update(filenames.values())
    raw_state, raw_residual, raw_update = (vectors(run / filenames[k], 4) for k in filenames)
    direct = vectors(run / direct_file, 3)
    require((run / "run.exit").read_text().strip() == "0", f"{job}: run did not exit cleanly")
    require(np.all(raw_state[0] == 0) and np.all(raw_update[0] == 0), f"{job}: cold-start/monitor sentinel")
    publication_sha = None
    if job == "848":
        used.update(("publication.json", "native-streams.sha256"))
        publication_sha = sha(run / "publication.json")
        publication = json.loads((run / "publication.json").read_text())
        packed, = [item for item in publication["files"] if item["file"] == direct_file]
        native_hashes = manifest((run / "native-streams.sha256").read_text())
        require(publication_sha == PUB_HASH and publication["source_sha"] == source
                and (publication["job"], publication["step"]) == (848, 1)
                and publication["evidence_sha256"] == sha(run / manifest_file)
                and sha(run / direct_file) == packed["sha256"]
                and packed["native_sha256"] == native_hashes[direct_file.removesuffix(".gz")]
                == sha(run / direct_file, gzip.open), "848 publication/native stream identity")
    else:
        used.update(("lumen.msh", "wall.msh", "run-inputs.sha256"))
        run_inputs = manifest((run / "run-inputs.sha256").read_text())
        require(all(run_inputs[n] == table[n] for n in ("lumen.msh", "wall.msh",
                    "official_pipe3d_comparison.yaml")), "845 raw mesh/deck hashes")
    text = (run / "solver.stdout").read_text()
    norm_rows, search_rows = parse_monitor(text)
    row, = rows_in(run / "eonsim_pipe3d.csv")
    check_close([float(row[k]) for k in ("time", "accepted_dt", "evaluation_time")],
                [H, H, alpha * H], f"{job}: native time", atol=2e-20)
    require(row["step"] == "1" and row["snes_iterations"] == "3", "CSV step/iteration count")
    rootmap, _, _, _, _, masks, _ = mapping
    _, domains, _, groups, (fcap, scap) = geometry
    states = []
    for k, x in enumerate(raw_state):
        measured = norms(raw_residual[k], masks)
        check_close(measured["global"]["l2"], norm_rows[k][2], f"{job} state {k}: stdout norm", rtol=6e-13)
        physical = np.append(x, 0.0)[rootmap]
        ale = physical[:, 4:7].copy()
        wall_v = physical[:, 7:10]
        wall = (wall_ratio * H) * wall_v
        iface = groups["all"]
        ale[iface] *= wall_ratio * H
        physical[:, 4:7] = ale
        mesh_v = ale / (mesh_ratio * H)
        mesh_v[iface] = wall_v[iface]
        require(np.all(ale[fcap] == 0) and np.all(wall[scap, 2] == 0)
                and np.all(wall_v[scap, 2] == 0), f"{job} state {k}: endcap constraints")
        state = {"state": k, "stdout_snes_line": norm_rows[k][0],
                 "stdout_residual_l2": norm_rows[k][2], "residual": measured}
        state["correction_into_state"] = None
        for location, factor in (("stage", 1.0), ("endpoint", alpha)):
            state[location] = {
                "jacobian": {key: j_stats(d / factor, domains[key])
                             for key, d in (("fluid", ale), ("solid", wall))},
                "interface": interface_errors(groups, physical[:, :3] / factor, mesh_v / factor,
                                              wall_v / factor, ale / factor, wall / factor),
            }
            require(all(v["nonpositive_cells"] == 0 for v in state[location]["jacobian"].values())
                    and all(value["max_node_l2"] == 0
                            for group in state[location]["interface"].values()
                            for name, value in group.items() if name != "nodes"),
                    f"{job} state {k}: nonpositive J or nonzero reconstructed interface jump")
        if k:
            u, prev = raw_update[k], raw_state[k - 1]
            require(bit_equal(u, direct[k - 1]) and np.array_equal(prev - u, x),
                    f"{job} correction {k}: direct solution or signed replay mismatch")
            line, fnorm, gnorm = search_rows[k - 1]
            check_close([fnorm, gnorm], [norm_rows[k - 1][2], norm_rows[k][2]],
                        f"{job} correction {k}: line search residual monitor", rtol=6e-13)
            state["correction_into_state"] = {
                "index": k, "from_state": k - 1, "line_search_factor": 1.0,
                "stdout_line_search_line": line, "update_vector_equals_direct_solution_bitwise": True,
                "max_abs_state_replay_error": maxabs(x - (prev - u)),
                "raw_snes_update": norms(u, masks), "accepted_state_change": norms(x - prev, masks),
            }
        states.append(state)
    close, native_files = verify_native(run, physical / alpha, raw_state[-1] / alpha,
                                        (wall / alpha, mesh_v / alpha), geometry, mapping)
    used.update(native_files)
    for location in ("stage", "endpoint"):
        for key in domains:
            expected = float(row[f"{location}_min_{key}_j"])
            reconstructed = states[-1][location]["jacobian"][key]["min"]
            check_close(reconstructed, expected, f"{job}: {location} min J ({key})", atol=5e-14)
            close[f"{location}_min_{key}_j_csv_abs_delta"] = abs(reconstructed - expected)
            if location == "endpoint":
                check_close(close["domains"][key]["jacobian"]["min"], reconstructed,
                            f"{job}: VTU vs reconstructed endpoint min J ({key})", atol=5e-14)
    check_close(states[-1]["residual"]["global"]["l2"], float(row["residual"]),
                f"{job}: native CSV final residual", rtol=2e-13)
    absent = used - set(table)
    allowed = {"run-inputs.sha256", "run.exit", manifest_file, "publication.json", direct_file}
    require(absent <= allowed, f"{job}: files missing from native manifest: {sorted(absent - allowed)}")
    hashes = record_files(run, sorted(used), table)
    return {
        "job": int(job), "step": 1, "source_sha": source, "publication_sha256": publication_sha,
        "method": "backward_euler_cold_start" if job == "845" else "svfsi_generalized_alpha",
        "step_size": H, "alpha_f": alpha, "wall_displacement_dt_over_h": wall_ratio,
        "interior_ale_displacement_dt_over_h": mesh_ratio, "launch_command": (run / "launch-command.txt").read_text().strip(),
        "native_csv_stage_and_endpoint": row, "states": states, "terminal_field_gate": gates(text, states, masks),
        "terminal_closure": close, "source_file_sha256": hashes, "files_sealed_by_run_manifest": sorted(used & table.keys()),
    }


def audit_history(run, acquisition):
    archive = run / "diagnostic-794-evidence.tar.gz"
    raw_csv = run / "eonsim_pipe3d.csv"
    require(rows_in(raw_csv) == [], "794 history shows an accepted step")
    with tarfile.open(archive) as tar:
        def read(name):
            with tar.extractfile(name) as stream:
                return stream.read()
        receipt = manifest(read("evidence.sha256").decode())
        require(all(hashlib.sha256(read(name)).hexdigest() == value for name, value in receipt.items()),
                "794 archive evidence manifest")
        stdout = read("solver.stdout").decode()
        stderr = read("solver.stderr").decode()
        command = read("launch-command.txt").decode().strip()
        require(read("run.exit").strip() == b"1" and
                "Time-step retries exhausted: Field acceptance failed: structure (SNES reason=5)" in stderr, "794 failure cause")
        snes, field = [], {}
        for line_no, line in enumerate(stdout.splitlines(), 1):
            if match := re.fullmatch(r"\s*(\d+) SNES Function norm (\S+)\s*", line):
                snes.append({"state": int(match[1]), "reported_residual_l2": float(match[2]), "stdout_line": line_no})
            if line.startswith("field_residual "):
                data = dict(word.split("=") for word in line.split()[1:])
                field[data["name"]] = {"stdout_line": line_no, "rms": float(data["rms"]),
                                       "limit": float(data["limit"]), "passed": data["accepted"] == "1"}
        require([x["state"] for x in snes] == list(range(6)) and set(field) == set(BLOCKS)
                and [k for k, v in field.items() if not v["passed"]] == ["structure"], "794 terminal fields")
        roster = sorted(tar.getnames())
    remote = acquisition["794_remote_roster"]
    require(not any(re.search(r"\.vtu$|^checkpoint$|^snes-|^slots-|^rows-", file)
                    for file in remote), "794 additional evidence requires inspection")
    return {"job": 794, "status": "FAILED_FIELD_ACCEPTANCE", "accepted_steps": 0,
            "available": {"reported_snes_norms": snes, "terminal_field_rms": field, "exit_code": 1,
                          "launch_command": command, "archive_roster": roster, "remote_roster": remote},
            "historically_unrecoverable": [
                "Original per-row nonlinear residuals and failing structure row IDs",
                "Per-state block residuals before the terminal field RMS",
                "Per-state SNES iterates and per-correction update vectors/norms",
                "Accepted line-search factors",
                "Per-state fluid and solid min J and interface motion jumps",
                "Accepted endpoint VTU fields and checkpoint",
            ],
            "archive_sha256": sha(archive), "header_only_csv_sha256": sha(raw_csv)}


def main():
    if sys.flags.optimize:
        raise RuntimeError("Run with Python optimization disabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    require(not args.output.exists(), "Choose a fresh output directory")
    raw = args.raw
    acquisition = json.loads((raw / "acquisition.json").read_text())
    mapping = map_roots(raw / "map-823", acquisition)
    geometry = load_geometry(raw / "845", *mapping[:3])
    payload = {
        "schema": "fsi-val01-first-step-newton-v1", "status": "PASS",
        "description": "First-step Newton monitor vectors, accepted corrections and reconstructed geometry",
        "command_argv": [sys.executable, "-B", *sys.argv],
        "python_version": sys.version, "python_optimize": sys.flags.optimize,
        "numpy_version": np.__version__, "h5py_version": h5py.__version__,
        "verifier_sha256": sha(Path(__file__)), "acquisition_sha256": sha(raw / "acquisition.json"),
        "mapping": mapping[-1], "runs": [audit_run(raw / job, job, mapping, geometry) for job in CONFIG],
        "historical_794": audit_history(raw / "794", acquisition),
    }
    args.output.mkdir()
    with (args.output / "newton-first-step.json").open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(args.output / "newton-first-step.json")


if __name__ == "__main__":
    main()
