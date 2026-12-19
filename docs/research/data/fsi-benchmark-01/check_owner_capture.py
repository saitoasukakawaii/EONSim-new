#!/usr/bin/env python3
"""Check PETSc owner and ghost rows against independent physical and projected rows."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from check_residual_capture import check
from replay_residual import json_arrays, load_json
from spatial_velocity import digest, require


def artifact_root(capture_path, artifacts):
    root = capture_path.parent / artifacts["root"]
    manifest = root / artifacts["manifest"]
    require(digest(manifest) == artifacts["manifest_sha256"], "Raw PETSc manifest digest differs")
    files = {name: sha for sha, name in (line.split(maxsplit=1) for line in manifest.read_text().splitlines())}
    require(files == artifacts["files"], "PETSc raw file list differs from manifest")
    for name, sha in files.items():
        require(digest(root / name) == sha, f"Unbound PETSc raw file {name}")
    return root


def verify_raw_case(root, raw, owners):
    """Bind every archived owner, ghost, and COO value to the independently checked rows."""
    physical = {}
    for row in raw["rows"]:
        for label, index, value in zip("xyzp", row["petsc_rows"], row["R"]):
            physical[row["owner_rank"], row["node_id"], label] = index, value
    projected = {}
    for row in raw["constraint_projection"]:
        rank, algebra, name = row["row"].split("/")
        projected[int(rank), int(algebra), name] = row["petsc_row"], row["R"]
    native_cells = {(v["cell"], v["node"], v["owner"]): v["R"] for v in raw["live_cell_rows"]}
    prefix = raw["raw_file_prefix"]
    cell_rows = {}
    for local, source in enumerate(raw["mpi_rank_to_original"]):
        for line in (root / f"{prefix}.{local}.kernel").read_text().splitlines():
            cell, node, *values = line.split()
            key = (int(cell), int(node), source)
            require(key not in cell_rows, "Duplicate raw cell contribution")
            cell_rows[key] = list(map(float, values))
    require(cell_rows == native_cells, "Raw cell rows differ from the capture receipt")
    checks = {}
    for mode, target in (("physical", physical), ("projected", projected)):
        owned, ghosts, inserted, source_rows = {}, {}, {}, set()
        for local, rank in enumerate(raw["mpi_rank_to_original"]):
            for line in (root / f"{prefix}.{local}.{mode}").read_text().splitlines():
                kind, *fields = line.split()
                if kind == "COUNTS":
                    src, entries, off, negative, ghost = map(int, fields)
                    require(src == rank and raw["coo_counts_by_original_rank"][mode][str(rank)] ==
                            dict(entries=entries, off_rank=off, negative=negative, ghost_rows=ghost),
                            "Ownership count differs in raw capture")
                    continue
                require(kind in ("OWN", "GHOST"), "Unknown raw PETSc line")
                owner, ident, label, index, value = fields
                key = int(owner), int(ident), label
                if kind == "OWN":
                    require(key[0] == rank and key not in owned, "Duplicate or misrouted owner Vec row")
                    owned[key] = int(index), float(value)
                else:
                    require((rank, key) not in ghosts, "Duplicate raw ghost row")
                    ghosts[rank, key] = int(index), float(value)
            for line in (root / f"{prefix}.{local}.coo-{mode}").read_text().splitlines():
                cell, node, local_slot, component, receiver, index, value = line.split()
                cell, node, local_slot, receiver, index = map(int, (cell, node, local_slot, receiver, index))
                rec = owners["nodes"][str(node)]
                slot = "xyzp".index(component)
                source_key = (cell, node, rank, slot)
                require(source_key not in source_rows and owners["cells"][str(cell)]["owner"] == rank
                        and [rank, local_slot] in rec["copies"] and rec["owner"] == receiver,
                        "Unregistered raw COO routing")
                source_rows.add(source_key)
                require(float(value) == native_cells[cell, node, rank][slot], "Raw COO value differs from local kernel")
                label = rec["fluid_test_rows"][slot]
                if mode == "projected" and label == "eliminated":
                    require(index == -1, "Eliminated row entered the reduced Vec")
                    continue
                key = (receiver, node, component) if mode == "physical" else (receiver, rec["algebra"], label)
                require(target[key][0] == index, "Raw COO index differs from owner Vec")
                inserted[key] = inserted.get(key, 0.0) + float(value)
        require(owned == target, "Raw owned Vec differs from capture rows")
        require(len(source_rows) == len(native_cells) * 4 and set(inserted) == set(owned), "Raw COO coverage differs")
        by_ghost = {(x["reader"], tuple(x["key"])): x["R"] for x in raw["ghost_readback"][mode]}
        require(ghosts == {k: (owned[k[1]][0], v) for k, v in by_ghost.items()}, "Raw ghost Vec differs from capture rows")
        result = check([inserted[k] for k in owned], [row[1] for row in owned.values()])
        require(result["pass"], "PETSc owner Vec differs from explicit raw COO sum")
        checks[mode] = result | {"insertion_entries": len(source_rows), "owner_rows": len(owned),
                                 "ghost_rows": len(ghosts)}
    return checks


def check_case(raw, expected, owners):
    cells, nodes = expected["lumen_element_ids"], expected["lumen_node_ids"]
    require(raw["cells"] == cells and raw["residual_sign"] == "R"
            and raw["assembly_scope"] == "selected_fluid_cells_and_faces_pre_constraint"
            and not raw["unregistered_contributions"], "Invalid patch case")
    require(raw["state_binding"] == "same_stage_geometry_rates_material_and_face_configuration",
            "Native stages are not bound to the independent case")
    expected_raw = np.asarray(expected["assembled_total"]["eonsim"])
    input_rows = {entry["node_id"]: entry for entry in raw["rows"]}
    require(set(input_rows) == set(nodes) and len(raw["rows"]) == len(nodes), "Physical row coverage differs")
    physical, projected = {}, {}
    for node, values in zip(nodes, expected_raw):
        owner = owners["nodes"][str(node)]
        capture = input_rows[node]
        require(owner["owner"] == capture["owner_rank"], f"Original owner differs for {node}")
        for i, (label, value) in enumerate(zip(owner["fluid_test_rows"], values)):
            physical[owner["owner"], node, "xyzp"[i]] = value
            if label != "eliminated":
                row = f"{owner['owner']}/{owner['algebra']}/{label}"
                require(row not in projected, f"Duplicate projected row {row}")
                projected[row] = value, [[node, i, 1.0]]
    actual_projected = {x["row"]: x for x in raw["constraint_projection"]}
    require(set(actual_projected) == set(projected)
            and len(raw["constraint_projection"]) == len(projected), "Reduced row coverage differs")
    for row, (_, entries) in projected.items():
        require(actual_projected[row]["coefficients"] == entries, f"Constraint map differs for {row}")
    actual = np.asarray([input_rows[n]["R"] for n in nodes])
    owner_check = check(expected_raw, actual)
    reduced_check = check([val[0] for val in projected.values()], [actual_projected[row]["R"] for row in projected])
    native_by_cell = {(entry["cell"], entry["node"]): entry for entry in raw["live_cell_rows"]}
    expected_cell_coverage = sum(len(c["node_ids"]) for c in expected["tetrahedra"].values())
    require(len(native_by_cell) == len(raw["live_cell_rows"]) == expected_cell_coverage,
            "Cell insertion row coverage differs")
    cell_checks = {}
    counts = {mode: Counter() for mode in ("physical", "projected")}
    for cell, entry in expected["tetrahedra"].items():
        source = owners["cells"][cell]["owner"]
        terms = [np.asarray(x["eonsim"]) for x in entry["volume"].values()]
        faces = [np.asarray(term["eonsim"]) for face in entry["faces"].values() for term in face["terms"].values()]
        expected_cell = sum(terms + faces)
        observed = []
        for node in entry["node_ids"]:
            row = native_by_cell[int(cell), node]
            rec = owners["nodes"][str(node)]
            require(row["owner"] == source and source in {copy[0] for copy in rec["copies"]},
                    f"Invalid source rank for {cell}/{node}")
            observed.append(row["R"])
            for label in rec["fluid_test_rows"]:
                for mode in counts:
                    counts[mode][source, "entries"] += 1
                    if mode == "projected" and label == "eliminated":
                        counts[mode][source, "negative"] += 1
                    elif rec["owner"] != source:
                        counts[mode][source, "off_rank"] += 1
        cell_checks[cell] = check(expected_cell, observed)
    for mode in counts:
        for rank, info in raw["coo_counts_by_original_rank"][mode].items():
            for key in ("entries", "negative", "off_rank"):
                require(info[key] == counts[mode][int(rank), key], f"{mode}: rank {rank} {key} differs")
    ghosts = {}
    for mode, entries in raw["ghost_readback"].items():
        ref = physical if mode == "physical" else {tuple(row.split("/")): data[0] for row, data in projected.items()}
        check_values = []
        seen = set()
        for entry in entries:
            key = tuple(entry["key"])
            owner, node, label = key
            registered = owners["nodes"][str(node)] if mode == "physical" else next(
                rec for rec in owners["nodes"].values() if rec["algebra"] == node)
            require(registered["owner"] == owner and entry["reader"] != owner
                    and entry["reader"] in {copy[0] for copy in registered["copies"]}, "Unregistered ghost row")
            require((entry["reader"], key) not in seen, "Duplicate ghost readback")
            seen.add((entry["reader"], key))
            if mode == "projected":
                key = tuple(str(i) for i in key)
            check_values.append((ref[key], entry["R"]))
        require(len(check_values) == sum(x["ghost_rows"] for x in raw["coo_counts_by_original_rank"][mode].values()),
                f"{mode}: ghost row coverage differs")
        ghosts[mode] = check([a for a, _ in check_values], [b for _, b in check_values]) | {"rows": len(check_values)}
    require(all(x["pass"] for x in [owner_check, reduced_check, *ghosts.values(), *cell_checks.values()]),
            "Independent patch reconstruction does not close")
    return {"status": "PASS", "original_ranks": raw["mpi_rank_to_original"], "runtime": raw["runtime"],
            "physical_owner_rows": owner_check | {"rows": len(physical)},
            "projected_owner_rows": reduced_check | {"rows": len(projected)},
            "live_cell_rows": cell_checks, "ghost_rows": ghosts, "coo_counts": raw["coo_counts_by_original_rank"],
            "native_capture_hashes": raw["hashes"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("capture", "replay", "owners", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    data, replay, owners = (load_json(path) for path in (args.capture, args.replay, args.owners))
    require(data["schema"] == 1 and data["step"] == replay["step"]
            and data["history_sha256"] == replay["history_sha256"] == owners["history_sha256"],
            "Capture, owner or independent replay identity differs")
    root = artifact_root(args.capture, data["raw_artifacts"])
    cases = {}
    for tag, modes in data["patches"].items():
        cases[tag] = {}
        for mode, models in modes.items():
            raw = models["eonsim"]
            require(raw["hashes"]["owners"] == digest(args.owners)
                    and raw["hashes"]["independent_replay"] == digest(args.replay), "Owner or replay hash differs")
            cases[tag][mode] = check_case(raw, replay["patches"][tag][mode], owners)
            cases[tag][mode]["raw_petsc_capture"] = verify_raw_case(root, raw, owners)
    output = {"schema": 1, "status": "PASS_EONSIM_PATCH_PETSC_OWNER_AND_GHOST",
              "scope": "selected fluid rows on two original partition classes, compact patch Vec",
              "capture_sha256": digest(args.capture), "raw_manifest_sha256": data["raw_artifacts"]["manifest_sha256"],
              "independent_replay_sha256": digest(args.replay),
              "owner_map_sha256": digest(args.owners), "cases": cases}
    with args.output.open("x", encoding="utf-8") as file:
        json.dump(output, file, indent=2, default=json_arrays, allow_nan=False)
        file.write("\n")


if __name__ == "__main__":
    main()
