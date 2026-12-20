#!/usr/bin/env python3
"""Register a 772 native patch to the 32-rank EONSim assembly partition used by 816/827."""

import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

from verify_pipe3d_endpoints import check


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", type=Path, required=True, help="output of extract_pipe3d_history.py")
    parser.add_argument("--partition", type=Path, required=True, help="original part32 directory")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    history_bytes = args.history.read_bytes()
    history = json.loads(history_bytes)
    reference = {int(k): v for k, v in history["reference_coordinates"].items()}
    vtk_cells = {int(k): v for k, v in history["cells_vtk_order"].items()}
    manifest = Path(__file__).resolve().parents[1] / "next-run-receipts/startup-extension-receipts/partition.sha256"
    expected = {Path(name).name: sha for sha, name in
                (line.split(maxsplit=1) for line in manifest.read_text().splitlines())}
    nodes, cells, faces = {}, {}, []
    patch_nodes = list(reference)
    for name, digest in expected.items():
        path = args.partition / name
        check(hashlib.sha256(path.read_bytes()).hexdigest() == digest, f"{path}: partition digest mismatch")
    for rank in range(32):
        with h5py.File(args.partition / f"rank_{rank}.h5") as shard:
            version, my_rank, nranks, owned, owned_begin, _, _ = shard["meta"][:]
            check((version, my_rank, nranks) == (2, rank, 32), "wrong partition rank or schema")
            ids = shard["node_ids"][:]
            local_rows = np.flatnonzero(np.isin(ids, patch_nodes))
            if not len(local_rows):
                continue
            coords = shard["coordinates"][:].reshape(-1, 3)
            owners, algebra = shard["owners"][:], shard["algebra_ids"][:]
            offsets, tags = shard["boundary_offsets"][:], shard["boundary_tags"][:]
            r_offsets, regions = shard["region_offsets"][:], shard["region_tags"][:]
            for i in local_rows:
                node = int(ids[i])
                check(np.array_equal(coords[i], reference[node]), "joined node registration")
                check((i < owned) == (owners[i] == rank), "incorrect ghost flag")
                if i < owned:
                    check(algebra[i] == owned_begin + i, "inconsistent owned algebra ID")
                bounds = sorted(map(int, tags[offsets[i]:offsets[i + 1]]))
                incidence = sorted(map(int, regions[r_offsets[i]:r_offsets[i + 1]]))
                check(10 in incidence, "selected node is absent from the fluid region")
                master = "structure" if 20 in incidence else "velocity"
                rows = [master + "." + component for component in "xyz"]
                if master == "structure" and (11 in bounds or 13 in bounds):
                    rows[2] = "eliminated"
                entry = dict(owner=int(owners[i]), algebra=int(algebra[i]), region_tags=incidence,
                             boundary_tags=bounds, fluid_test_rows=rows + ["pressure"])
                saved = nodes.setdefault(node, {**entry, "copies": []})
                check(all(saved[k] == v for k, v in entry.items()), "inconsistent owner/ghost metadata")
                saved["copies"].append([rank, int(i)])
            cell_ids = shard["cell_ids"][:]
            conn = ids[shard["cell_nodes"][:].reshape(-1, 4)]
            for i in np.flatnonzero(np.isin(cell_ids, list(vtk_cells))):
                cell = int(cell_ids[i])
                order = conn[i].tolist()
                check(cell not in cells and sorted(vtk_cells[cell]) == sorted(order) and shard["cell_tags"][i] == 10,
                      "duplicate assembly cell or mismatched Tet4")
                cells[cell] = dict(owner=rank, local_index=int(i), assembly_node_order=order,
                                   vtk_slots=[vtk_cells[cell].index(n) for n in order])
            face_nodes = ids[shard["face_nodes"][:].reshape(-1, 3)]
            for i in np.flatnonzero(np.isin(face_nodes, patch_nodes).all(axis=1)):
                tri = face_nodes[i].tolist()
                face_tag = int(shard["face_tags"][i])
                parents = [c for c, tet in vtk_cells.items() if set(tri).issubset(tet)]
                if parents and face_tag in (1, 2, 3):
                    check(len(parents) == 1, "boundary face must have one lumen parent")
                    faces.append(dict(parent=parents[0], owner=rank, local_index=int(i), tag=face_tag,
                                      joined_face_id=int(shard["face_ids"][i]), assembly_node_order=tri))
    check(set(nodes) == set(reference) and set(cells) == set(vtk_cells), "incomplete patch")
    for node in nodes.values():
        check(sum(rank == node["owner"] for rank, _ in node["copies"]) == 1, "missing/duplicate row owner")
    check(all(cells[f["parent"]]["owner"] == f["owner"] for f in faces), "face and lumen parent owners differ")
    check(len({tuple(sorted(f["assembly_node_order"])) for f in faces}) == len(faces), "duplicate boundary face")
    receipt = dict(schema=1, history_sha256=hashlib.sha256(history_bytes).hexdigest(),
                   partition_manifest_sha256=hashlib.sha256(manifest.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
                   partition_fingerprint_source="next-run-receipts/startup-extension-receipts/partition.sha256",
                   indexing="original node and cell IDs one-based; ranks, local rows, algebra and vtk_slots zero-based",
                   row_projection="Official candidate YAML; fluid residual contribution only. Structure supplies the interface master row; an exterior constrained rim z row has zero test function.",
                   joined_exterior_faces=faces, nodes=nodes, cells=cells)
    args.output.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
