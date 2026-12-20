#!/usr/bin/env python3
"""Extract consecutive native endpoint records for a patch of official svFSI run 772."""

import argparse
import json
import struct
from pathlib import Path

import numpy as np

from verify_pipe3d_endpoints import (
    Inputs, cell_keys, check, coord_index, grid, load_mesh, parse_sv_history,
    point_arrays, topology_arrays,
)


HERE = Path(__file__).resolve().parent


def result_keys(inputs, path, lumen, rows):
    requested = topology_arrays("Cells") | {("Cells", "types"), ("CellData", "Mesh_ID")}
    piece, data = inputs.vtk(path, requested | point_arrays("Velocity", "Pressure", "Displacement"))
    coords, cells = grid(piece, data)
    lumen_cells = cells[data["CellData", "Mesh_ID"] == 1]
    domain_nodes = np.unique(lumen_cells)
    lookup = coord_index(coords[domain_nodes])
    ids = domain_nodes[[lookup[tuple(x)] for x in lumen["xyz"]]]
    inverse = np.full(len(coords), -1)
    inverse[ids] = np.arange(len(ids))
    check(np.array_equal(cell_keys(inverse[lumen_cells]), cell_keys(lumen["cells"])),
          f"{path}: lumen topology changed")
    values = np.column_stack([data["PointData", k] for k in ("Velocity", "Pressure", "Displacement")])
    # Restart records have no global IDs. A repeated trace at the same reference
    # coordinate is allowed, but a lookup key shared by distinct points is ambiguous.
    keys = {tuple(values[ids[row]]): int(row + 1) for row in rows}
    check(len(keys) == len(rows), f"{path}: nonunique selected VTU field tuples")
    for x, v in zip(coords, values):
        node = keys.get(tuple(v))
        if node is not None:
            check(np.array_equal(x, lumen["xyz"][node - 1]), f"{path}: ambiguous node {node}")
    return keys


def extract_restart(raw, step, keys):
    ranks = struct.unpack_from("<i", raw)[0]
    check(ranks == 32 and len(raw) % ranks == 0, "expected the 32-rank job 772 restart layout")
    stride = len(raw) // ranks
    samples, times = {}, set()
    for rank in range(ranks):
        offset = rank * stride
        nproc, neq, ndom, points, ncpl, dofs, displ, saved, time = struct.unpack_from("<8id", raw, offset)
        check((nproc, neq, ndom, ncpl, dofs, displ, saved) == (ranks, 2, 2, 0, 7, 1, step),
              f"unexpected restart header on rank {rank}")
        check(points > 0 and 64 + 24 * points * dofs <= stride, "truncated restart record")
        times.add(time)
        arrays = np.frombuffer(raw, "<f8", count=3 * points * dofs, offset=offset + 64).reshape(3, points, dofs)
        values = np.column_stack((arrays[0, :, :4], arrays[2, :, 4:]))
        for local_index, fields in enumerate(values):
            node = keys.get(tuple(fields))
            if node is None:
                continue
            record = dict(zip(("Y", "A", "D"), arrays[:, local_index].tolist()))
            if node in samples:
                check(all(samples[node][k] == v for k, v in record.items()),
                      f"inconsistent restart copies for node {node}")
            else:
                samples[node] = {**record, "record_locations": []}
            samples[node]["record_locations"].append([rank, local_index + 1])
    check(set(samples) == set(keys.values()), "missing selected nodes in restart")
    check(len(times) == 1, "rank clocks disagree")
    return times.pop(), samples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--official-case", required=True, type=Path)
    parser.add_argument("--sv-output", required=True, type=Path)
    parser.add_argument("--step", required=True, type=int, help="ending step, 1 to 80")
    parser.add_argument("--cells", required=True, nargs="+", type=int, help="original one-based lumen tet IDs")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    check(1 <= args.step <= 80, "expected an accepted endpoint from the 80-step run")
    inputs = Inputs()
    mesh, *_ = load_mesh(inputs, args.official_case)
    domain = mesh["lumen"]
    cells = sorted(set(args.cells))
    check(cells[0] >= 1 and cells[-1] <= len(domain["cells"]), "lumen cell ID out of range")
    connectivity = domain["cells"][np.asarray(cells) - 1]
    rows = np.unique(connectivity)
    dt, spectral_radius, history = parse_sv_history(inputs, args.sv_output, args.official_case)
    endpoints = []
    for step in (args.step - 1, args.step):
        if step == 0:
            samples = {int(row + 1): {k: [0.0] * 7 for k in ("Y", "A", "D")} for row in rows}
            endpoints.append(dict(step=0, time=0.0, source="pinned cold-start initial condition", nodes=samples))
            continue
        check(set(history[step]) == {"FS", "MS"}, f"missing solver history at step {step}")
        keys = result_keys(inputs, args.sv_output / f"result_{step:03d}.vtu", domain, rows)
        time, samples = extract_restart(inputs.read(args.sv_output / f"stFile_{step:03d}.bin"), step, keys)
        check(abs(time - step * dt) <= 1e-14, "restart clock differs from the official endpoint")
        endpoints.append(dict(step=step, time=time, source="native restart", nodes=samples))
    expected = {}
    for line in (HERE.parent / "baseline-772-raw-outputs.sha256").read_text().splitlines():
        sha, filename = line.split(maxsplit=1)
        expected[Path(filename).name] = sha
    case_files = json.loads((HERE.parent / "official-inputs.json").read_text())["files"]
    case_hashes = {path.split("03-pipe_3D/", 1)[1]: record["sha256"]
                   for path, record in case_files.items() if "03-pipe_3D/" in path}
    fingerprints = {}
    for filename, record in inputs.fingerprints.items():
        path = Path(filename)
        if path.is_relative_to(args.sv_output.resolve()):
            key = path.name
            digest = expected[key]
        elif path.is_relative_to(args.official_case.resolve()):
            key = path.relative_to(args.official_case.resolve()).as_posix()
            digest = case_hashes[key]
        else:
            check(path == args.sv_output.resolve().parent / "svFSI.inp", "unknown input")
            key, digest = "run/svFSI.inp", case_hashes["svFSI.inp"]
        check(record["sha256"] == digest, f"{path}: differs from the archived inputs for 772")
        fingerprints[key] = digest
    report = dict(
        schema=1, job=772, units="native svFSI", nominal_dt=dt, rho_infinity=spectral_radius,
        state_columns=["FSI x", "FSI y", "FSI z", "pressure DOF", "mesh x", "mesh y", "mesh z"],
        record_locations="[zero-based rank, one-based local record node]; duplicates are checked copies",
        cells_vtk_order={cell: (row + 1).tolist() for cell, row in zip(cells, connectivity)},
        reference_coordinates={int(row + 1): domain["xyz"][row].tolist() for row in rows},
        endpoints=endpoints, inputs_sha256=fingerprints,
    )
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
