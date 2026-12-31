"""Compare EONSim valve snapshots for 1, 2 and 4 MPI ranks, using VTK 9."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader


def require(ok, message):
    if not ok:
        raise ValueError(message)


def arrays(data, path):
    result = {}
    for i in range(data.GetNumberOfArrays()):
        name = data.GetArrayName(i)
        require(name and name not in result, f"{path}: missing or repeated array name")
        result[name] = vtk_to_numpy(data.GetArray(i)).copy()
        require(np.isfinite(result[name]).all(), f"{path}: nonfinite {name}")
    return result


def read(prefix, step, dt, kind):
    path = Path(f"{prefix}_{kind}_{step:06d}.vtk")
    require(path.is_file(), f"missing {path}")
    reader = vtkUnstructuredGridReader()
    errors = []
    reader.AddObserver("ErrorEvent", lambda *args: errors.append("reader error"))
    reader.SetFileName(str(path))
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.Update()
    require(not reader.GetErrorCode() and not errors, f"{path}: invalid VTK")
    grid = reader.GetOutput()
    n, m = grid.GetNumberOfPoints(), grid.GetNumberOfCells()
    require(n > 0 and m > 0, f"{path}: empty mesh")
    fields = arrays(grid.GetFieldData(), path)
    require(set(fields) == {"TIME", "CYCLE"} and fields["TIME"].shape == (1,) and
            fields["CYCLE"].shape == (1,) and fields["CYCLE"][0] == step and
            abs(fields["TIME"][0] - dt * step) <= 1.e-12, f"{path}: time mismatch")
    labels = arrays(grid.GetCellData(), path)
    nodal = arrays(grid.GetPointData(), path)
    xyz = vtk_to_numpy(grid.GetPoints().GetData()).copy()
    require(xyz.shape == (n, 3) and np.isfinite(xyz).all(), f"{path}: invalid points")
    cells = grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray()).copy()
    types = vtk_to_numpy(grid.GetCellTypesArray()).copy()
    width, cell_type = (4, 10) if kind == "volume" else (3, 5)
    require(offsets.shape == (m+1,) and np.array_equal(offsets, np.arange(m+1)*width)
            and types.shape == (m,) and (types == cell_type).all(), f"{path}: cell types")
    conn = vtk_to_numpy(cells.GetConnectivityArray()).copy().reshape(m, width)
    require(np.array_equal(np.unique(conn), np.arange(n)), f"{path}: bad point numbering")
    require(np.unique(np.sort(conn, axis=1), axis=0).shape[0] == m, f"{path}: duplicate cells")
    dx = xyz[conn[:, 1:]] - xyz[conn[:, :1]]
    discrete = {"connectivity": conn, "types": types, **labels}
    continuous = {"xyz": xyz, **nodal}
    require("velocity" in nodal and nodal["velocity"].shape == (n, 3), f"{path}: velocity")
    if kind == "volume":
        require(set(labels) == {"domain"} and labels["domain"].shape == (m,) and
                set(labels["domain"]) == {1, 2}, f"{path}: cell domains")
        require(set(nodal) == {"velocity", "pressure", "displacement", "pressure_valid"}
                and nodal["displacement"].shape == (n, 3)
                and nodal["pressure"].shape == (n,), f"{path}: missing volume arrays")
        valid = continuous.pop("pressure_valid")
        fluid = labels["domain"] == 1
        require(np.array_equal(valid, np.isin(np.arange(n), conn[fluid])) and
                (nodal["pressure"][valid == 0] == 0).all(), f"{path}: pressure coverage")
        discrete["pressure_valid"] = valid
        require((np.linalg.det(dx) > 0).all(), f"{path}: inverted current Tet4")
        reference = xyz - nodal["displacement"]
        require((np.linalg.det(reference[conn[:, 1:]] - reference[conn[:, :1]]) > 0).all(),
                f"{path}: inverted reference Tet4")
        summary = f"nodes={n}, cells={m}, fluid={fluid.sum()}, solid={(~fluid).sum()}, pressure_nodes={valid.sum()}"
    else:
        require(set(labels) == {"leaflet"} and labels["leaflet"].shape == (m,) and
                set(labels["leaflet"]) == {0, 1, 2}, f"{path}: leaflet IDs")
        require(set(nodal) == {"velocity"}, f"{path}: leaflet nodal arrays")
        require((np.linalg.norm(np.cross(dx[:, 0], dx[:, 1]), axis=1) > 0).all(),
                f"{path}: collapsed Tri3")
        groups = [set(conn[labels["leaflet"] == i].ravel()) for i in range(3)]
        require(sum(map(len, groups)) == n, f"{path}: leaflets share a vertex")
        summary = f"nodes={n}, cells={m}, leaflet_counts={np.bincount(labels['leaflet']).tolist()}"
    return discrete, continuous, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prefix", nargs=3, help="VTK prefixes in rank order 1, 2, 4")
    parser.add_argument("--steps", type=int, nargs="+", default=[24, 48, 72, 96])
    parser.add_argument("--dt", type=float, default=.125)
    parser.add_argument("--atol", type=float, default=1.e-8)
    args = parser.parse_args()
    require(len(set(args.prefix)) == 3 and len(set(args.steps)) == len(args.steps),
            "need distinct prefixes and steps")
    require(np.isfinite(args.atol) and args.atol >= 0 and args.dt > 0, "invalid tolerance or dt")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["mesh", "comparison", "field", "max_abs_difference", "step", "node", "component"])
    worst = 0.
    for kind in ("volume", "leaflets"):
        reference = ref_xyz = None
        peaks = {}
        for step in args.steps:
            snapshots = {}
            for rank, prefix in zip((1, 2, 4), args.prefix):
                discrete, data, summary = read(prefix, step, args.dt, kind)
                if reference is None:
                    print(kind, summary, file=sys.stderr)
                    reference = discrete
                for name in reference:
                    require(np.array_equal(discrete[name], reference[name]),
                            f"{prefix} {kind} step {step}: inconsistent {name}")
                if kind == "volume":
                    current_ref = data["xyz"] - data["displacement"]
                    if ref_xyz is None:
                        ref_xyz = current_ref
                    require(np.max(np.abs(current_ref - ref_xyz)) <= 1.e-12,
                            f"{prefix} step {step}: reference geometry changed")
                snapshots[rank] = data
            for a, b in ((1, 2), (1, 4), (2, 4)):
                for name, data in snapshots[a].items():
                    diff = np.abs(data - snapshots[b][name])
                    ij = np.unravel_index(np.argmax(diff), diff.shape)
                    key = f"{a}v{b}", name
                    if key not in peaks or diff[ij] > peaks[key][0]:
                        peaks[key] = diff[ij], step, int(ij[0]), int(ij[1]) if len(ij) == 2 else 0
                    worst = max(worst, diff[ij])
        for (comparison, field), (error, step, node, component) in sorted(peaks.items()):
            writer.writerow([kind, comparison, field, f"{error:.16g}", step, node, component])
    require(worst <= args.atol, f"field difference {worst:.8g} exceeds atol {args.atol:g}")
    print(f"PASS: {len(args.steps)*6} files, exact topology/labels, maximum absolute difference {worst:.9g}", file=sys.stderr)


if __name__ == "__main__":
    main()
