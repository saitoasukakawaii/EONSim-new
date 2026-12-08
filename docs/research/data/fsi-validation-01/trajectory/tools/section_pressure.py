"""Integrate Tet4/P1 pressure on axial cuts of the registered reference lumen."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np


def section_weights(xyz, tets, height):
    """Return nodal area weights for the plane Z=height in the reference mesh."""
    z = xyz[tets, 2]
    below = (z < height).sum(axis=1)
    weights = np.zeros(len(xyz))
    # Count a face on the plane only from the tetrahedron on its negative side.
    # For a quadrilateral, follow its boundary cyclically to split it on a diagonal.
    edge_cycles = {
        1: [(0, 1), (0, 2), (0, 3)],
        2: [(0, 2), (0, 3), (1, 3), (1, 2)],
        3: [(0, 3), (1, 3), (2, 3)],
    }
    for count, edges in edge_cycles.items():
        cut = tets[below == count]
        if not len(cut):
            continue
        nodes = np.take_along_axis(cut, np.argsort(xyz[cut, 2], axis=1), axis=1)
        points, traces = [], []
        for a, b in edges:
            left, right = xyz[nodes[:, a]], xyz[nodes[:, b]]
            fraction = (height - left[:, 2]) / (right[:, 2] - left[:, 2])
            points.append(left[:, :2] + fraction[:, None] * (right[:, :2] - left[:, :2]))
            traces.append((nodes[:, a], nodes[:, b], fraction))
        for i in range(1, len(points) - 1):
            u, v = points[i] - points[0], points[i + 1] - points[0]
            # Integral of each P1 vertex basis on a triangle is area/3.
            share = abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]) / 6
            for corner in (0, i, i + 1):
                a, b, fraction = traces[corner]
                np.add.at(weights, a, share * (1 - fraction))
                np.add.at(weights, b, share * fraction)
    if not np.isfinite(weights).all() or weights.sum() <= 0:
        raise ValueError(f"Empty or invalid lumen section at Z={height}")
    return weights


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("normalized", type=Path, help="audited common-grid NPZ")
    parser.add_argument("--reader-dir", type=Path, default=Path(__file__).resolve().parent.parent / "fsi-benchmark-01",
                        help="directory containing the repository's compare_fields.py")
    parser.add_argument("--fractions", type=float, nargs="+", default=[0.1, 0.5, 0.9])
    args = parser.parse_args()
    if not all(0 < f < 1 for f in args.fractions) or len(set(args.fractions)) != len(args.fractions):
        parser.error("axial fractions must be distinct and strictly inside (0,1)")
    sys.path.insert(0, str(args.reader_dir))
    from compare_fields import _open_run, _read_field

    with _open_run(args.normalized, "section pressure") as run:
        mesh = run.meshes["fluid"]
        pressure = _read_field(run, "section pressure", "field_fluid_pressure", (len(run.times), len(mesh.ids)))
        if not np.isfinite(pressure).all():
            raise ValueError("Nonfinite lumen pressure")
        pressure = pressure[:, mesh.order]
        zmin, zmax = mesh.xyz[:, 2].min(), mesh.xyz[:, 2].max()
        result = {"normalized_sha256": run.sha256, "source": run.metadata["source"],
                  "registration": run.metadata["registration"], "pressure": run.metadata["fields"]["fluid_pressure"],
                  "section_measure": "reference area at fixed material coordinate Z", "time": run.times.tolist(),
                  "sections": []}
        for f in args.fractions:
            height = zmin + f * (zmax - zmin)
            weights = section_weights(mesh.xyz, mesh.cells, height)
            area = weights.sum()
            result["sections"].append({"axial_fraction": f, "Z": height, "reference_area": area,
                                       "mean_pressure": (pressure @ (weights / area)).tolist()})
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
