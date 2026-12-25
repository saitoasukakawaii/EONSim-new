"""Axial geometric opening in generated root VTK pairs (NumPy, Shapely 2, VTK 9).

The current annulus uses the material z=0, r=1 ring and the fixed z axis.
Summing triangle areas would count folds repeatedly. Subtract the planar union
of all Tri3 projections from the projected annulus. The inner region is the
same annular polygon scaled by 1/2 around its centroid. A separate clearance
proxy rounds each midsurface by h/2, consistent with the contact distance.
Neither area is an effective orifice area or a measurement of flow.
"""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
import shapely as sh
from shapely.affinity import scale
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOLegacy import vtkUnstructuredGridReader


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def read(path, width):
    reader = vtkUnstructuredGridReader()
    reader.SetFileName(str(path))
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.Update()
    grid = reader.GetOutput()
    require(reader.GetErrorCode() == 0 and grid.GetNumberOfCells() > 0, str(path))
    fields = grid.GetFieldData()
    stamp = tuple(fields.GetArray(s).GetTuple1(0) for s in ('CYCLE', 'TIME'))
    xyz = vtk_to_numpy(grid.GetPoints().GetData()).copy()
    cells = grid.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray())
    require((np.diff(offsets) == width).all() and np.isfinite(xyz).all(), str(path))
    conn = vtk_to_numpy(cells.GetConnectivityArray()).copy().reshape(-1, width)
    if width == 4:
        # Recover the root's reference ring, then return its current xy.
        d = vtk_to_numpy(grid.GetPointData().GetArray('displacement'))
        ref = xyz - d
        idx = np.flatnonzero((np.abs(ref[:, 2]) < 1.e-10)
                             & (np.abs(np.linalg.norm(ref[:, :2], axis=1) - 1.) < 1.e-10))
        require(6 <= len(idx) <= 36 and len(idx) % 3 == 0, 'expected generated root annulus')
        order = np.argsort(np.arctan2(ref[idx, 1], ref[idx, 0]))
        ring = sh.Polygon(xyz[idx[order], :2])
        require(ring.is_valid and ring.area > 0, 'degenerate projected ring')
        return stamp, ring
    labels = vtk_to_numpy(grid.GetCellData().GetArray('leaflet'))
    require(set(labels) == {0, 1, 2}, 'expected three leaflets')
    return stamp, xyz[conn, :2]


def footprint(tri, radius, sides):
    if radius == 0:
        pts = tri
    else:
        # For each convex triangle, the Minkowski sum with a polygon is
        # the convex hull of all vertex sums. Projection commutes with sum.
        a = 2*np.pi*np.arange(sides)/sides
        circle = radius*np.stack((np.cos(a), np.sin(a)), axis=1)
        pts = (tri[:, :, None, :] + circle).reshape(len(tri), -1, 2)
    return sh.union_all(sh.convex_hull(sh.multipoints(pts)))


def measure(ring, tri, h, sides):
    inner = scale(ring, xfact=.5, yfact=.5, origin='centroid')
    def gap(r):
        clear = ring.difference(footprint(tri, r, sides))
        return np.array([clear.area, clear.intersection(inner).area])
    exact = gap(0)
    # A regular polygon inscribed in a disk underestimates its projection.
    # Circumscribing the same disk gives a lower bound on the open area.
    hi = gap(h/2)
    lo = gap(h/(2*np.cos(np.pi/sides)))
    eps = 1.e-11*ring.area
    require((lo <= hi + eps).all() and (hi <= exact + eps).all()
            and exact[0] <= ring.area + eps, 'inconsistent opening bounds')
    return dict(annulus_area=ring.area, gap_area=exact[0], gap_fraction=exact[0]/ring.area,
                inner_gap_area=exact[1], outer_gap_area=exact[0]-exact[1],
                rounded_fraction_lo=lo[0]/ring.area, rounded_fraction_hi=hi[0]/ring.area,
                rounded_inner_area_lo=lo[1], rounded_inner_area_hi=hi[1])


def check():
    # A square shadow with reversed duplicate triangles inside a larger square.
    tri = np.array([[[0, 0], [1, 0], [1, 1]], [[0, 0], [0, 1], [1, 1]]], float)
    tri = np.concatenate([tri, tri[:, ::-1]])
    d = measure(sh.box(-1, -1, 2, 2), tri, .2, 64)
    require(abs(d['gap_area']-8.) < 1.e-12 and abs(d['inner_gap_area']-1.25) < 1.e-12,
            'footprint union or center check')
    true_fraction = (8.-.4-.01*np.pi)/9.
    require(d['rounded_fraction_lo'] < true_fraction < d['rounded_fraction_hi'],
            'rounded-square bounds')
    d = measure(sh.box(0, 0, 1, 1), tri, .2, 64)
    require(d['gap_area'] == 0. and d['rounded_fraction_hi'] == 0., 'closed test')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prefix', type=Path, help='prefix used with --vtk')
    parser.add_argument('--thickness', type=float, default=.04)
    parser.add_argument('--sides', type=int, default=128)
    args = parser.parse_args()
    require(args.sides >= 8 and np.isfinite(args.thickness) and args.thickness >= 0,
            'need nonnegative thickness and at least 8 polygon sides')
    check()
    pre = args.prefix
    frames = sorted(pre.parent.glob(pre.name+'_leaflets_*.vtk'))
    require(frames, 'no leaflet frames')
    writer = None
    for leaf in frames:
        tail = leaf.name[len(pre.name+'_leaflets_'):]
        volume = pre.parent / (pre.name+'_volume_'+tail)
        require(volume.is_file(), str(volume))
        stamp, ring = read(volume, 4)
        step, tri = read(leaf, 3)
        require(stamp == step and int(tail[:-4]) == step[0], 'mismatched VTK frames')
        row = dict(step=int(step[0]), t=step[1], thickness=args.thickness, sides=args.sides,
                   **measure(ring, tri, args.thickness, args.sides))
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator='\n')
            writer.writeheader()
        writer.writerow(row)


if __name__ == '__main__':
    main()
