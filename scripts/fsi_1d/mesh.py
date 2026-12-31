"""Serial Tet4 import, boundary verification and solver-compatible export."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import vtk
from scipy.spatial import cKDTree
from vtk.util.numpy_support import numpy_to_vtk, vtk_to_numpy


def require(condition, message):
    if not condition:
        raise ValueError(message)


def load(path, surface=False):
    reader = vtk.vtkXMLPolyDataReader() if surface else vtk.vtkXMLUnstructuredGridReader()
    require(Path(path).is_file(), f"Missing mesh: {path}")
    reader.SetFileName(str(path))
    reader.Update()
    grid = reader.GetOutput()
    require(grid.GetNumberOfPoints() and grid.GetNumberOfCells(), f"Empty mesh: {path}")
    x = vtk_to_numpy(grid.GetPoints().GetData()).astype(float)
    cells = grid.GetPolys() if surface else grid.GetCells()
    if not surface:
        require(np.all(vtk_to_numpy(grid.GetCellTypesArray()) == vtk.VTK_TETRA), "Tet4 only")
    n = 3 if surface else 4
    require(
        cells.GetNumberOfCells() == grid.GetNumberOfCells()
        and np.all(np.diff(vtk_to_numpy(cells.GetOffsetsArray())) == n),
        "Bad element type",
    )
    idx = vtk_to_numpy(cells.GetConnectivityArray()).reshape(-1, n)
    require(idx.min() >= 0 and idx.max() < len(x) < 2**21, "Invalid or oversized connectivity")
    return x, idx.astype(np.int32), grid


def face_keys(f):
    a, b, c = np.sort(f, axis=1).astype(np.int64).T
    return (a << 42) | (b << 21) | c


def area_vectors(x, f):
    a, b, c = x[f].transpose(1, 0, 2)
    return np.cross(b - a, c - a) * 0.5


def determinants(x, cells):
    a, b, c, d = x[cells].transpose(1, 0, 2)
    return np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a))


@dataclass
class Mesh:
    x: np.ndarray
    tet: np.ndarray
    faces: dict
    grid: object

    @classmethod
    def read(cls, spec, root, scale):
        x, tet, grid = load(root / spec["volume"])
        x *= scale
        tree = cKDTree(x)
        require(tree.query(x, k=2)[0][:, 1].min() > 0, "Duplicate volume coordinates")
        require(np.bincount(tet.ravel(), minlength=len(x)).min() > 0, "Orphan node")
        faces = {}
        for tag, path in spec["surfaces"].items():
            y, f, _ = load(root / path, True)
            err, idx = tree.query(y * scale)
            require(err.max() < 1.0e-11 and len(np.unique(idx)) == len(y), f"Unmatched surface {tag}")
            faces[int(tag)] = idx[f].astype(np.int32)
        require(min(faces) > 0 and len(faces) == len(spec["surfaces"]), "Invalid physical tags")
        det = determinants(x, tet)
        require(np.isfinite(det).all() and np.all(det != 0), "Degenerate element")
        neg = det < 0
        tet[neg] = tet[neg][:, [1, 0, 2, 3]]
        # Match every exterior triangle to its unique opposite vertex. The
        # provided surface winding and patch order are deliberately irrelevant.
        keys = np.concatenate([face_keys(np.delete(tet, i, axis=1)) for i in range(4)])
        order = np.argsort(keys)
        sorted_keys = keys[order]
        different = np.diff(sorted_keys) != 0
        require(np.all(different[1:] | different[:-1]), "Nonmanifold volume")
        single = np.r_[True, different] & np.r_[different, True]
        outer = sorted_keys[single]
        opposite = tet.T.ravel()[order[single]]
        tagged = np.concatenate([face_keys(f) for f in faces.values()])
        require(np.array_equal(np.sort(tagged), outer), "Missing, duplicate or non-exterior faces")
        for f in faces.values():
            inside = x[opposite[np.searchsorted(outer, face_keys(f))]] - x[f[:, 0]]
            flip = np.einsum("ij,ij->i", inside, area_vectors(x, f)) > 0
            f[flip] = f[flip][:, [0, 2, 1]]
        return cls(x, tet, faces, grid)

    def normal(self, tag):
        a = area_vectors(self.x, self.faces[tag])
        n = a.sum(axis=0)
        n /= np.linalg.norm(n)
        return n, float(1 - np.min((a @ n) / np.linalg.norm(a, axis=1)))

    def flatten_inlet(self, tag, tol):
        n, mismatch = self.normal(tag)
        if mismatch <= 1e-10:
            return 0.0
        ids = np.unique(self.faces[tag])
        offset = (self.x[ids] - self.x[ids].mean(axis=0)) @ n
        amount = float(abs(offset).max())
        require(amount <= tol, "Inlet is not planar within requested distance tolerance")
        self.x[ids] -= offset[:, None] * n
        require(self.normal(tag)[1] <= 1e-10, "Nonplanar inlet after correction")
        return amount

    def write(self, path, region):
        require(determinants(self.x, self.tet).min() > 0, "Inverted element after alignment")
        count = len(self.tet) + sum(map(len, self.faces.values()))
        with path.open("w", encoding="ascii", newline="\n") as stream:
            stream.write(f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n{len(self.x)}\n")
            np.savetxt(
                stream,
                np.column_stack((np.arange(1, len(self.x) + 1), self.x)),
                fmt="%d %.17g %.17g %.17g",
            )
            stream.write(f"$EndNodes\n$Elements\n{count}\n")
            start = 1
            for tag, cells in [*self.faces.items(), (region, self.tet)]:
                kind = 2 if cells.shape[1] == 3 else 4
                fmt = f"%d {kind} 2 {tag} {tag}" + " %d" * cells.shape[1]
                for i in range(0, len(cells), 100000):
                    block = cells[i : i + 100000]
                    np.savetxt(
                        stream,
                        np.column_stack((np.arange(start, start + len(block)), block + 1)),
                        fmt=fmt,
                    )
                    start += len(block)
            stream.write("$EndElements\n")

    def preview(self, path, fields, cell_fields):
        grid = self.grid
        grid.GetPoints().SetData(numpy_to_vtk(self.x, deep=True))
        grid.GetPointData().Initialize()
        grid.GetCellData().Initialize()
        for data, values in [(grid.GetPointData(), fields), (grid.GetCellData(), cell_fields)]:
            for name, value in values.items():
                arr = numpy_to_vtk(np.ascontiguousarray(value), deep=True)
                arr.SetName(name)
                data.AddArray(arr)
        writer = vtk.vtkXMLUnstructuredGridWriter()
        writer.SetFileName(str(path))
        writer.SetInputData(grid)
        require(writer.Write() == 1, "VTU export failed")


def pair(fluid, solid, wall, inner):
    require(not set(fluid.faces).intersection(solid.faces), "Overlapping FSI tags")
    a, b = fluid.faces[wall], solid.faces[inner]
    ids = np.unique(b)
    dist, lookup = cKDTree(fluid.x).query(solid.x[ids])
    require(dist.max() < 1e-11 and len(np.unique(lookup)) == len(ids), "Interface not bijective")
    mapping = np.full(len(solid.x), -1, dtype=int)
    mapping[ids] = lookup
    ka, kb = face_keys(a), face_keys(mapping[b])
    ia, ib = np.argsort(ka), np.argsort(kb)
    require(np.array_equal(ka[ia], kb[ib]), "Nonconforming interface triangles")
    require(
        np.allclose(
            area_vectors(fluid.x, a[ia]), -area_vectors(solid.x, b[ib]), atol=1.0e-17, rtol=1.0e-8
        ),
        "Interface normals do not oppose",
    )
    return ids, lookup
