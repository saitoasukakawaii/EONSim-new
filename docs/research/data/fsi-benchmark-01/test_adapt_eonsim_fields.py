"""Tiny accepted-series fixtures matching the audited EONSim writer layout."""

from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import xml.etree.ElementTree as ET

import numpy as np

import adapt_eonsim_fields as adapter
from compare_fields import compare


FLUID_XYZ = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, -1, 0]], dtype=float)
WALL_XYZ = np.array([[0, 0, -1], [0, 1, 0], [0, 0, 0], [0, 0, -2], [0, -1, 0], [1, 0, 0]], dtype=float)
FLUID_TETS = np.array([[0, 1, 2, 3], [0, 1, 3, 4]])
WALL_TETS = np.array([[2, 5, 1, 0], [2, 5, 4, 3]])
FLUID_FACE = np.array([4, 1, 0, 2]), np.array([[0, 1, 2], [0, 4, 1]]), np.array([0, 1])
WALL_FACE = np.array([5, 4, 1, 2]), np.array([[2, 5, 4], [2, 1, 5]]), np.array([1, 0])
WALL_JOINED = np.array([6, 3, 1, 7, 5, 2])  # Independent expected join in original wall point order.
XYZ = np.concatenate((FLUID_XYZ, WALL_XYZ[[0, 3]]))
CELLS = ((1, (1, 2, 3, 4)), (2, (1, 2, 4, 5)), (3, (1, 2, 3, 6)), (4, (1, 2, 5, 7)))
STEPS = [1, 2, 3]
DT = Decimal("0.1")
DTYPES = {"Float64": "<f8", "Int64": "<i8", "Int32": "<i4", "UInt8": "u1"}


def fixture_registration():
    maps = {"interface_node_ids_lumen_wall": np.array([[3, 2], [5, 5], [1, 3], [2, 6]])}
    for name, (nodes, _, parents) in (("lumen_wall", FLUID_FACE), ("wall_inner", WALL_FACE)):
        maps[f"{name}_point_node_ids"] = nodes + 1
        maps[f"{name}_parent_ids"] = parents + 1
    with patch.object(adapter.official, "original_mesh", side_effect=[(FLUID_XYZ, FLUID_TETS), (WALL_XYZ, WALL_TETS)]), \
         patch.object(adapter.official, "read_face", side_effect=[FLUID_FACE, WALL_FACE]):
        return adapter._registration(None, maps)


def physical_values(ids, step, wall):
    ids = np.asarray(ids, dtype=float)
    if wall:
        return {"velocity": np.column_stack((ids * -2, ids + step, ids * 5)),
                "displacement": np.column_stack((ids / 256, ids * 0, -ids * step / 512)),
                "algorithmic_acceleration": np.zeros((len(ids), 3))}
    return {"velocity": np.column_stack((ids, ids * step, ids * -3)), "pressure": 10 * step + ids,
            "mesh_displacement": np.column_stack((-ids / 512, ids * step / 256, ids * 0)),
            "mesh_velocity": np.zeros((len(ids), 3))}


def array(parent, name, kind, values, payload):
    values = np.asarray(values, dtype=DTYPES[kind])
    attrs = {"type": kind}
    if name:
        attrs["Name"] = name
    if values.ndim > 1:
        attrs["NumberOfComponents"] = str(values.shape[1])
    if payload is not None:
        attrs.update(format="appended", offset=str(len(payload)))
        payload.extend(values.nbytes.to_bytes(8, "little"))
        payload.extend(values.tobytes())
    node = ET.SubElement(parent, "DataArray", attrs)
    if payload is None:
        node.set("format", "ascii")
        node.text = "\n".join(map(str, values.ravel().tolist()))


def write_piece(path, point_ids, owner, algebra, cell_ids, step, wall, binary):
    field = physical_values(point_ids, step, wall)
    actual = XYZ[point_ids - 1] + field["displacement" if wall else "mesh_displacement"]
    lookup = {node: row for row, node in enumerate(point_ids)}
    connectivity = [lookup[node] for i in cell_ids for node in CELLS[i - 1][1][::-1]]
    payload = bytearray() if binary else None
    root = ET.Element("VTKFile", type="UnstructuredGrid", version="0.1", byte_order="LittleEndian")
    if binary:
        root.set("header_type", "UInt64")
    grid = ET.SubElement(root, "UnstructuredGrid")
    piece = ET.SubElement(grid, "Piece", NumberOfPoints=str(len(point_ids)), NumberOfCells=str(len(cell_ids)))
    array(ET.SubElement(piece, "Points"), "", "Float64", actual, payload)
    cells = ET.SubElement(piece, "Cells")
    array(cells, "connectivity", "Int64", connectivity, payload)
    array(cells, "offsets", "Int64", np.arange(1, len(cell_ids) + 1) * 4, payload)
    array(cells, "types", "UInt8", [10] * len(cell_ids), payload)
    p_data = ET.SubElement(piece, "PointData")
    for key, values in field.items():
        array(p_data, key, "Float64", values, payload)
    array(p_data, "mesh_node_id", "Int64", point_ids, payload)
    array(p_data, "owner", "Int32", owner[point_ids - 1], payload)
    array(p_data, "algebra_node_id", "Int64", algebra[point_ids - 1], payload)
    c_data = ET.SubElement(piece, "CellData")
    array(c_data, "physical_tag", "Int32", [20 if wall else 10] * len(cell_ids), payload)
    array(c_data, "mesh_element_id", "Int64", cell_ids, payload)
    xml = ET.tostring(root)
    if binary:
        xml = xml.removesuffix(b"</VTKFile>") + b'<AppendedData encoding="raw">\n_' + payload + b"\n</AppendedData></VTKFile>"
    path.write_bytes(xml)
    return [(section.tag, [node.attrib for node in section]) for section in (piece[0], p_data, c_data)]


def write_series(directory, ranks=3, binary=False, missing_cell=False):
    allocations = [(1,), (2, 4), () if missing_cell else (3,)] if ranks == 3 else [(1, 2, 3, 4)]
    needed = [np.array(sorted({node for cell in cells for node in CELLS[cell - 1][1]}), dtype=int) for cells in allocations]
    owners = np.full(7, ranks, dtype=int)
    for rank, ids in enumerate(needed):
        owners[ids - 1] = np.minimum(owners[ids - 1], rank)
    algebra = np.argsort(np.argsort(owners, kind="stable"))
    for wall in (False, True):
        suffix = "_solid" if wall else ""
        root = ET.Element("VTKFile", type="Collection", version="0.1", byte_order="LittleEndian")
        collection = ET.SubElement(root, "Collection")
        time = 0.0
        for step in STEPS:
            time += float(DT)
            stem = f"pipe_step{step}{suffix}"
            ext = ".vtu" if ranks == 1 else ".pvtu"
            ET.SubElement(collection, "DataSet", file=stem + ext, timestep=format(time, ".17g"), group="", part="0")
            for rank, (cells, nodes) in enumerate(zip(allocations, needed)):
                ids = np.roll(nodes[::-1], step + int(wall))
                only_domain = [cell for cell in cells[::-1] if (cell > 2) == wall]
                piece = f"{stem}_rank{rank}.vtu" if ranks > 1 else stem + ext
                schema = write_piece(directory / piece, ids, owners, algebra, only_domain, step, wall, binary)
            if ranks > 1:
                index = ET.Element("VTKFile", type="PUnstructuredGrid", version="0.1", byte_order="LittleEndian")
                grid = ET.SubElement(index, "PUnstructuredGrid", GhostLevel="0")
                for name, definitions in schema:
                    section = ET.SubElement(grid, "P" + name)
                    for spec in definitions:
                        declaration = {key: val for key, val in spec.items() if key in {"type", "Name", "NumberOfComponents"}}
                        ET.SubElement(section, "PDataArray", declaration)
                for rank in reversed(range(ranks)):
                    ET.SubElement(grid, "Piece", Source=f"{stem}_rank{rank}.vtu")
                ET.ElementTree(index).write(directory / (stem + ext))
        ET.ElementTree(root).write(directory / f"pipe{suffix}.pvd")


class NativeAdapterTest(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.registration = fixture_registration()
        self.output = self.root / "eonsim.npz"

    def normalize(self, ranks=3):
        return adapter.normalize(self.root / "pipe.pvd", self.root / "pipe_solid.pvd", ranks, STEPS, DT,
                                 self.registration, self.output, "manufactured eonsim", "manufactured fixture")

    def modify_xml(self, name, query, edit):
        path = self.root / name
        tree = ET.parse(path)
        node = tree.find(query)
        self.assertIsNotNone(node)
        edit(node)
        tree.write(path)

    def test_partitioned_ascii_and_serial_raw_feed_the_comparison_core(self):
        ref_series = {}
        for step in STEPS:
            f = physical_values([1, 2, 3, 4, 5], step, False)
            w = physical_values(WALL_JOINED, step, True)
            expected = {"fluid_velocity": f["velocity"], "fluid_pressure": f["pressure"],
                        "ale_displacement": f["mesh_displacement"], "wall_velocity": w["velocity"],
                        "wall_displacement": w["displacement"], "interface_motion": w["displacement"][[4, 5, 2, 1]]}
            for name, values in expected.items():
                ref_series.setdefault(name, []).append(values)
        ref_meshes = {"fluid": (np.arange(1, 6), FLUID_XYZ, FLUID_TETS + 1),
                      "wall": (np.arange(1, 7), WALL_XYZ, WALL_TETS + 1),
                      "interface": (FLUID_FACE[0] + 1, FLUID_XYZ[FLUID_FACE[0]], FLUID_FACE[1] + 1)}
        reference = self.root / "manufactured_svfsi.npz"
        adapter.official.write_normalized(reference, adapter.official.normalized_metadata("manufactured svFSI", "fixture"),
                                         [0.1, 0.2, 0.3], ref_meshes, ref_series)
        for ranks, binary in ((3, False), (1, True), (3, True)):
            with self.subTest(ranks=ranks, binary=binary):
                write_series(self.root, ranks, binary)
                receipt = self.normalize(ranks)
                self.assertEqual(receipt[-1]["fluid_timestep"], "0.30000000000000004")
                self.assertEqual(receipt[-1]["canonical_time"], 0.3)
                report = compare(reference, self.output)
                for name in ref_series:
                    self.assertTrue(all(row["rms"] == 0 for row in report["fields"][name]["series"]))
                for name in ("interface_traction", "interface_force"):
                    self.assertEqual(report["fields"][name]["status"], "NOT RUN")
                self.output.unlink()

    def test_rejects_times_beyond_roundoff_unsynced_times_and_missing_step(self):
        third = "./Collection/DataSet[@file='pipe_step3.pvtu']"
        for fluid_time, solid_time, message in (("0.30000000001", "0.30000000001", "beyond roundoff"),
                                                ("0.3", "0.30000000000000004", "times differ")):
            with self.subTest(message=message):
                write_series(self.root)
                self.modify_xml("pipe.pvd", third, lambda node: node.set("timestep", fluid_time))
                self.modify_xml("pipe_solid.pvd", third.replace("step3", "step3_solid"),
                                lambda node: node.set("timestep", solid_time))
                with self.assertRaisesRegex(ValueError, message):
                    self.normalize()
                self.assertFalse(self.output.exists())
        self.modify_xml("pipe.pvd", "./Collection", lambda node: node.remove(node[-1]))
        with self.assertRaisesRegex(ValueError, "steps differ"):
            self.normalize()

    def test_rejects_changed_connectivity_ids_region_and_displacement_geometry(self):
        for query, value, message in (
            ("./UnstructuredGrid/Piece/Cells/DataArray[@Name='connectivity']", "0 0 1 2", "connectivity differs"),
            ("./UnstructuredGrid/Piece/CellData/DataArray[@Name='physical_tag']", "20", "unexpected physical tag"),
            ("./UnstructuredGrid/Piece/PointData/DataArray[@Name='mesh_node_id']", "1 1 2 3", "duplicate joined"),
            ("./UnstructuredGrid/Piece/Points/DataArray", "0 " * 12, "reference \\+ displacement"),
        ):
            with self.subTest(message=message):
                write_series(self.root)
                self.modify_xml("pipe_step1_rank0.vtu", query, lambda node: setattr(node, "text", value))
                with self.assertRaisesRegex(ValueError, message):
                    self.normalize()
                self.assertFalse(self.output.exists())

    def test_rejects_missing_piece_and_incomplete_partition_cells(self):
        write_series(self.root)
        self.modify_xml("pipe_step1.pvtu", "./PUnstructuredGrid", lambda node: node.remove(node[-1]))
        with self.assertRaisesRegex(ValueError, "missing, duplicate or unexpected rank pieces"):
            self.normalize()
        write_series(self.root, missing_cell=True)
        with self.assertRaisesRegex(ValueError, "Incomplete partition Tet4 coverage"):
            self.normalize()

    def test_rejects_wrong_association_nonfinite_and_inconsistent_ghosts(self):
        point_data = "./UnstructuredGrid/Piece/PointData"
        for mode, message in (("association", "missing or invalid.*pressure"), ("nonfinite", "nonfinite.*pressure"),
                              ("ghost", "ghost copies differ"), ("owner", "inconsistent owner")):
            with self.subTest(mode=mode):
                write_series(self.root)
                if mode == "association":
                    def move(piece):
                        pressure = piece.find("PointData/DataArray[@Name='pressure']")
                        piece.find("PointData").remove(pressure)
                        piece.find("CellData").append(pressure)
                    self.modify_xml("pipe_step1_rank0.vtu", "./UnstructuredGrid/Piece", move)
                if mode in {"nonfinite", "ghost"}:
                    value = "nan" if mode == "nonfinite" else "12345"
                    self.modify_xml("pipe_step1_rank1.vtu", point_data + "/DataArray[@Name='pressure']",
                                    lambda node: setattr(node, "text", " ".join([value] * 5)))
                if mode == "owner":
                    for suffix in ("", "_solid"):
                        self.modify_xml(f"pipe_step1{suffix}_rank1.vtu", point_data + "/DataArray[@Name='owner']",
                                        lambda node: setattr(node, "text", "1 1 1 1 1"))
                with self.assertRaisesRegex(ValueError, message):
                    self.normalize()
                self.assertFalse(self.output.exists())


if __name__ == "__main__":
    unittest.main()
