"""Analytical manufactured fixtures for the normalized FSI field comparison."""

import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from compare_fields import ComparisonError, FIELD_DOMAINS, OPTIONAL_FIELDS, compare


def manufactured(role, optional=False):
    # Two tets on opposite sides of z=0, with heights 1 and 2. The wall
    # mirrors them across y=0. The two interface triangles lie in y=0.
    ids = {
        "fluid": [40, 9, 31, 16, 52],
        "wall": [140, 109, 131, 116, 152],
        "interface": [240, 209, 216, 252],
    }
    xyz = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 0., -2.]])
    arrays = {"times": np.array([0.0, 0.25])}
    for domain, node_ids in ids.items():
        node_ids = np.array(node_ids, dtype=np.int64)
        arrays[f"{domain}_node_ids"] = node_ids
        if domain == "interface":
            arrays[f"{domain}_reference_xyz"] = xyz[[0, 1, 3, 4]]
            arrays[f"{domain}_cells"] = node_ids[[[0, 1, 2], [0, 1, 3]]]
        else:
            reflection = [1, -1, 1] if domain == "wall" else [1, 1, 1]
            arrays[f"{domain}_reference_xyz"] = xyz * reflection
            arrays[f"{domain}_cells"] = node_ids[[[0, 1, 2, 3], [0, 1, 2, 4]]]

    units = {
        "fluid_pressure": "Pa", "fluid_velocity": "m/s", "wall_velocity": "m/s",
        "wall_displacement": "m", "ale_displacement": "m", "interface_motion": "m",
        "interface_traction": "Pa", "interface_force": "N",
    }
    fields = {
        name: {"unit": units[name], "definition": f"manufactured {name}"}
        for name in FIELD_DOMAINS if optional or name not in OPTIONAL_FIELDS
    }
    fields["fluid_pressure"]["gauge"] = "common manufactured pressure datum"
    for name in OPTIONAL_FIELDS:
        if name in fields:
            fields[name].update(surface_configuration="reference", sign_convention="fluid on wall")
    metadata = {
        "schema_version": 1,
        "source": {"run_id": f"manufactured {role}", "audit_id": f"analytical fixture {role}"},
        "registration": {
            "coordinate_frame": "manufactured Cartesian XYZ", "coordinate_unit": "m",
            "reference_configuration": "manufactured undeformed geometry",
            "time_origin": "manufactured initial state", "time_unit": "s",
        },
        "meshes": {
            domain: {"node_id_namespace": f"fixture {domain} stable IDs", "original_topology_id": domain}
            for domain in ids
        },
        "fields": fields,
    }

    ntime = len(arrays["times"])
    scale = np.array([1.0, 2.0]) if role == "candidate" else np.zeros(ntime)
    pressure = 2 + xyz[:, 0] + scale[:, None] * xyz[:, 2]
    wall_y = arrays["wall_reference_xyz"][:, 1]
    interface_z = arrays["interface_reference_xyz"][:, 2]
    vectors = {
        "fluid_velocity": np.tile([1., 2., 2.], (ntime, 5, 1)) + scale[:, None, None] * [0., 0., 0.25],
        "wall_velocity": [1., 0., 0.] + (scale[:, None] * wall_y)[:, :, None] * [1., 0., 0.],
        "wall_displacement": [0., 4., 0.] + (scale[:, None] * wall_y)[:, :, None] * [0., 2., 0.],
        "ale_displacement": np.zeros((ntime, 5, 3)),
        "interface_motion": [0., 0., 2.] + (scale[:, None] * interface_z)[:, :, None] * [3., 4., 0.],
    }
    if role == "candidate":
        vectors["ale_displacement"][1, :, 2] = 2.0
    if optional:
        vectors["interface_traction"] = np.tile([0., 0., 3.], (ntime, 4, 1)) + scale[:, None, None] * [1., 0., 0.]
        vectors["interface_force"] = [0., 4., 0.] + scale[:, None] * [3., 0., 4.]
    arrays.update({f"field_{field}": values for field, values in vectors.items()})
    arrays["field_fluid_pressure"] = pressure
    return arrays, metadata


def permute_nodes_and_cells(arrays):
    for domain in ("fluid", "wall", "interface"):
        ids_key = f"{domain}_node_ids"
        order = np.roll(np.arange(len(arrays[ids_key]))[::-1], 1)
        arrays[ids_key] = arrays[ids_key][order]
        xyz_key = f"{domain}_reference_xyz"
        arrays[xyz_key] = arrays[xyz_key][order]
        cells_key = f"{domain}_cells"
        arrays[cells_key] = arrays[cells_key][::-1, ::-1]
        for field, field_domain in FIELD_DOMAINS.items():
            key = f"field_{field}"
            if field != "interface_force" and key in arrays and field_domain == domain:
                arrays[key] = arrays[key][:, order]


class CompareFieldsTest(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.reference = self.root / "reference.npz"
        self.candidate = self.root / "candidate.npz"
        self.probes = self.root / "probes.json"

    def write_run(self, role, arrays, metadata):
        np.savez(getattr(self, role), metadata=np.array(json.dumps(metadata)), **arrays)

    def write_pair(self, optional=False):
        for role in ("reference", "candidate"):
            self.write_run(role, *manufactured(role, optional))

    def test_analytic_weighted_fields_and_probes_with_permutations(self):
        self.write_run("reference", *manufactured("reference"))
        arrays, metadata = manufactured("candidate")
        permute_nodes_and_cells(arrays)
        self.write_run("candidate", arrays, metadata)
        self.probes.write_text(json.dumps([
            {"name": "pressure vertex", "field": "fluid_pressure", "node_id": 52},
            {"name": "pressure interior", "field": "fluid_pressure", "cell_node_ids": [31, 16, 40, 9],
             "barycentric": [0.1, 0.2, 0.3, 0.4]},
            {"name": "interface interior", "field": "interface_motion", "cell_node_ids": [252, 240, 209],
             "barycentric": [0.25, 0.25, 0.5]},
        ]), encoding="utf-8")
        with patch("compare_fields.CELL_BATCH_SIZE", 1):
            report = compare(self.reference, self.candidate, self.probes)
        self.assertEqual(report["times"], [0., 0.25])
        self.assertEqual(report["meshes"]["fluid"]["reference_measure"], 0.5)
        self.assertEqual(report["meshes"]["wall"]["reference_measure"], 0.5)
        self.assertEqual(report["meshes"]["interface"]["reference_measure"], 1.5)
        fields = report["fields"]

        # A unit-height tet has mean x=1/4 and mean x^2=1/10. The two
        # volumes weight z^2 by 1:2, giving mean (1+2*4)/(3*10)=3/10.
        pressure = fields["fluid_pressure"]
        self.assertEqual(pressure["gauge"], "common manufactured pressure datum")
        for factor, row in enumerate(pressure["series"], start=1):
            self.assertAlmostEqual(row["reference_l2"], np.sqrt(51 / 20), places=14)
            self.assertAlmostEqual(row["absolute_l2"], factor * np.sqrt(3 / 20), places=14)
            self.assertAlmostEqual(row["rms"], factor * np.sqrt(3 / 10), places=14)
            self.assertAlmostEqual(row["relative_l2"], factor / np.sqrt(17), places=14)
            self.assertEqual(row["relative_l2_status"], "defined")
            self.assertEqual(row["maximum_absolute_error"], 2 * factor)
            self.assertEqual(row["maximum_node_id"], 52)
        node, interior = pressure["probes"]
        self.assertEqual(node["reference_xyz"], [0., 0., -2.])
        self.assertEqual([row["difference"] for row in node["series"]], [[-2.], [-4.]])
        np.testing.assert_allclose(interior["reference_xyz"], [0.4, 0.1, 0.2])
        np.testing.assert_allclose([row["reference"] for row in interior["series"]], [[2.4], [2.4]])
        np.testing.assert_allclose([row["candidate"] for row in interior["series"]], [[2.6], [2.8]])

        velocity = fields["fluid_velocity"]["series"][0]
        self.assertAlmostEqual(velocity["relative_l2"], 1 / 12, places=14)
        self.assertEqual(velocity["maximum_node_id"], 9)
        self.assertAlmostEqual(fields["wall_velocity"]["series"][0]["rms"], np.sqrt(1 / 10), places=14)
        self.assertAlmostEqual(fields["wall_displacement"]["series"][1]["relative_l2"], np.sqrt(1 / 10), places=14)

        # On each triangle the mean of z^2 is height^2/6. Area weights
        # of 1:2 give a domain mean of 1/2; the error direction has norm 5.
        interface = fields["interface_motion"]
        first = interface["series"][0]
        self.assertAlmostEqual(first["absolute_l2"], 5 * np.sqrt(3 / 4), places=14)
        self.assertAlmostEqual(first["rms"], 5 / np.sqrt(2), places=14)
        self.assertAlmostEqual(first["relative_l2"], 5 / (2 * np.sqrt(2)), places=14)
        self.assertEqual(first["maximum_absolute_error"], 10.)
        self.assertEqual(first["maximum_node_id"], 252)
        probe = interface["probes"][0]
        self.assertEqual(probe["reference_xyz"], [0.5, 0., -0.5])
        self.assertEqual(probe["series"][0]["difference"], [-1.5, -2., 0.])
        self.assertEqual(probe["series"][0]["absolute_error"], 2.5)

        first, second = fields["ale_displacement"]["series"]
        self.assertIsNone(first["relative_l2"])
        self.assertEqual(first["relative_l2_status"], "zero_reference_zero_error")
        self.assertEqual(first["rms"], 0.0)
        self.assertIsNone(second["relative_l2"])
        self.assertEqual(second["relative_l2_status"], "zero_reference_nonzero_error")
        self.assertAlmostEqual(second["rms"], 2.0, places=14)
        for field in OPTIONAL_FIELDS:
            self.assertEqual(fields[field]["status"], "NOT RUN")

    def test_pressure_offset_is_measured_and_tiny_reference_is_nonzero(self):
        for role, pressure in (("reference", 1.0e-200), ("candidate", 3.0e-200)):
            arrays, metadata = manufactured(role)
            arrays["field_fluid_pressure"].fill(pressure)
            self.write_run(role, arrays, metadata)
        rows = compare(self.reference, self.candidate)["fields"]["fluid_pressure"]["series"]
        for row in rows:
            self.assertEqual(row["relative_l2_status"], "defined")
            self.assertAlmostEqual(row["relative_l2"], 2.0, places=14)
            self.assertAlmostEqual(row["rms"] / 2.0e-200, 1.0, places=14)

    def test_equivalent_optional_traction_and_supplied_resultant(self):
        self.write_pair(optional=True)
        fields = compare(self.reference, self.candidate)["fields"]
        traction = fields["interface_traction"]["series"][0]
        self.assertAlmostEqual(traction["absolute_l2"], np.sqrt(1.5), places=14)
        self.assertAlmostEqual(traction["relative_l2"], 1 / 3, places=14)
        force = fields["interface_force"]["series"][0]
        self.assertEqual(fields["interface_force"]["representation"], "supplied_resultant")
        self.assertEqual(force["difference"], [3., 0., 4.])
        self.assertEqual(force["absolute_l2"], 5.)
        self.assertEqual(force["relative_l2"], 1.25)

    def test_rejects_missing_and_invalid_arrays(self):
        self.write_run("reference", *manufactured("reference"))
        cases = {
            "field_wall_velocity": (None, "missing.*field_wall_velocity"),
            "field_fluid_pressure": (np.zeros((1, 5)), "expected.*2, 5"),
            "field_ale_displacement": (np.full((2, 5, 3), np.inf), "ale_displacement.*nonfinite"),
            "field_wall_displacement": (np.zeros((2, 5, 3), dtype=int), "float32 or float64"),
            "times": (np.array([0., np.nan]), "times.*nonfinite"),
            "fluid_reference_xyz": (np.full((5, 3), np.inf), "fluid_reference_xyz.*nonfinite"),
            "fluid_node_ids": (np.array([40, 9, 31, 16, 16]), "duplicate stable node IDs"),
            "fluid_cells": (np.array([[40, 9, 31, 99], [40, 9, 31, 52]]), "unknown stable node IDs"),
            "interface_cells": (np.array([[240, 209, 216], [216, 240, 209]]), "duplicate cells"),
        }
        for key, (replacement, message) in cases.items():
            with self.subTest(key=key):
                arrays, metadata = manufactured("candidate")
                if replacement is None:
                    del arrays[key]
                else:
                    arrays[key] = replacement
                self.write_run("candidate", arrays, metadata)
                with self.assertRaisesRegex(ComparisonError, message):
                    compare(self.reference, self.candidate)

    def test_rejects_time_mesh_and_coordinate_mismatches(self):
        self.write_run("reference", *manufactured("reference"))
        arrays, _ = manufactured("candidate")
        shifted_xyz = arrays["wall_reference_xyz"].copy()
        shifted_xyz[0, 0] = np.nextafter(0., 1.)
        cases = (
            ("times", np.array([0., np.nextafter(0.25, 1.)]), "Timestamps must match exactly"),
            ("times", np.array([0.25]), "Timestamps must match exactly"),
            ("times", np.array([0., 0.]), "strictly increasing"),
            ("fluid_cells", np.array([[40, 9, 31, 16], [52, 9, 31, 16]]), "fluid topology mismatch"),
            ("interface_cells", np.array([[240, 209, 216], [209, 216, 252]]), "interface topology mismatch"),
            ("wall_reference_xyz", shifted_xyz, "wall reference coordinates differ for node ID 140"),
        )
        for key, replacement, message in cases:
            with self.subTest(key=key, message=message):
                arrays, metadata = manufactured("candidate")
                arrays[key] = replacement
                self.write_run("candidate", arrays, metadata)
                with self.assertRaisesRegex(ComparisonError, message):
                    compare(self.reference, self.candidate)

        arrays, metadata = manufactured("candidate")
        arrays["fluid_node_ids"][0] = 41
        arrays["fluid_cells"][arrays["fluid_cells"] == 40] = 41
        self.write_run("candidate", arrays, metadata)
        with self.assertRaisesRegex(ComparisonError, "fluid stable node ID sets differ"):
            compare(self.reference, self.candidate)

    def test_rejects_semantic_and_registration_mismatches(self):
        self.write_run("reference", *manufactured("reference", optional=True))
        cases = (
            (("registration", "coordinate_frame"), "Registration mismatch: coordinate_frame"),
            (("registration", "time_origin"), "Registration mismatch: time_origin"),
            (("meshes", "interface", "node_id_namespace"), "interface mesh registration mismatch"),
            (("meshes", "fluid", "original_topology_id"), "fluid mesh registration mismatch"),
            (("fields", "fluid_pressure", "gauge"), "fluid_pressure metadata mismatch: gauge"),
            (("fields", "wall_velocity", "unit"), "wall_velocity metadata mismatch: unit"),
            (("fields", "interface_motion", "definition"), "interface_motion metadata mismatch: definition"),
            (("fields", "interface_traction", "surface_configuration"), "interface_traction metadata mismatch"),
            (("fields", "interface_force", "sign_convention"), "interface_force metadata mismatch"),
        )
        for path, message in cases:
            with self.subTest(path=path):
                arrays, metadata = manufactured("candidate", optional=True)
                obj = metadata
                for key in path[:-1]:
                    obj = obj[key]
                obj[path[-1]] = "current" if path[-1] == "surface_configuration" else "inconsistent"
                self.write_run("candidate", arrays, metadata)
                with self.assertRaisesRegex(ComparisonError, message):
                    compare(self.reference, self.candidate)

        self.write_run("candidate", *manufactured("candidate"))
        with self.assertRaisesRegex(ComparisonError, "Fields supplied by only one run:.*interface_force"):
            compare(self.reference, self.candidate)

    def test_rejects_degenerate_mesh_and_arithmetic_overflow(self):
        for role in ("reference", "candidate"):
            arrays, metadata = manufactured(role)
            arrays["interface_reference_xyz"][3] = [0.5, 0., 0.]
            self.write_run(role, arrays, metadata)
        with self.assertRaisesRegex(ComparisonError, "interface.*degenerate"):
            compare(self.reference, self.candidate)

        for role, value in (("reference", -1.0e308), ("candidate", 1.0e308)):
            arrays, metadata = manufactured(role)
            arrays["field_fluid_pressure"].fill(value)
            self.write_run(role, arrays, metadata)
        with self.assertRaisesRegex(ComparisonError, "fluid_pressure.*float64 arithmetic range exceeded"):
            compare(self.reference, self.candidate)

    def test_rejects_invalid_probes(self):
        self.write_pair()
        cell = {"name": "interior", "field": "fluid_pressure", "cell_node_ids": [31, 16, 40, 9],
                "barycentric": [0.25, 0.25, 0.25, 0.25]}
        cases = (
            ({**cell, "cell_node_ids": [31, 16, 40, 52]}, "cell is absent"),
            ({**cell, "barycentric": [0.25, 0.25, 0.25, 0.24]}, "must sum to one"),
            ({**cell, "barycentric": [0.25, 0.25, 0.5, float("nan")]}, "weights in"),
            ({"name": "node", "field": "interface_motion", "node_id": 16}, "unknown stable node IDs"),
        )
        for probe, message in cases:
            with self.subTest(probe=probe):
                self.probes.write_text(json.dumps([probe]), encoding="utf-8")
                with self.assertRaisesRegex(ComparisonError, message):
                    compare(self.reference, self.candidate, self.probes)

    def test_cli_outputs_reproducible_json_or_refuses_without_a_report(self):
        self.write_pair()
        command = [sys.executable, "-B", str(Path(__file__).with_name("compare_fields.py")),
                   "--reference", str(self.reference), "--candidate", str(self.candidate)]
        first = subprocess.run(command, capture_output=True, text=True, check=True)
        second = subprocess.run(command, capture_output=True, text=True, check=True)
        self.assertEqual(first.stdout, second.stdout)
        self.assertEqual(first.stderr, "")
        report = json.loads(first.stdout)
        self.assertEqual(report["inputs"]["reference"]["sha256"], hashlib.sha256(self.reference.read_bytes()).hexdigest())
        malformed = self.root / "malformed.npz"
        malformed.write_bytes(b"not an NPZ file")
        result = subprocess.run([*command[:-1], str(malformed)], capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertEqual(result.stdout, "")
        self.assertIn("Comparison refused: candidate", result.stderr)


if __name__ == "__main__":
    unittest.main()
