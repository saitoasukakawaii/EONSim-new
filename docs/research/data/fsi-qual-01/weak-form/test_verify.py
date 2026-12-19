"""Test the independent equation and the four-vector CLI gate."""

import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np


def make_case(directory):
    xyz = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 0., -1.]]
    free_rows = np.full((5, 10), -1)
    free_rows[4, 7] = 0
    previous = np.zeros((5, 10))
    previous[4, 7] = -1
    histories = {name: np.zeros((5, 3)) for name in (
        "fluid_rate", "solid_displacement", "solid_acceleration", "mesh_velocity", "mesh_acceleration",
    )}
    np.savez(directory / "input.npz", xyz=xyz, fluid_tets=[[0, 1, 2, 3]], solid_tets=[[0, 2, 1, 4]],
             pressure_faces=[[0, 1, 3]], pressure_parent=[0], free_row=free_rows, previous=previous,
             **histories)
    settings = {
        "physics": dict(dt=1, alpha_f=1, alpha_m=1, gamma=1, wall_beta_over_gamma=1,
                        internal_ale_beta_over_gamma=1, density=3, viscosity=1, solid_density=6,
                        solid_young=12, solid_poisson=0, mesh_young=1, mesh_poisson=0, pressure=2, backflow=.4),
        "protocol": dict(residual_atol=1e-12, residual_rtol=1e-8, linear_atol=1e-12, linear_rtol=1e-8,
                         action_atol=1e-12, action_rtol=1e-8, rhs_sign=1),
        "expected_counts": dict(points=5, fluid_tets=1, solid_tets=1, pressure_faces=1, free_rows=1),
    }
    (directory / "settings.json").write_text(json.dumps(settings), encoding="utf-8")


class FourVectorGate(unittest.TestCase):
    @unittest.skipUnless(np.finfo(np.longdouble).nmant > 52, "requires extended precision")
    def test_extended_wall_still_rejects_wrong_action(self):
        import verify
        with TemporaryDirectory() as folder:
            directory = Path(folder)
            make_case(directory)
            settings = json.loads((directory / "settings.json").read_text())
            data, counts = verify.bundle(directory / "input.npz", 1, settings["expected_counts"])
            for dut, expected in ((.1, True), (4.1, False)):
                vectors = tuple(np.array([x]) for x in (0., .1, 1/11, dut))
                result = verify.check_equations(
                    data, counts, vectors, verify.weak.Physics(**settings["physics"]),
                    verify.Protocol(**settings["protocol"]), 4, False, extended_wall=True)
                self.assertEqual(result["passed"], expected)

    def test_wrong_operator_action_fails_even_when_the_equation_passes(self):
        verifier = Path(__file__).resolve().with_name("verify.py")
        with TemporaryDirectory() as name:
            directory = Path(name)
            make_case(directory)
            # Only the opposite wall vertex can move tangentially. At F=I,
            # R=rho*V/10=0.1 and J=rho*V/10+mu*V=1.1 for that row.
            for dut, expected in ((.1, 0), (4.1, 1)):
                with self.subTest(dut=dut):
                    capture = b"".join(struct.pack(">iid", 1211214, 1, value)
                                       for value in (0., .1, 1/11, dut))
                    (directory / "four.petsc").write_bytes(capture)
                    process = subprocess.run([
                        sys.executable, str(verifier), "--bundle", "input.npz", "--capture", "four.petsc",
                        "--settings", "settings.json", "--output", "result.json", "--assemble",
                    ], cwd=directory, capture_output=True, text=True, check=False)
                    self.assertEqual(process.returncode, expected, process.stderr)
                    result = json.loads((directory / "result.json").read_text(encoding="utf-8"))
                    self.assertTrue(result["independent_passed"])
                    self.assertTrue(result["independent_csr"]["passed"])
                    self.assertEqual(result["dut_cross_check"]["agrees"], expected == 0)
                    self.assertEqual(result["dut_cross_check"]["worst"]["row"], 0)
                    self.assertEqual(result["passed"], expected == 0)


if __name__ == "__main__":
    unittest.main()
