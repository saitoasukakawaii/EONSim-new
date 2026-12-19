"""Test the independent equation and the four-vector CLI gate."""

import json
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import verify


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

    def test_cofactor_mode_requires_extended_precision_and_is_exclusive(self):
        with self.assertRaisesRegex(ValueError, "Choose one"):
            verify.make_batches({}, None, None, 1, extended_wall=True, cofactor_wall=True)
        with TemporaryDirectory() as folder:
            directory = Path(folder)
            make_case(directory)
            settings = json.loads((directory / "settings.json").read_text())
            data, _ = verify.bundle(directory / "input.npz", 1, settings["expected_counts"])
            p = verify.weak.Physics(**settings["physics"])
            args = (data, np.zeros(1), p, 4)
            if np.finfo(np.longdouble).nmant <= 52:
                with self.assertRaisesRegex(ValueError, "extended precision unavailable"):
                    verify.make_batches(*args, cofactor_wall=True)
                return
            reference = verify.make_batches(*args)
            batches = verify.make_batches(*args, cofactor_wall=True)
            for baseline, current in zip(reference, batches):
                np.testing.assert_array_equal(baseline.local, current.local)
                if current.kind != "solid_tets":
                    np.testing.assert_array_equal(baseline.apply(baseline.local), current.apply(current.local))
                    continue
                for value in current.args:
                    self.assertEqual(value.dtype, np.longdouble)
                self.assertEqual(current.apply(current.local).dtype, np.longdouble)

    @unittest.skipUnless(np.finfo(np.longdouble).nmant > 52, "requires extended precision")
    def test_cofactor_m94_translation_and_complex_step(self):
        # A nonsymmetric affine deformation tests both the determinant and
        # inverse transpose. The translated increment 2^-48 is lost in FP64.
        p = verify.weak.Physics(1, 1, 1, 1, 1, 1, 3, 1, 6, 12, .3, 1, 0, 2, .4)
        xyz = np.vstack((np.zeros(3), np.eye(3)))[None, ...]
        det, grad = verify.weak.tetrahedron(xyz)
        volume = verify.weak.volume(det)
        old = np.zeros_like(xyz)
        direction = np.arange(12).reshape(xyz.shape) / 16
        affine = np.array([[.125, 0., .25], [.25, .125, -.0625], [0., .5, .25]])
        for displacement in (xyz @ affine, xyz * 2.**-48):
            shifted = displacement.astype(np.longdouble) + 4096
            for v in (old, 1j*1e-28*direction):
                expected = verify.weak.solid(v, p, volume, grad, old, displacement, 1.)
                actual = verify.weak.solid(v, p, volume, grad, old, shifted, 1., cofactor=True)
                np.testing.assert_allclose(actual.real, expected.real, rtol=2e-14, atol=1e-29)
                np.testing.assert_allclose(actual.imag / 1e-28, expected.imag / 1e-28, rtol=2e-14, atol=1e-15)
        with self.assertRaisesRegex(ValueError, "Nonpositive solid"):
            verify.weak.solid(old, p, volume, grad, old, -2*xyz, 1., cofactor=True)

    def test_wrong_operator_action_fails_even_when_the_equation_passes(self):
        verifier = Path(__file__).resolve().with_name("verify.py")
        with TemporaryDirectory() as name:
            directory = Path(name)
            make_case(directory)
            # Only the opposite wall vertex can move tangentially. At F=I,
            # R=rho*V/10=0.1 and J=rho*V/10+mu*V=1.1 for that row.
            modes = ([], ["--cofactor-wall"]) if np.finfo(np.longdouble).nmant > 52 else ([],)
            for flags in modes:
                for dut, expected in ((.1, 0), (4.1, 1)):
                    capture = b"".join(struct.pack(">iid", 1211214, 1, value)
                                       for value in (0., .1, 1/11, dut))
                    (directory / "four.petsc").write_bytes(capture)
                    process = subprocess.run([
                        sys.executable, str(verifier), "--bundle", "input.npz", "--capture", "four.petsc",
                        "--settings", "settings.json", "--output", "result.json", "--assemble", *flags,
                    ], cwd=directory, capture_output=True, text=True, check=False)
                    self.assertEqual(process.returncode, expected, process.stderr)
                    result = json.loads((directory / "result.json").read_text(encoding="utf-8"))
                    if flags:
                        self.assertEqual(result["wall_arithmetic"], "cofactor_longdouble")
                    else:
                        self.assertNotIn("wall_arithmetic", result)
                    self.assertTrue(result["independent_passed"])
                    self.assertTrue(result["independent_csr"]["passed"])
                    self.assertEqual(result["dut_cross_check"]["agrees"], expected == 0)
                    self.assertEqual(result["dut_cross_check"]["worst"]["row"], 0)
                    self.assertEqual(result["passed"], expected == 0)


if __name__ == "__main__":
    unittest.main()
