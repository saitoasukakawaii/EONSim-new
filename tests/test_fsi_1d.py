"""Kinematic tests only. No time step, PETSc session or patient input."""

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from fsi_1d.audit import check_mesh
from fsi_1d.cuts import integrate
from fsi_1d.mapping import flux
from fsi_1d.mesh import Mesh, determinants, pair
from fsi_1d.projection import metrics, operators, project, reduce_cell_divergence


class TransferTests(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
        self.t = np.array([[0, 1, 2, 3]], dtype=np.int32)
        self.f = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]], dtype=np.int32)

    def test_trace_constant_linear_and_orientation(self):
        u = self.x.copy()
        # Integral of x on x=.25 is .25 * .75^2 / 2.
        for sign in (1, -1):
            args = (self.x, self.t, u, [0.25, 0, 0], [sign, 0, 0])
            goal = sign * 0.25 * 0.75**2 / 2
            self.assertAlmostEqual(integrate(*args)["flow_ml_s"] / 1.0e6, goal)
            self.assertAlmostEqual(np.sum(integrate(*args, weights=True) * u), goal)
        self.assertAlmostEqual(flux(self.x, self.f, u), 0.5)

    def test_separate_lumens(self):
        x = np.vstack([self.x, self.x + [0.0, 3.0, 0.0]])
        t = np.vstack([self.t, self.t + 4])
        u = np.ones_like(x)
        u[4:] *= -2.0
        q = integrate(x, t, u, [0.2, 3.1, 0.1], [1, 0, 0])
        self.assertAlmostEqual(q["flow_ml_s"] / 1.0e6, -0.64)

    def test_weak_loop_integral(self):
        # Two equivalent cuts with no nodes between them define the same
        # discrete step. Linear interpolation also gives a signed plane flux.
        u = np.zeros_like(self.x)
        u[:, 0] = 2.0
        for r in (0.1, 0.8):
            row = integrate(self.x, self.t, u, [r, 0.0, 0.0], [1.0, 0.0, 0.0], weak=True)
            self.assertAlmostEqual(np.sum(row * u), 1.0 / 3.0)
            rev = integrate(self.x, self.t, u, [r, 0.0, 0.0], [-1.0, 0.0, 0.0], weak=True)
            np.testing.assert_allclose(rev, -row)

    def test_mesh_roundtrip_rejects_relabel(self):
        m = Mesh(self.x, self.t, {7: self.f}, None)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "fluid.msh"
            m.write(path, 1)
            np.testing.assert_array_equal(check_mesh(path, m, 1), self.x)
            with self.assertRaisesRegex(ValueError, "connectivity or tag"):
                check_mesh(path, m, 2)

    def test_stationary_div_free_projection(self):
        x = np.vstack([self.x, self.x.mean(0)])
        t = np.column_stack([np.full(4, 4, dtype=np.int32), self.f])
        self.assertTrue((determinants(x, t) > 0).all())
        b, m, _, g, v = operators(x, t)
        fixed = np.arange(5) < 4
        u = np.zeros_like(x)
        u[-1] = [0.3, -0.1, 0.2]
        corrected, _ = project(b, m, fixed, u)
        self.assertTrue(np.array_equal(corrected[fixed], u[fixed]))
        self.assertLess(metrics(t, g, v, corrected)[0]["div_rms_per_s"], 1.0e-10)
        with self.assertRaisesRegex(ValueError, "Incompatible net"):
            project(b, m, fixed, x)

    def test_interface_reject_and_inlet_guard(self):
        left = Mesh(self.x, self.t, {1: self.f[:1]}, None)
        right = Mesh(self.x, self.t, {2: self.f[:1, ::-1]}, None)
        pair(left, right, 1, 2)
        with self.assertRaisesRegex(ValueError, "oppose"):
            pair(left, Mesh(self.x, self.t, {2: self.f[:1]}, None), 1, 2)
        with self.assertRaisesRegex(ValueError, "not planar"):
            Mesh(self.x, self.t, {1: self.f[:2]}, None).flatten_inlet(1, 1.0e-8)

    def test_cell_smoothing_keeps_fixed_trace(self):
        x = np.vstack([self.x, self.x.mean(0)])
        t = np.column_stack([np.full(4, 4, dtype=np.int32), self.f])
        _, _, _, g, v = operators(x, t)
        fixed = np.arange(5) < 4
        u = np.ones_like(x)
        u[-1] = [-1.0, 1.0, 2.0]
        smoothed = reduce_cell_divergence(t, g, v, fixed, u, 12)
        np.testing.assert_array_equal(smoothed[fixed], u[fixed])
        before = metrics(t, g, v, u)[0]["div_rms_per_s"]
        self.assertLess(metrics(t, g, v, smoothed)[0]["div_rms_per_s"], before)


if __name__ == "__main__":
    unittest.main()
