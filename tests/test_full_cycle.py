"""Synthetic checks for the offline full-state FSI map."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from fsi_1d.full_cycle import defect_iteration, interp_grid
from fsi_1d.fsi_sections import measure, section
from fsi_1d.lift_cycle import radial, rms, weights


class FullStateTests(unittest.TestCase):
    def test_affine_defect_and_terminal_shift(self):
        j = np.array([[.5, .1, .05], [.05, .4, .12], [0., .07, .21]])
        r = np.array([.01, -.2, .09])
        d, update, extra, trace = defect_iteration(lambda v: (j@v, v[:1]), r, r*0+1e-12)
        exact = np.linalg.solve(np.eye(3)-j, r)
        np.testing.assert_allclose(d, exact, atol=3e-12)
        np.testing.assert_allclose(update, exact-r, atol=3e-12)
        np.testing.assert_allclose(extra, d[:1])
        self.assertLess(np.max(abs(trace[-1])), 1e-12)

    def test_zero_defect_and_unstable_response(self):
        r = np.zeros(3)
        f = lambda v: (v, v)
        _, shift, _, history = defect_iteration(f, r, r+1e-8)
        np.testing.assert_array_equal(shift, r)
        self.assertEqual(len(history), 1)
        with self.assertRaises(RuntimeError):
            defect_iteration(f, r+1, r+1e-8, 3)
        with self.assertRaises(ValueError):
            defect_iteration(lambda v: (v*np.nan, v), r, r+1e-8)

    def test_disjoint_segments(self):
        g = np.array([[0, 0], [0, 1], [0, 2], [1, 0], [1, 1]], float)
        got = interp_grid(g, np.array([0, 2, 4]), np.array([[2], [4], [-7]]))
        np.testing.assert_array_equal(got[:, 0], [2, 3, 4, -7, -7])
        with self.assertRaises(ValueError):
            interp_grid(g, np.array([0]), np.ones((1, 1)))

    def test_moving_square_and_disconnected_lumen(self):
        # Six conforming tetrahedra around the body diagonal of a square prism.
        x = np.array([[i, j, k] for k in (-1., 1.) for j in (-1., 1.) for i in (-1., 1.)])
        t = np.array([[0, i, j, 7] for i, j in
                      [(1, 3), (3, 2), (2, 6), (6, 4), (4, 5), (5, 1)]])
        x, t = np.vstack([x, x+[5., 0., 0.]]), np.vstack([t, t+8])
        n = np.array([0., 0., 1.])
        cut = section(x, t, np.ones(len(x), bool), .1*n, n, 1.2)
        self.assertIsNotNone(cut)
        f = np.zeros((len(x), 7))
        f[:, :2] = x[:, :2]*.3
        f[:, 2] = -2
        f[:, 3] = 8+x[:, 0]
        f[:, 4:6] = x[:, :2]*.1
        np.testing.assert_allclose(measure(cut, n, x, f), [4.84, -9.68, 8, 2.64])
        self.assertAlmostEqual(rms(f[:, 2], weights(x, t)), 2.)

    def test_equivalent_radius_and_speed(self):
        r, v = radial(np.pi*4, np.pi*6)
        self.assertAlmostEqual(r, 2.)
        self.assertAlmostEqual(v, 1.5)


if __name__ == "__main__":
    unittest.main()
