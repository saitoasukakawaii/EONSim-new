"""Regression tests for phase responses, normalized POD and blind increments."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from fsi_1d.phase_response import unpack
from fsi_1d.pod_basis import (snapshot_pod, projection_energy, features,
                              coefficient_delta, ridge_slopes, dominant)
from fsi_1d.score_pod_cycle import error_row


class TestSnapshotPOD(unittest.TestCase):
    def test_rank_one_centering_and_reconstruction(self):
        w = np.array([.2, .8])
        y = np.arange(48.).reshape(8, 2, 3)
        (phi,), a, scale, energy = snapshot_pod([y], [w], 1)
        np.testing.assert_allclose(a@phi.reshape(1, -1), (y-y.mean(0)).reshape(8, -1))
        self.assertAlmostEqual(energy[0], 1.)
        self.assertEqual(dominant([phi], [w], scale, [np.array([0, 1])])[0], 1)
        with self.assertRaises(ValueError):
            snapshot_pod([y], [w], 2)

    def test_shared_wall_normalization(self):
        rng = np.random.default_rng(11)
        w = np.array([.1, .2, .7])
        y, v = rng.normal(size=(2, 8, 3, 3))
        _, a, _, frac = snapshot_pod([y, v], [w, w], 2)
        _, b, _, scaled = snapshot_pod([y*1e-6, v*1e6], [w, w], 2)
        np.testing.assert_allclose(frac, scaled, atol=1e-13)
        np.testing.assert_allclose(a@a.T, b@b.T, atol=1e-13)

    def test_best_projection_is_independent_of_basis_scale(self):
        m = np.array([[[1., 0, 0]], [[2., 0, 0]]])
        a, total, _ = projection_energy(m, np.ones(1), np.array([[3., 4., 0]]))
        self.assertAlmostEqual(a/total, .36)

    def test_same_input_zero_correction(self):
        x = np.arange(16.).reshape(8, 1, 2)
        a = np.arange(8.)[:, None]
        slope = ridge_slopes(x, a)
        np.testing.assert_array_equal(coefficient_delta(x, x, slope), np.zeros_like(a))
        np.testing.assert_allclose(slope, ridge_slopes(x, a+30))
        with self.assertRaises(ValueError):
            ridge_slopes(x, a, 0)

    def test_phase_end_difference(self):
        pairs = np.array([[[[2., 2., 7.]], [[4., 12., 8.]]]])
        z = unpack(pairs, .25)
        np.testing.assert_array_equal(z[0, 0], [4, 12, 8, 8, 8])
        f = features(z, np.array([0]), [0], True)
        np.testing.assert_array_equal(f[0, 0], [3, 8])

    def test_increment_can_increase_error(self):
        r = error_row({}, "u", np.array([16, 4, 9, 1, 25]), 1)
        self.assertAlmostEqual(r["gain_vs_A_pct"], 25)
        self.assertAlmostEqual(r["gain_vs_B_pct"], -50)


if __name__ == "__main__":
    unittest.main()
