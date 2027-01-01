"""Offline map regression tests. No FSI solver runs."""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from fsi_1d.biased_cycle import MM, solve_fixed_point
from fsi_1d.periodic import coupling


class TestBiasedMap(unittest.TestCase):
    def test_coupled_affine_limit_is_old_method(self):
        j = np.array([[.55, .25], [.10, .3]])
        x = np.array([12000., 13500.])
        r = np.array([60., -45.])
        f = lambda y: j @ y + np.array([10., -155.])
        a = solve_fixed_point(f, x, x+r, tol_pa=1.e-8, maximum=160)
        expected, _ = coupling(j, r, .8, MM)
        np.testing.assert_allclose(a["suggested_end_shift_Pa"], expected, atol=1.e-7)
        np.testing.assert_allclose(f(x)+a["bias_Pa"], x+r)
        self.assertLess(np.max(abs(f(a["fixed_Pa"])+a["bias_Pa"]-a["fixed_Pa"])), 1.e-8)

    def test_zero_drift_cancels_reference_mismatch(self):
        x = np.array([10000., 11000.])
        a = solve_fixed_point(lambda v: v*.3, x, x)
        np.testing.assert_array_equal(a["suggested_end_shift_Pa"], np.zeros(2))
        self.assertEqual(len(a["iterations"]), 1)

    def test_nonlinear_common_cap(self):
        f = lambda v: 100.*np.tanh(v/200.)
        x = np.zeros(2)
        a = solve_fixed_point(f, x, [95., -48.], tol_pa=1.e-6, limit_pa=3.)
        raw = a["fixed_Pa"] - [95., -48.]
        np.testing.assert_allclose(a["suggested_end_shift_Pa"], 3.*raw/max(abs(raw)))
        np.testing.assert_allclose(f(a["fixed_Pa"])+a["bias_Pa"], a["fixed_Pa"], atol=1.e-6)

    def test_noncontracting_rejected(self):
        with self.assertRaisesRegex(RuntimeError, "Unclosed"):
            solve_fixed_point(lambda v: v, [1000.], [1100.], maximum=4)

    def test_bad_output_rejected(self):
        for f in [lambda x: [np.nan], lambda x: [1., 2.]]:
            with self.assertRaises(ValueError):
                solve_fixed_point(f, [1.], [1.])
        with self.assertRaises(ValueError):
            solve_fixed_point(lambda x: x, [100.], [110.], limit_pa=0.)


if __name__ == "__main__":
    unittest.main()
