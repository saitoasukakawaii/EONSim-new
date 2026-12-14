from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts/workflow"))
from fsi_stage_geometry import cell_rates


class StageGeometry(unittest.TestCase):
    def test_swept_balance(self):
        from fsi_stage_geometry import swept_balance
        x = np.array([[[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]]])
        x = np.concatenate((x, x[:, [0, 2, 1, 3]]))
        affine = np.array([[1., .25, 0.], [0., 2., .125], [0., 0., .75]])
        for y, expected in ((x, 0.), (x+3, 0.), (2*x, 7.), (x@affine, .5)):
            np.testing.assert_allclose(swept_balance(x, y), expected, rtol=0, atol=2e-14)
        # A midpoint-only rule misses the quadratic term for uniform dilation.
        np.testing.assert_allclose(cell_rates(1.5*x, x)[1], 6.75)
        total = np.zeros(2, dtype=np.longdouble)
        for a, b in zip((1., 1.25, 1., .75), (1.25, 1., .75, 1.)):
            change, flux = swept_balance(a*x, b*x)
            np.testing.assert_allclose(flux, b**3-a**3, rtol=0, atol=2e-14)
            total += flux
        np.testing.assert_allclose(total, 0., rtol=0, atol=2e-14)
        for bad in (0*x, x*[-2., -3., 1.], x[:, :3]):
            with self.assertRaises(ValueError):
                swept_balance(x, bad)

    def test_affine(self):
        x = np.array([[[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]]])
        for order in ([0, 1, 2, 3], [0, 2, 1, 3]):
            y = x[:, order]
            for w, expected in ((2*y+3, 6.), (np.ones_like(y), 0.),
                                (np.cross(y, [0., 0., 1.]), 0.)):
                rate, flux = cell_rates(y, w)
                np.testing.assert_allclose([rate, flux], expected, atol=1e-16)
        with self.assertRaises(ValueError):
            cell_rates(x*0, x)
        with self.assertRaises(ValueError):
            cell_rates(x, x+np.nan)


if __name__ == "__main__":
    unittest.main()
