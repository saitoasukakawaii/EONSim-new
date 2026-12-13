from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts/workflow"))
from fsi_stage_geometry import cell_rates


class StageGeometry(unittest.TestCase):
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
