from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts/workflow"))
from fsi_spectral import interpolation, vectors


class FrozenInputs(unittest.TestCase):
    def test_vector(self):
        header = np.array([1211214, 357], dtype=">i4").tobytes()
        values = np.arange(357, dtype=">f8").tobytes()
        np.testing.assert_array_equal(vectors(header+values, 1)[:, 0], np.arange(357))
        for bad in (values, header+values[:-1], header+values+header+values,
                    header+np.full(357, np.nan, dtype=">f8").tobytes()):
            with self.assertRaises(ValueError):
                vectors(bad, 1)

    def test_invalid_operators(self):
        matrix = np.eye(357)
        with self.assertRaisesRegex(ValueError, "Disconnected"):
            interpolation(matrix, np.arange(357))
        matrix[1, 0] = 1.
        with self.assertRaisesRegex(ValueError, "nonsymmetric"):
            interpolation(matrix, np.arange(357))
