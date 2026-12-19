import itertools
import unittest

import numpy as np

from section_pressure import section_weights


class SectionPressureTest(unittest.TestCase):
    def test_affine_pressure_and_shared_horizontal_face(self):
        points = list(itertools.product(range(2), range(2), range(3)))
        tets = []
        for level in (0, 1):
            for axes in itertools.permutations(range(3)):
                vertex = [0, 0, level]
                cell = [points.index(tuple(vertex))]
                for axis in axes:
                    vertex[axis] += 1
                    cell.append(points.index(tuple(vertex)))
                tets.append(cell)
        xyz = np.array(points, dtype=float)
        cells = np.array(tets)
        pressure = 3 + 2 * xyz[:, 0] - xyz[:, 1] + 4 * xyz[:, 2]
        for height in (0.23, 1.0, 1.61):
            for ordering in (cells, cells[::-1, ::-1]):
                with self.subTest(height=height):
                    weights = section_weights(xyz, ordering, height)
                    self.assertAlmostEqual(weights.sum(), 1.0, places=14)
                    self.assertAlmostEqual(weights @ pressure, 3.5 + 4 * height, places=13)
        with self.assertRaises(ValueError):
            section_weights(xyz, cells, 3)


if __name__ == "__main__":
    unittest.main()
