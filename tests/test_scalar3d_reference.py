"""Analytic moments and energies qualify the independent 3D FE reference."""
import math
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest

from verify_scalar3d import generator, quadrature, reference_system, Runner


class Scalar3DReference(unittest.TestCase):
    def assert_close(self, actual, expected, tolerance=2e-11):
        self.assertTrue(math.isfinite(actual))
        self.assertLessEqual(abs(actual-expected), tolerance*max(1., abs(expected)))

    def check_partition(self, kind):
        xyz, cells, _ = generator.box(kind, 2)
        volume = 0.
        for cell in cells:
            nodes = cell[2]
            for x, shape, gradient, weight in quadrature(xyz, cell):
                volume += weight
                self.assert_close(sum(shape), 1.)
                for d in range(3):
                    self.assert_close(sum(g[d] for g in gradient), 0.)
                    self.assert_close(sum(n*xyz[a][d] for n, a in zip(shape, nodes)), x[d])
                    for e in range(3):
                        self.assert_close(sum(g[e]*xyz[a][d] for g, a in zip(gradient, nodes)), float(d == e))
        self.assert_close(volume, 2.)

    def test_hex_partition_and_linear_gradients(self):
        self.check_partition("hex")

    def test_prism_partition_and_linear_gradients(self):
        self.check_partition("mixed")

    def check_energy(self, kind):
        xyz, cells, faces = generator.box(kind, 2)
        alpha, kappa = 1.5, 1.7
        matrix, rhs = reference_system(xyz, cells, faces, alpha, kappa, [0.]*10)
        self.assertEqual(rhs, [0.]*len(rhs))
        ones_energy = sum(map(sum, matrix))
        self.assert_close(ones_energy, alpha*10.)
        x_energy = sum(x[0]*value*y[0] for x, row in zip(xyz, matrix) for value, y in zip(row, xyz))
        self.assert_close(x_energy, 2*kappa+alpha*44/3)
        self.assertLess(max(abs(matrix[i][j]-matrix[j][i]) for i in range(len(xyz)) for j in range(len(xyz))), 1e-13)

    def test_hex_analytic_surface_mass_and_linear_energy(self):
        self.check_energy("hex")

    def test_mixed_analytic_surface_mass_and_linear_energy(self):
        self.check_energy("mixed")

    def test_polynomial_source_integral(self):
        source = [1., 2., 3., 4., 5., 6., 7., 8., 9., 10.]
        powers = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0),
                  (1, 1, 0), (1, 0, 1), (0, 2, 0), (0, 1, 1), (0, 0, 2))
        exact = sum(a*2**(i+1)/((i+1)*(j+1)*(k+1)) for a, (i, j, k) in zip(source, powers))
        for kind in ("hex", "mixed"):
            xyz, cells, faces = generator.box(kind, 1)
            _, rhs = reference_system(xyz, cells, faces, 0., 1., source)
            self.assert_close(sum(rhs), exact)

    def test_prism_is_not_a_split_hex_output_fixture(self):
        _, cells, faces = generator.box("mixed", 2)
        self.assertEqual(sum(c[0] == 5 for c in cells), 8)
        self.assertEqual(sum(c[0] == 6 for c in cells), 16)
        self.assertTrue(any(f[0] == 2 for f in faces))
        self.assertTrue(any(f[0] == 3 for f in faces))

    def test_fresh_work_guard_preserves_prior_evidence(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            marker = work/"evidence.json"
            marker.write_text("prior evidence")
            with self.assertRaisesRegex(AssertionError, "fresh"):
                Runner(SimpleNamespace(work=work))
            self.assertEqual(marker.read_text(), "prior evidence")


if __name__ == "__main__":
    unittest.main()
