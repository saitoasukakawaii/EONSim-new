"""Exact polynomial integrals qualify the independent affine-reaction oracle."""
from fractions import Fraction as F
import math
import unittest

from verify_scalar_affine_reaction import affine, reaction_matrix


def add(*polynomials):
    result = {}
    for polynomial in polynomials:
        for power, value in polynomial.items():
            result[power] = result.get(power, F(0))+value
    return {power: value for power, value in result.items() if value}


def scale(polynomial, coefficient):
    return {power: F(coefficient)*value for power, value in polynomial.items()}


def multiply(left, right):
    result = {}
    for (i, j), a in left.items():
        for (k, l), b in right.items():
            power = (i+k, j+l); result[power] = result.get(power, F(0))+a*b
    return result


def integral(polynomial, triangle):
    return sum((value*(F(math.factorial(i)*math.factorial(j), math.factorial(i+j+2))
                       if triangle else F(1, (i+1)*(j+1)))
                for (i, j), value in polynomial.items()), F(0))


ONE = {(0, 0): F(1)}
R = {(1, 0): F(1)}
S = {(0, 1): F(1)}
L = add(ONE, scale(R, -1), scale(S, -1))


def fixture(kind):
    if kind == 9:
        # Bilinear physical map: x=2+2r+rs, y=1+s+rs.
        # Its nonconstant Jacobian is detJ=2+2r+s.
        points = [(2, 1, 0), (4, 1, 0), (5, 3, 0), (2, 2, 0)]
        one_r, one_s = add(ONE, scale(R, -1)), add(ONE, scale(S, -1))
        shapes = [multiply(one_r, one_s), multiply(R, one_s), multiply(R, S), multiply(one_r, S)]
        jacobian = add(scale(ONE, 2), scale(R, 2), S)
        law = add(scale(R, 2), scale(S, F(1, 2)), scale(multiply(R, S), F(3, 2)))
        x = add(scale(ONE, 2), scale(R, 2), multiply(R, S))
        y = add(ONE, S, multiply(R, S))
    else:
        points = [(2, 1, 0), (3, 1, 0), (2, 2, 0)]
        shapes = [L, R, S]
        if kind == 22:
            points += [(F(5, 2), 1, 0), (F(5, 2), F(3, 2), 0), (2, F(3, 2), 0)]
            shapes = [multiply(p, add(scale(p, 2), scale(ONE, -1))) for p in (L, R, S)]
            shapes += [scale(multiply(L, R), 4), scale(multiply(R, S), 4), scale(multiply(S, L), 4)]
        jacobian = ONE; law = add(R, scale(S, F(1, 2)))
        x, y = add(scale(ONE, 2), R), add(ONE, S)
    points = [tuple(float(v) for v in point) for point in points]
    keys = [(index+2**53+1,) for index in range(len(points))]
    dataset = dict(fields={key: (0.,) for key in keys}, points=dict(zip(keys, points)),
                   cells=[dict(kind=kind, points=points)])
    problem = dict(offset=(2., 1.), cfg=dict(scalar2d=dict(reaction=affine(-2.5, 1., .5))))
    return problem, dataset, shapes, jacobian, law, x, y


class AffineReactionReferenceTests(unittest.TestCase):
    def check_exact_matrix_and_sink(self, kind):
        problem, dataset, shapes, jacobian, law, x, y = fixture(kind)
        matrix, _, metadata = reaction_matrix(problem, dataset)
        weighted = multiply(law, jacobian)
        exact = [[integral(multiply(weighted, multiply(a, b)), kind != 9)
                  for b in shapes] for a in shapes]
        self.assertEqual(metadata['corner_min'], 0.)
        self.assertEqual(metadata['minimum_intercept'], -2.5)
        for numerical, analytical in zip(matrix, exact):
            for actual, expected in zip(numerical, analytical):
                self.assertAlmostEqual(actual, float(expected), delta=2e-14)
        total = integral(weighted, kind != 9)
        self.assertAlmostEqual(metadata['integral'], float(total), delta=2e-14)
        self.assertAlmostEqual(sum(map(sum, matrix)), float(total), delta=2e-14)
        # u=x+2y is represented by all three spaces, including distorted Q1.
        values = [point[0]+2*point[1] for point in dataset['cells'][0]['points']]
        sink = sum(sum(a*u for a, u in zip(row, values)) for row in matrix)
        exact_sink = integral(multiply(weighted, add(x, scale(y, 2))), kind != 9)
        self.assertAlmostEqual(sink, float(exact_sink), delta=2e-13)
        center, _, _ = reaction_matrix(problem, dataset, 'center')
        self.assertGreater(max(abs(a-b) for ar, br in zip(matrix, center) for a, b in zip(ar, br)), 1e-4)

    def test_translated_p1_zero_corner_exact_reaction(self):
        self.check_exact_matrix_and_sink(5)

    def test_translated_p2_zero_corner_exact_reaction(self):
        self.check_exact_matrix_and_sink(22)

    def test_distorted_q1_physical_xy_exact_reaction(self):
        self.check_exact_matrix_and_sink(9)


if __name__ == '__main__':
    unittest.main()
