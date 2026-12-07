"""Exact rational edge matrices/loads qualify the independent Robin oracle."""
from fractions import Fraction as F
import unittest

from verify_scalar_affine_robin import (edge_operator, natural_value, transient_scalar)


def add(*polynomials):
    result = [F(0)]*max(map(len, polynomials))
    for polynomial in polynomials:
        for i, value in enumerate(polynomial):
            result[i] += value
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return result


def scale(polynomial, value):
    return [value*a for a in polynomial]


def multiply(left, right):
    result = [F(0)]*(len(left)+len(right)-1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] += a*b
    while len(result) > 1 and result[-1] == 0:
        result.pop()
    return result


def integral(polynomial):
    return sum((value/F(i+1) for i, value in enumerate(polynomial)), F(0))


def from_six(values, x, y):
    return add(*(scale(term, F(str(value))) for value, term in zip(values,
        ([F(1)], x, y, multiply(x, x), multiply(x, y), multiply(y, y)))))


def shapes(degree):
    return [[F(1), F(-1)], [F(0), F(1)]] if degree == 1 else [
        [F(1), F(-3), F(2)], [F(0), F(-1), F(2)], [F(0), F(4), F(-4)]]


class AffineRobinReferenceTests(unittest.TestCase):
    def check_edge(self, degree):
        endpoints = ((2., 1., 0.), (5., 5., 0.)); length = F(5)
        law = dict(constant=-1., gradient=[.5, .75])
        load = lambda x, y: 2+3*x-y+x*x+.5*x*y+2*y*y
        matrix, rhs = edge_operator(endpoints, degree, law, load)
        # Independent physical substitution x=2+3t, y=1+4t on a 3-4-5 edge.
        coefficient = [F(3, 4), F(9, 2)]
        forcing = [F(14), F(77, 2), F(47)]
        basis = shapes(degree)
        for i, ni in enumerate(basis):
            self.assertAlmostEqual(rhs[i], float(length*integral(multiply(forcing, ni))), delta=3e-13)
            for j, nj in enumerate(basis):
                exact = length*integral(multiply(coefficient, multiply(ni, nj)))
                self.assertAlmostEqual(matrix[i][j], float(exact), delta=5e-14)
        reverse_matrix, reverse_rhs = edge_operator(tuple(reversed(endpoints)), degree, law, load)
        order = [1, 0] if degree == 1 else [1, 0, 2]
        for i, row in enumerate(order):
            self.assertAlmostEqual(reverse_rhs[i], rhs[row], delta=3e-13)
            for j, col in enumerate(order):
                self.assertAlmostEqual(reverse_matrix[i][j], matrix[row][col], delta=5e-14)
        center, _ = edge_operator(endpoints, degree, law, model='center')
        self.assertGreater(max(abs(a-b) for ar, br in zip(matrix, center) for a, b in zip(ar, br)), .1)

    def test_p1_edge_matrix_load_and_reversal(self):
        self.check_edge(1)

    def test_p2_edge_matrix_load_and_reversal(self):
        self.check_edge(2)

    def test_affine_explicit_source_and_robin_data(self):
        scalar = transient_scalar(1); p = scalar['initial']['polynomial']
        self.assertEqual([F(str(a)) for a in scalar['source']['polynomial']],
                         [F(-3, 2)*F(str(a)) for a in p])
        boundaries = {bc['region']: bc for bc in scalar['boundaries']}
        for side, x, y in [('right', [F(1)], [F(0), F(1)]),
                           ('top', [F(0), F(1)], [F(1)])]:
            boundary = boundaries[side]; law = boundary['coefficient']
            alpha = add([F(str(law['constant']))], scale(x, F(str(law['gradient'][0]))),
                        scale(y, F(str(law['gradient'][1]))))
            exact = add([F(5)], multiply(alpha, from_six(p, x, y)))
            explicit = from_six(boundary['value']['polynomial'], x, y)
            self.assertEqual(exact, explicit)

    def test_quadratic_mms_robin_load(self):
        scalar = transient_scalar(2, manufactured=True, kind='quadratic')
        boundary = next(bc for bc in scalar['boundaries'] if bc['region'] == 'right')
        endpoints = ((1., 0., 0.), (1., 1., 0.))
        _, rhs = edge_operator(endpoints, 2, 0.,
            lambda x, y: natural_value(scalar, boundary, (1., 0.), x, y, 0.))
        # At x=1, exact u=3+2t+2t^2, n.K.grad(u)=11+4t.
        forcing = add([F(11), F(4)], multiply([F(5, 2), F(5, 4)], [F(3), F(2), F(2)]))
        for actual, shape in zip(rhs, shapes(2)):
            self.assertAlmostEqual(actual, float(integral(multiply(forcing, shape))), delta=5e-14)


if __name__ == '__main__':
    unittest.main()
