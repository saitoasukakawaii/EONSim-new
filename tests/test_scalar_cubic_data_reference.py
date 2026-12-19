"""Exact rational checks of the independent cubic-data numerical oracle."""
from fractions import Fraction as F
import math
import unittest

from verify_scalar_capacity import quadrature
from verify_scalar_affine_robin import edge_operator
from verify_scalar_cubic_data import (POWERS, QUADRATIC, TRANSIENT_SOURCE, RIGHT_LOAD,
                                      function, quadratic_scalar)


def add(*polynomials):
    result = {}
    for polynomial in polynomials:
        for power, value in polynomial.items():
            result[power] = result.get(power, F(0))+value
    return result


def multiply(left, right):
    result = {}
    for (i, j), a in left.items():
        for (k, l), b in right.items():
            result[i+k, j+l] = result.get((i+k, j+l), F(0))+a*b
    return result


def derivative(polynomial, axis):
    result = {}
    for powers, value in polynomial.items():
        if powers[axis]:
            reduced = list(powers); reduced[axis] -= 1
            result[tuple(reduced)] = value*powers[axis]
    return result


class CubicReferenceTest(unittest.TestCase):
    def test_exact_forcing_and_robin_products(self):
        p = dict(zip(POWERS[:6], map(F, QUADRATIC)))
        kxx = {(0, 0): F(3), (1, 0): F(1, 2), (0, 1): F(1, 4)}
        kxy = {(0, 0): F(1), (1, 0): F(1, 8), (0, 1): F(-1, 8)}
        kyy = {(0, 0): F(2), (1, 0): F(1, 4), (0, 1): F(3, 4)}
        dx, dy = derivative(p, 0), derivative(p, 1)
        fx, fy = add(multiply(kxx, dx), multiply(kxy, dy)), add(multiply(kxy, dx), multiply(kyy, dy))
        div = add(derivative(fx, 0), derivative(fy, 1))
        capacity = {(0, 0): F(2), (1, 0): F(1, 4), (0, 1): F(1, 2)}
        reaction = {(0, 0): F(1, 2), (1, 0): F(3, 4), (0, 1): F(1, 4)}
        alpha = {(0, 0): F(2), (1, 0): F(1, 2), (0, 1): F(5, 4)}
        source = add({k: -v for k, v in multiply(capacity, p).items()}, multiply(reaction, p),
                     {k: -v for k, v in div.items()})
        robin = add(fx, multiply(alpha, p))
        self.assertEqual([source.get(k, 0) for k in POWERS], list(map(F, TRANSIENT_SOURCE)))
        self.assertEqual([robin.get(k, 0) for k in POWERS], list(map(F, RIGHT_LOAD)))
        for transient in (False, True):
            scalar = quadratic_scalar(transient=transient)
            steady_source = add(source, multiply(capacity, p)) if not transient else source
            self.assertEqual(list(map(F, scalar['source']['polynomial'])), [steady_source.get(k, 0) for k in POWERS])
            top = scalar['boundaries'][-1]['value']['polynomial']
            self.assertEqual(list(map(F, top)), [fy.get(k, 0) for k in POWERS[:6]])

    def test_each_cubic_monomial_volume_load(self):
        cell = dict(kind=22, points=[(0., 0., 0.), (1., 0., 0.), (0., 1., 0.),
                                     (.5, 0., 0.), (.5, .5, 0.), (0., .5, 0.)])
        # Summing the six load entries uses partition of unity. The independent
        # closed integral on the unit simplex is i!j!/(i+j+2)!.
        for i, j in POWERS[6:]:
            actual = sum(weight*sum(shape)*x**i*y**j for x, y, shape, _, weight in quadrature(cell))
            exact = F(math.factorial(i)*math.factorial(j), math.factorial(i+j+2))
            self.assertAlmostEqual(actual, float(exact), delta=3e-15)

    def test_cubic_edge_load_has_p2_moments(self):
        # y=t on x=0. For t^3, the three quadratic trace moments are
        # -1/60, 2/15, 2/15 in endpoint/endpoint/midpoint order.
        _, values = edge_operator(((0., 0.), (0., 1.)), 2, 0., lambda x, y: y**3)
        for actual, exact in zip(values, (F(-1, 60), F(2, 15), F(2, 15))):
            self.assertAlmostEqual(actual, float(exact), delta=3e-15)

    def test_physical_coordinates_and_time_factor(self):
        coefficients = [F(0)]*6+[F(1), F(2), F(3), F(4)]
        x, y = F(3, 2), F(-2, 3)
        expected = x**3+2*x*x*y+3*x*y*y+4*y**3
        actual = function(dict(polynomial=list(map(float, coefficients)), rate=-.7), float(x), float(y), .2)
        self.assertAlmostEqual(actual, float(expected)*math.exp(-.14), delta=3e-15)


if __name__ == '__main__':
    unittest.main()
