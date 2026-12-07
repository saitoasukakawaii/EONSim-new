"""Exact rational stiffness and manufactured source qualify the new oracle."""
from fractions import Fraction as F
import math
import unittest

from verify_scalar_affine_diffusion import (TRANSLATED, UNIFORM, diffusion_at,
    divergence, element_stiffness, transient_scalar)


def add(*polynomials):
    result = {}
    for polynomial in polynomials:
        for power, value in polynomial.items():
            result[power] = result.get(power, F(0))+value
    return {power: value for power, value in result.items() if value}


def scale(polynomial, coefficient):
    return {power: F(coefficient)*value for power, value in polynomial.items() if coefficient*value}


def multiply(left, right):
    result = {}
    for (i, j), a in left.items():
        for (k, l), b in right.items():
            power = (i+k, j+l); result[power] = result.get(power, F(0))+a*b
    return {power: value for power, value in result.items() if value}


def derivative(polynomial, axis):
    result = {}
    for power, value in polynomial.items():
        if power[axis]:
            next_power = list(power); next_power[axis] -= 1
            result[tuple(next_power)] = value*power[axis]
    return result


def integral(polynomial, triangle):
    return sum((value*(F(math.factorial(i)*math.factorial(j), math.factorial(i+j+2))
                       if triangle else F(1, (i+1)*(j+1)))
                for (i, j), value in polynomial.items()), F(0))


def restrict(polynomial, axis, value):
    result = {}
    for power, coefficient in polynomial.items():
        next_power = list(power); next_power[axis] = 0
        result[tuple(next_power)] = result.get(tuple(next_power), F(0))+coefficient*F(value)**power[axis]
    return {power: coefficient for power, coefficient in result.items() if coefficient}


def from_six(coefficients):
    return {power: F(str(value)) for power, value in zip(((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)), coefficients) if value}


ONE = {(0, 0): F(1)}
R = {(1, 0): F(1)}
S = {(0, 1): F(1)}
L = add(ONE, scale(R, -1), scale(S, -1))


def physical_tensor_polynomial(law, x, y):
    return [[add(scale(ONE, F(str(law['constant'][i][j]))),
                 scale(x, F(str(law['gradient'][0][i][j]))),
                 scale(y, F(str(law['gradient'][1][i][j]))))
             for j in range(2)] for i in range(2)]


def fixture(kind):
    if kind == 9:
        points = [(2, 1, 0), (4, 1, 0), (4, 2, 0), (2, 2, 0)]
        one_r, one_s = add(ONE, scale(R, -1)), add(ONE, scale(S, -1))
        shapes = [multiply(one_r, one_s), multiply(R, one_s), multiply(R, S), multiply(one_r, S)]
        x, y = add(scale(ONE, 2), scale(R, 2)), add(ONE, S)
        determinant = F(2); gradient_scales = (F(1, 2), F(1))
    else:
        points = [(2, 1, 0), (3, 1, 0), (2, 2, 0)]; shapes = [L, R, S]
        if kind == 22:
            points += [(F(5, 2), 1, 0), (F(5, 2), F(3, 2), 0), (2, F(3, 2), 0)]
            shapes = [multiply(p, add(scale(p, 2), scale(ONE, -1))) for p in (L, R, S)]
            shapes += [scale(multiply(L, R), 4), scale(multiply(R, S), 4), scale(multiply(S, L), 4)]
        x, y = add(scale(ONE, 2), R), add(ONE, S)
        determinant = F(1); gradient_scales = (F(1), F(1))
    cell = dict(kind=kind, points=[tuple(float(v) for v in p) for p in points])
    gradients = [[scale(derivative(shape, axis), gradient_scales[axis]) for axis in range(2)] for shape in shapes]
    return cell, gradients, determinant, physical_tensor_polynomial(TRANSLATED, x, y)


class AffineDiffusionReferenceTests(unittest.TestCase):
    def check_exact_stiffness(self, kind):
        cell, gradients, determinant, k = fixture(kind)
        matrix = element_stiffness(cell, TRANSLATED)
        self.assertLess(diffusion_at(TRANSLATED, 0, 0)[0][0], 0)
        for p in cell['points']:
            actual = diffusion_at(TRANSLATED, *p[:2])
            self.assertGreater(actual[0][0], 0)
            self.assertGreater(actual[0][0]*actual[1][1]-actual[0][1]**2, 0)
        for i, row in enumerate(matrix):
            for j, actual in enumerate(row):
                polynomial = add(*(multiply(gradients[i][a], multiply(k[a][b], gradients[j][b]))
                                   for a in range(2) for b in range(2)))
                exact = determinant*integral(polynomial, kind != 9)
                self.assertAlmostEqual(actual, float(exact), delta=5e-14)
            self.assertAlmostEqual(sum(row), 0., delta=5e-14)
        if kind != 5:
            center = element_stiffness(cell, TRANSLATED, 'center')
            self.assertGreater(max(abs(a-b) for ar, br in zip(matrix, center) for a, b in zip(ar, br)), 1e-3)

    def test_translated_p1_stiffness(self):
        self.check_exact_stiffness(5)

    def test_translated_p2_stiffness(self):
        self.check_exact_stiffness(22)

    def test_translated_q1_stiffness(self):
        self.check_exact_stiffness(9)

    def test_explicit_mms_source_and_conormal_are_same_equation(self):
        scalar = transient_scalar(2)
        u = from_six(scalar['initial']['polynomial'])
        k = physical_tensor_polynomial(UNIFORM, R, S)
        gradient = [derivative(u, i) for i in range(2)]
        flux = [add(*(multiply(k[i][j], gradient[j]) for j in range(2))) for i in range(2)]
        # c and r have identical gradients and differ by exactly 5/4.
        source = add(scale(u, F(-5, 4)), scale(derivative(flux[0], 0), -1), scale(derivative(flux[1], 1), -1))
        self.assertEqual(source, from_six(scalar['source']['polynomial']))
        boundaries = {bc['region']: bc for bc in scalar['boundaries']}
        right = restrict(add(flux[0], scale(u, 2)), 0, 1)
        top = restrict(flux[1], 1, 1)
        self.assertEqual(right, from_six(boundaries['right']['value']['polynomial']))
        self.assertEqual(top, from_six(boundaries['top']['value']['polynomial']))
        self.assertEqual(divergence(UNIFORM), (.625, 1.))
        self.assertLess(UNIFORM['gradient'][0][0][0]*UNIFORM['gradient'][0][1][1]-UNIFORM['gradient'][0][0][1]**2, 0)


if __name__ == '__main__':
    unittest.main()
