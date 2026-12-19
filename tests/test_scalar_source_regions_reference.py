"""Closed rational moments and interface checks for the regional-source oracle."""
import copy
from fractions import Fraction as F
import math
import unittest

from verify_scalar_materials import polynomial
from verify_scalar_source_regions import (dense_system, exact_layered, rectangle_integral,
                                          source_integral, steady_scalar)


def two_quads():
    points = [(0., 0., 0.), (.5, 0., 0.), (1., 0., 0.),
              (0., 1., 0.), (.5, 1., 0.), (1., 1., 0.)]
    return dict(points={(i,): point for i, point in enumerate(points)},
                fields={(i,): (0.,) for i in range(6)},
                cells=[dict(kind=9, points=[points[i] for i in ids])
                       for ids in ((0, 1, 4, 3), (1, 2, 5, 4))])


def source_fixture():
    scalar = steady_scalar(1)
    scalar.update(source=99., source_regions={
        'domain': polynomial([0.]*6+[1., 0., 0., 0.], -.7),
        '20': polynomial([0.]*9+[-2.], .9)})
    scalar['boundaries'] = [dict(region=side, type='neumann', value=0.)
                            for side in ('left', 'right', 'bottom', 'top')]
    return dict(cfg=dict(scalar2d=scalar), offset=(0., 0.))


class SourceRegionsReferenceTest(unittest.TestCase):
    def test_exact_layered_strong_equation_interface_and_integral(self):
        left = (F(0), F(7, 6), F(-1)); right = (F(-1, 12), F(19, 12), F(-3, 2))
        value = lambda p, x: sum(c*x**i for i, c in enumerate(p))
        derivative = lambda p, x: p[1]+2*p[2]*x
        integral = lambda p, a, b: sum(c*(b**(i+1)-a**(i+1))/(i+1) for i, c in enumerate(p))
        half = F(1, 2)
        self.assertEqual(value(left, F(0)), 0); self.assertEqual(value(right, F(1)), 0)
        self.assertEqual(value(left, half), F(1, 3)); self.assertEqual(value(right, half), F(1, 3))
        self.assertEqual(derivative(left, half), F(1, 6))
        self.assertEqual(2*derivative(right, half), F(1, 6))
        self.assertEqual(-2*left[2], 2); self.assertEqual(-4*right[2], 6)
        self.assertEqual(integral(left, F(0), half)+integral(right, half, F(1)), F(7, 32))
        for x in (F(1, 4), F(3, 4)):
            p = left if x < half else right
            actual = exact_layered(float(x), .37)
            self.assertAlmostEqual(actual[0], float(value(p, x)), delta=3e-16)
            self.assertAlmostEqual(actual[1], float(derivative(p, x)), delta=3e-16)

    def test_regional_cubic_q1_load_moments_with_separate_rates(self):
        problem = source_fixture(); system = dense_system(problem, two_quads()); time = .117
        a, b = math.exp(-.7*time), math.exp(.9*time)
        # Tensor-product Q1 moments for x^3 on [0,1/2] and -2*y^3 on
        # [1/2,1]. Interface nodes receive contributions from both sides.
        expected = [a/640, a/160-b/40, -b/40, a/640, a/160-b/10, -b/10]
        rhs, total = system['load'](time)
        for actual, target in zip(rhs, expected):
            self.assertAlmostEqual(actual, target, delta=3e-15)
        self.assertAlmostEqual(total, a/64-b/4, delta=3e-15)
        self.assertAlmostEqual(source_integral(problem, time), a/64-b/4, delta=3e-15)

    def test_source_fallback_is_independent_of_diffusion_region(self):
        problem = dict(cfg=dict(scalar2d=steady_scalar(1)), offset=(0., 0.))
        rhs, total = dense_system(problem, two_quads())['load'](0.)
        self.assertAlmostEqual(total, 4., delta=3e-15)
        for actual, target in zip(rhs, (F(1, 4), F(1), F(3, 4), F(1, 4), F(1), F(3, 4))):
            self.assertAlmostEqual(actual, float(target), delta=3e-15)
        renamed = copy.deepcopy(problem)
        renamed['cfg']['scalar2d']['source_regions'] = {'20': 6.}
        other = dense_system(renamed, two_quads())['load'](0.)
        self.assertEqual(rhs, other[0]); self.assertEqual(total, other[1])

    def test_physical_rectangle_moments_and_empty_fallback(self):
        # x^2*y over [2,3] x [-1,1/2]: (19/3)*(-3/8)=-19/8.
        law = polynomial([0.]*7+[1., 0., 0.], .4)
        self.assertAlmostEqual(rectangle_integral(law, 2., 3., -1., .5, .2),
                               -19/8*math.exp(.08), delta=3e-15)
        problem = source_fixture(); scalar = problem['cfg']['scalar2d']
        scalar['source_regions'] = {}; scalar['source'] = -2.
        self.assertEqual(source_integral(problem, .31), -2.)
        scalar.pop('source_regions')
        self.assertEqual(source_integral(problem, .31), -2.)


if __name__ == '__main__':
    unittest.main()
