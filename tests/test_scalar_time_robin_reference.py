"""Exact edge moments and rational stage equations qualify the Robin oracle."""
from fractions import Fraction as F
import math
import unittest

from verify_scalar_time_robin import (RIGHT_TABLE, advance, dense_system, edge_operator,
    effective_events, natural_value, robin_at, robin_law, step_schedule, transient_scalar)
from verify_scalar_time_series import trajectory_gap


def multiply(left, right):
    result = [F(0)]*(len(left)+len(right)-1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            result[i+j] += a*b
    return result


def integral(coefficients):
    return sum((F(value, i+1) for i, value in enumerate(coefficients)), F(0))


def shapes(degree):
    return ([list(map(F, row)) for row in ((1, -1), (0, 1))] if degree == 1 else
            [list(map(F, row)) for row in ((1, -3, 2), (0, -1, 2), (0, 4, -4))])


def ode_config(scheme, samples=((0., 1.), (1., 2.))):
    return dict(scalar2d=dict(mode='diffusion', dt=.1, steps=2, initial=2., source=0.,
                             reaction=0., boundaries=[dict(region='right', type='robin',
                                 coefficient=robin_law(1., None, samples), value=0.)]),
                time=dict(scheme=scheme, rho_infinity=.5))


def ode_system(coefficient=lambda time: 1+time):
    return dict(keys=[(0,)], initial=[2.], mass=[[1.]], stiffness=[[0.]],
                reaction=lambda time: [[0.]], robin=lambda time: [[coefficient(time)]],
                unit=[1.], load=lambda time, robin_time=None: ([0.], 0.),
                essential=lambda time: {}, flux=lambda values: 0.)


def unit_square():
    points = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.)]
    return dict(points={(i,): point for i, point in enumerate(points)},
                fields={(i,): (0.,) for i in range(4)}, cells=[dict(kind=9, points=points)])


class TimeRobinReferenceTest(unittest.TestCase):
    def test_positive_spatial_base_zero_factor_and_final_hold(self):
        law = robin_law(2., (.5, .25), ((0., 0.), (.5, 2.), (1., .75)))
        self.assertEqual(robin_at(law, 2., -1., 0.), 0.)
        self.assertEqual(robin_at(law, 2., -1., .125), F(11, 8))
        self.assertEqual(robin_at(law, 2., -1., 7.), F(33, 16))
        self.assertEqual(robin_at(robin_law(3., None, ((0., 2.), (1., 0.))), .3, .9, .5), 3.)
        self.assertEqual(robin_at(dict(constant=2., gradient=[.5, .25]), 2., -1., 99.), 2.75)
        self.assertEqual(robin_at(.7, 2., -1., 99.), .7)
        closing = robin_law(1., None, RIGHT_TABLE)
        self.assertEqual(robin_at(closing, 0., 0., .10), 0.)
        self.assertEqual(robin_at(closing, 0., 0., 4.), 1.1)

    def check_edge_moments(self, degree):
        endpoints = ((1., 0., 0.), (1., 1., 0.))
        law = robin_law(2., (0., 1.), ((0., 0.), (.5, 2.)))
        matrix, load = edge_operator(endpoints, degree, law, .125, lambda x, y: 2+3*y)
        basis = shapes(degree)
        for i, ni in enumerate(basis):
            self.assertAlmostEqual(load[i], float(integral(multiply(ni, [F(2), F(3)]))), delta=3e-15)
            for j, nj in enumerate(basis):
                exact = integral(multiply(multiply(ni, nj), [F(1), F(1, 2)]))
                self.assertAlmostEqual(matrix[i][j], float(exact), delta=3e-15)
        reversed_matrix, reversed_load = edge_operator(endpoints[::-1], degree, law, .125, lambda x, y: 2+3*y)
        permutation = [1, 0] if degree == 1 else [1, 0, 2]
        for i, pi in enumerate(permutation):
            self.assertAlmostEqual(reversed_load[i], load[pi], delta=3e-15)
            for j, pj in enumerate(permutation):
                self.assertAlmostEqual(reversed_matrix[i][j], matrix[pi][pj], delta=3e-15)

    def test_p1_physical_edge_exact_moments_and_orientation(self):
        self.check_edge_moments(1)

    def test_p2_physical_edge_exact_moments_and_orientation(self):
        self.check_edge_moments(2)

    def test_automatic_event_union_ignores_initial_and_future_knots(self):
        cfg = dict(scalar2d=transient_scalar(1, natural_only=True), time=dict(scheme='bdf2'),
                   time_control=dict(step_sizes=[.04, .06, .03, .05], events=[.15, .21]))
        self.assertEqual(effective_events(cfg), [.09, .11, .13, .15, .19, .21, .23, .25, .27])
        endpoints = [.04, .09, .11, .13, .15, .19, .21, .23, .25, .27, .32]
        actual = step_schedule(cfg)
        self.assertEqual(len(actual), len(endpoints))
        for interval, target in zip(actual, endpoints):
            self.assertAlmostEqual(interval['time'], target, delta=2e-15)
        self.assertNotIn(.017, effective_events(cfg)); self.assertNotIn(.123, effective_events(cfg))
        self.assertNotIn(.6, effective_events(cfg))
        cfg['scalar2d']['mode'] = 'poisson'
        self.assertEqual(effective_events(cfg), [.15, .21])

    def test_alpha_closing_endpoint_retains_positive_stage_coefficient(self):
        cfg = ode_config('generalized_alpha', RIGHT_TABLE); cfg['scalar2d']['dt'] = .05
        cfg['time_control'] = dict(step_sizes=[.04, .06])
        law = cfg['scalar2d']['boundaries'][0]['coefficient']
        system = ode_system(lambda time: robin_at(law, 0., 0., time))
        trajectory = advance(cfg, system); second = trajectory[1]
        # Direct rational solution of v_m+B(t_f)*u_f=0 and the kinematic
        # endpoint equation, with am=5/6, af=gamma=2/3 and h=1/20.
        self.assertEqual([row['time_order'] for row in trajectory], [1, 2, 1])
        self.assertAlmostEqual(second['time'], .09, delta=2e-15)
        self.assertAlmostEqual(second['evaluation_time'], float(F(11, 150)), delta=2e-15)
        self.assertAlmostEqual(robin_at(law, 0., 0., second['evaluation_time']), float(F(5, 18)), delta=2e-15)
        self.assertEqual(robin_at(law, 0., 0., second['time']), 0.)
        self.assertAlmostEqual(second['fields'][(0,)][0], float(F(16005, 8432)), delta=3e-15)
        self.assertAlmostEqual(second['fields'][(0,)][1], float(F(-1325, 4216)), delta=2e-14)
        self.assertAlmostEqual(second['stage_rate_integral'], float(F(-4475, 8432)), delta=2e-14)
        self.assertGreater(trajectory_gap(trajectory, advance(cfg, system, robin_at_endpoint=True)), 1e-4)

    def test_be_bdf2_and_alpha_against_rational_scalar_equations(self):
        expected = {'be': F(1250, 777), 'bdf2': F(24016, 15873),
                    'generalized_alpha': F(42610, 26529)}
        for scheme, target in expected.items():
            with self.subTest(scheme=scheme):
                cfg = ode_config(scheme)
                if scheme == 'bdf2':
                    cfg['scalar2d'].update(dt=.125, steps=2)
                    cfg['time_control'] = dict(step_sizes=[.1, .15])
                result = advance(cfg, ode_system())
                self.assertAlmostEqual(result[0]['fields'][(0,)][0], float(F(200, 111)), delta=3e-15)
                self.assertAlmostEqual(result[-1]['fields'][(0,)][0], float(target), delta=3e-15)
                if scheme == 'bdf2':
                    self.assertAlmostEqual(result[-1]['stage_rate_integral'], float(F(-30020, 15873)), delta=2e-14)
                elif scheme == 'generalized_alpha':
                    self.assertAlmostEqual(result[-1]['fields'][(0,)][1], float(F(-51560, 26529)), delta=2e-14)
                else:
                    self.assertAlmostEqual(result[-1]['stage_rate_integral'], float(F(-500, 259)), delta=2e-14)
                self.assertGreater(trajectory_gap(result, advance(cfg, ode_system(), frozen_robin=True)), 1e-3)
                self.assertGreater(trajectory_gap(result, advance(cfg, ode_system(), robin_in_history=True)), 1e-3)

    def test_robin_event_restarts_bdf2_and_alpha_even_without_slope_change(self):
        for scheme in ('bdf2', 'generalized_alpha'):
            with self.subTest(scheme=scheme):
                cfg = ode_config(scheme, ((0., 1.), (.1, 1.1), (1., 2.)))
                result = advance(cfg, ode_system())
                self.assertEqual([row['time_order'] for row in result], [1, 1])
                self.assertAlmostEqual(result[-1]['fields'][(0,)][0], float(F(1250, 777)), delta=3e-15)
                self.assertGreater(trajectory_gap(result, advance(cfg, ode_system(), restart_events=False)), 1e-3)

    def test_quadratic_mms_natural_load_uses_same_robin_stage(self):
        scalar = dict(manufactured='quadratic', manufactured_rate=-1.)
        law = robin_law(2., (0., 1.), ((0., 0.), (.5, 2.)))
        boundary = dict(type='robin', coefficient=law); time = .125
        load = lambda x, y: natural_value(scalar, boundary, (1., 0.), 1., x, y, time)
        _, actual = edge_operator(((1., 0., 0.), (1., 1., 0.)), 2, law, time, load)
        # At x=1, n.grad(u)=3*exp(-t), u=(3+2y+2y^2)*exp(-t).
        # Thus g=[6+(7/2)y+3y^2+y^3]*exp(-t) for a=1+y/2.
        profile = [F(6), F(7, 2), F(3), F(1)]
        for value, shape in zip(actual, shapes(2)):
            self.assertAlmostEqual(value, float(integral(multiply(profile, shape)))*math.exp(-time), delta=4e-15)
        correct = load(1., .5)
        stale = natural_value(scalar, boundary, (1., 0.), 1., 1., .5, time, robin_time=0.)
        self.assertGreater(abs(correct-stale), 1.)

    def test_closed_robin_keeps_complete_prescribed_natural_load(self):
        scalar = dict(degree=1, mode='poisson', diffusivity=1., capacity=1., reaction=0.,
                      initial=0., source=0., boundaries=[dict(region=side, type='neumann', value=0.)
                          for side in ('left', 'right', 'bottom', 'top')])
        boundary = scalar['boundaries'][1]
        boundary.update(type='robin', coefficient=robin_law(2., (0., 1.), RIGHT_TABLE),
                        value=dict(polynomial=[2., 0., 3., 0., 0., 0.]))
        problem = dict(cfg=dict(scalar2d=scalar), offset=(0., 0.))
        system = dense_system(problem, unit_square())
        self.assertEqual(system['robin'](.10), [[0.]*4 for _ in range(4)])
        rhs, source = system['load'](.10)
        for actual, target in zip(rhs, (0., 1.5, 2., 0.)):
            self.assertAlmostEqual(actual, target, delta=3e-15)
        boundary_values = system['boundary_integrals']([7.]*4, .10)
        self.assertEqual(source, 0.); self.assertEqual(boundary_values['robin_exchange'], 0.)
        self.assertAlmostEqual(boundary_values['natural_load'], 3.5, delta=3e-15)
        self.assertEqual(natural_value(scalar, boundary, (1., 0.), 1., 1., .5, .10), 3.5)


if __name__ == '__main__':
    unittest.main()
