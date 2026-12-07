"""Closed moments and rational ODE recurrences for the dynamic reaction oracle."""
from fractions import Fraction as F
import math
import unittest

from test_scalar_source_regions_reference import two_quads
from verify_scalar_time_reaction import (advance, dense_system, effective_events,
    reaction_at, reaction_law, step_schedule, uniform_reference)
from verify_scalar_time_series import trajectory_gap


def scalar_config():
    return dict(degree=1, mode='poisson', diffusivity=1., capacity=1., initial=0., source=0.,
                reaction=reaction_law(2., (1., 3.), ((0., 0.), (.5, 2.))),
                boundaries=[dict(region=side, type='neumann', value=0.)
                            for side in ('left', 'right', 'bottom', 'top')])


def unit_square():
    points = [(0., 0., 0.), (1., 0., 0.), (1., 1., 0.), (0., 1., 0.)]
    return dict(points={(i,): point for i, point in enumerate(points)},
                fields={(i,): (0.,) for i in range(4)}, cells=[dict(kind=9, points=points)])


def ode_config(scheme):
    return dict(scalar2d=dict(mode='diffusion', dt=.1, steps=2, initial=1., source=0.,
                             reaction=reaction_law(1., None, ((0., 0.), (1., 1.))), boundaries=[]),
                time=dict(scheme=scheme, rho_infinity=.5))


def ode_system():
    return dict(keys=[(0,)], initial=[1.], mass=[[1.]], stiffness=[[0.]],
                reaction=lambda t: [[t]], reaction_integral=lambda values, t: t*values[0],
                unit=[1.], load=lambda t: ([0.], 0.), essential=lambda t: {}, flux=lambda values: 0.)


class TimeReactionReferenceTest(unittest.TestCase):
    def test_physical_affine_factor_zero_and_tail(self):
        law = reaction_law(2., (.5, .25), ((0., 0.), (.5, 2.), (1., .75)))
        self.assertEqual(reaction_at(law, 2., -1., 0.), 0.)
        self.assertEqual(reaction_at(law, 2., -1., .125), F(11, 8))
        self.assertEqual(reaction_at(law, 2., -1., 7.), F(33, 16))
        self.assertEqual(reaction_at(reaction_law(3., None, ((0., 2.), (1., 0.))), .3, .9, .5), 3.)
        self.assertEqual(reaction_at(dict(constant=2., gradient=[.5, .25]), 2., -1., 99.), 2.75)
        self.assertEqual(reaction_at(.7, 2., -1., 99.), .7)

    def test_exact_affine_q1_reaction_matrix_and_regional_sum(self):
        problem = dict(cfg=dict(scalar2d=scalar_config()), offset=(0., 0.))
        system = dense_system(problem, unit_square()); matrix = system['reaction'](.125)
        # Exact tensor-product Q1 moments of (2+x+3y)/2 on the unit square.
        expected = [[F(1, 6), F(13, 144), F(1, 18), F(5, 48)],
                    [F(13, 144), F(7, 36), F(17, 144), F(1, 18)],
                    [F(1, 18), F(17, 144), F(5, 18), F(19, 144)],
                    [F(5, 48), F(1, 18), F(19, 144), F(1, 4)]]
        for row, target in zip(matrix, expected):
            for actual, exact in zip(row, target):
                self.assertAlmostEqual(actual, float(exact), delta=3e-15)
        problem['cfg']['scalar2d']['reaction_regions'] = {
            '20': reaction_law(1., (-.5, 1.), ((0., 2.), (.5, 0.)))}
        regional = dense_system(problem, two_quads())
        # Left contributes (15/8)*(1/2), right (9/16)*(3/2).
        self.assertAlmostEqual(sum(map(sum, regional['reaction'](.125))), float(F(57, 32)), delta=5e-15)
        self.assertAlmostEqual(regional['reaction_integral']([1.]*6, .125), float(F(57, 32)), delta=5e-15)

    def test_events_include_unused_reaction_and_exclude_initial_and_future(self):
        cfg = ode_config('bdf2'); scalar = cfg['scalar2d']; scalar.update(dt=.1, steps=3)
        scalar['reaction'] = reaction_law(1., None, ((0., 0.), (.07, 1.), (.4, 2.)))
        scalar['reaction_regions'] = {
            'domain': reaction_law(1., None, ((0., 1.), (.12, 2.))),
            '20': reaction_law(2., (1., 0.), ((0., 0.), (.24, 3.)))}
        scalar['source'] = dict(polynomial=[1., 0., 0., 0., 0., 0.], time_series=[[0., 1.], [.17, 2.]])
        scalar['initial'] = dict(polynomial=[1., 0., 0., 0., 0., 0.], time_series=[[0., 1.], [.011, 9.]])
        cfg['time_control'] = dict(events=[.12, .20])
        self.assertEqual(effective_events(cfg), [.07, .12, .17, .20, .24])
        for knot in effective_events(cfg):
            self.assertTrue(any(abs(row['time']-knot) < 2e-15 for row in step_schedule(cfg)))
        scalar['mode'] = 'poisson'
        self.assertEqual(effective_events(cfg), [.12, .20])

    def test_be_bdf2_and_alpha_dynamic_reaction_closed_recurrences(self):
        # u'+t*u=0, u(0)=1, two steps h=1/10. The BE startup is 100/101.
        for scheme, value in (('be', F(5000, 5151)), ('bdf2', F(7475, 7676)),
                              ('generalized_alpha', F(22355, 22927))):
            result = advance(ode_config(scheme), ode_system())
            self.assertAlmostEqual(result[0]['fields'][(0,)][0], float(F(100, 101)), delta=3e-15)
            self.assertAlmostEqual(result[1]['fields'][(0,)][0], float(value), delta=3e-15)
            if scheme == 'generalized_alpha':
                self.assertAlmostEqual(result[1]['fields'][(0,)][1], float(F(-4040, 22927)), delta=5e-15)
                self.assertAlmostEqual(result[1]['evaluation_time'], float(F(1, 6)), delta=3e-15)
                wrong = advance(ode_config(scheme), ode_system(), reaction_at_endpoint=True)
                self.assertGreater(abs(wrong[-1]['fields'][(0,)][0]-float(value)), 1e-4)

    def test_reaction_knot_restarts_bdf2_and_alpha(self):
        for scheme in ('bdf2', 'generalized_alpha'):
            cfg = ode_config(scheme)
            cfg['scalar2d']['reaction']['time_series'] = [[0., 0.], [.1, .1], [1., 1.]]
            result = advance(cfg, ode_system())
            self.assertEqual([row['time_order'] for row in result], [1, 1])
            self.assertAlmostEqual(result[-1]['fields'][(0,)][0], float(F(5000, 5151)), delta=3e-15)

    def test_manufactured_source_uses_effective_reaction(self):
        scalar = scalar_config()
        scalar.update(mode='diffusion', manufactured='quadratic', manufactured_rate=-1.,
                      reaction=reaction_law(.5, (.75, .25), ((0., 0.), (.5, 2.))))
        problem = dict(cfg=dict(scalar2d=scalar), offset=(0., 0.))
        _, source = dense_system(problem, unit_square())['load'](.125)
        # p=1+x+2y+x^2+2y^2: integral(p)=7/2, laplacian=6,
        # integral((1/2+3x/4+y/4)*p)=89/24. T(1/8)=1/2.
        self.assertAlmostEqual(source, float(F(-367, 48))*math.exp(-.125), delta=2e-14)

    def test_uniform_closed_recurrences_and_continuous_decay(self):
        for scheme, exact in (('be', F(5000, 5151)), ('bdf2', F(7475, 7676)),
                              ('generalized_alpha', F(22355, 22927))):
            result = uniform_reference(ode_config(scheme))
            self.assertAlmostEqual(result[0]['value'], float(F(100, 101)), delta=3e-15)
            self.assertAlmostEqual(result[-1]['value'], float(exact), delta=3e-15)
            self.assertAlmostEqual(result[-1]['exact_continuous'], math.exp(-.02), delta=3e-15)
            if scheme == 'generalized_alpha':
                self.assertAlmostEqual(result[-1]['rate'], float(F(-4040, 22927)), delta=5e-15)

    def test_variable_step_scalar_recurrence(self):
        cfg = ode_config('bdf2'); cfg['scalar2d'].update(dt=.125, initial=2.,
            reaction=reaction_law(1., None, ((0., 1.), (1., 2.))))
        cfg['time_control'] = dict(step_sizes=[.1, .15])
        result = uniform_reference(cfg)
        # For u'+(1+t)u=0, h1=1/10, h2=3/20: a0=32/3, a1=-50/3, a2=6.
        self.assertAlmostEqual(result[0]['value'], float(F(200, 111)), delta=3e-15)
        self.assertAlmostEqual(result[-1]['value'], float(F(24016, 15873)), delta=3e-15)
        self.assertAlmostEqual(result[-1]['rate'], float(F(-30560, 15873)), delta=4e-15)
        self.assertAlmostEqual(result[-1]['exact_continuous'], 2*math.exp(-F(9, 32)), delta=3e-15)

    def test_previous_reaction_and_history_fault_exact_separation(self):
        cfg = ode_config('generalized_alpha'); cfg['scalar2d'].update(initial=2.,
            reaction=reaction_law(1., None, ((0., 1.), (1., 2.))))
        system = ode_system(); system.update(initial=[2.], reaction=lambda t: [[1+t]],
                                              reaction_integral=lambda values, t: (1+t)*values[0])
        expected = advance(cfg, system)
        for options, exact in ((dict(reaction_at_previous=True), F(7130, 4367)),
                               (dict(reaction_in_history=True), F(73705, 8843))):
            wrong = advance(cfg, system, **options)
            self.assertAlmostEqual(wrong[-1]['fields'][(0,)][0], float(exact), delta=5e-15)
            self.assertGreater(trajectory_gap(expected, wrong), 1e-3)


if __name__ == '__main__':
    unittest.main()
