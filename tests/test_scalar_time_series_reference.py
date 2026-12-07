"""Closed moments and recurrences qualifying the independent time-table oracle."""
import copy
from fractions import Fraction as F
import math
import unittest

from verify_scalar_source_regions import steady_scalar
from test_scalar_source_regions_reference import two_quads
from verify_scalar_time_series import (advance, dense_system, effective_events, function,
    series_factor, series_integral, step_schedule, tabulated, transient_scalar, uniform_reference)


def ramp_config(scheme):
    return dict(scalar2d=dict(mode='diffusion', dt=.1, steps=2, initial=0.,
                             source=tabulated([1., 0., 0., 0., 0., 0.], ((0., 0.), (1., 1.))),
                             boundaries=[]),
                time=dict(scheme=scheme, rho_infinity=.5))


def unit_ode_system():
    return dict(keys=[(0,)], initial=[0.], mass=[[1.]], operator=[[0.]], reaction=[[0.]],
                unit=[1.], load=lambda t: ([t], t), essential=lambda t: {}, flux=lambda u: 0.)


class TimeSeriesReferenceTest(unittest.TestCase):
    def test_signed_interpolation_knots_and_hold(self):
        samples = ((0., 2.), (.25, -2.), (.5, 1.))
        for time, target in ((0., 2.), (.125, 0.), (.25, -2.), (.375, -.5), (.5, 1.), (7., 1.)):
            self.assertEqual(series_factor(samples, time), target)
        self.assertEqual(series_factor(((0., 1e308), (1., -1e308)), .5), 0.)
        law = tabulated([0., 0., 0., 0., 0., 0., 1., 2., 3., 4.], samples)
        x, y = F(3, 2), F(-2, 3)
        expected = (x**3+2*x*x*y+3*x*y*y+4*y**3)*F(-1, 2)
        self.assertAlmostEqual(function(law, float(x), float(y), .375), float(expected), delta=2e-15)
        self.assertAlmostEqual(function(dict(polynomial=[2., 0., 0., 0., 0., 0.], rate=-.7), 0., 0., .2),
                               2*math.exp(-.14), delta=2e-15)

    def test_closed_storage_moments_and_partial_intervals(self):
        samples = ((0., 0.), (.25, 2.), (.5, -2.), (.75, 1.))
        for time, target in ((.125, F(1, 16)), (.25, F(1, 4)), (.5, F(1, 4)),
                             (.75, F(1, 8)), (1., F(3, 8))):
            self.assertEqual(series_integral(samples, time), float(target))

    def test_events_include_all_loads_but_not_initial_or_future(self):
        config = dict(scalar2d=transient_scalar(1), time=dict(scheme='bdf2'),
                      time_control=dict(events=[.12, .17], step_sizes=[.03, .05, .02, .04]))
        self.assertEqual(effective_events(config), [.07, .12, .17, .19, .23, .25])
        # Both source regions override the fallback, yet its .07/.19 events are
        # a configuration-level contract and must still remain in the union.
        config['scalar2d']['source_regions']['domain'] = 3.
        self.assertEqual(effective_events(config), [.07, .12, .17, .19, .23, .25])
        actual = step_schedule(config)
        expected = [.03, .07, .09, .12, .16, .17, .19, .23, .25, .29, .32]
        self.assertEqual(len(actual), len(expected))
        for row, target in zip(actual, expected):
            self.assertAlmostEqual(row['time'], target, delta=1e-15)
        config['scalar2d']['mode'] = 'poisson'
        self.assertEqual(effective_events(config), [.12, .17])

    def test_piecewise_cubic_q1_source_moments(self):
        scalar = steady_scalar(1)
        scalar.update(source=99., source_regions={
            'domain': tabulated([0.]*6+[1., 0., 0., 0.], ((0., 0.), (.5, 2.))),
            '20': tabulated([0.]*9+[-2.], ((0., 2.), (.5, -2.)))})
        scalar['boundaries'] = [dict(region=side, type='neumann', value=0.)
                                for side in ('left', 'right', 'bottom', 'top')]
        problem = dict(cfg=dict(scalar2d=scalar), offset=(0., 0.))
        # At t=1/8 the left multiplier is 1/2 and the right multiplier is 1.
        a, b = F(1, 2), F(1)
        expected = [a/640, a/160-b/40, -b/40, a/640, a/160-b/10, -b/10]
        rhs, total = dense_system(problem, two_quads())['load'](.125)
        for actual, target in zip(rhs, expected):
            self.assertAlmostEqual(actual, float(target), delta=3e-15)
        self.assertAlmostEqual(total, float(a/64-b/4), delta=3e-15)

    def test_endpoint_alpha_recurrence_uses_stage_load(self):
        config = ramp_config('generalized_alpha')
        actual = advance(config, unit_ode_system())
        self.assertAlmostEqual(actual[0]['fields'][(0,)][0], float(F(1, 100)), delta=1e-15)
        self.assertAlmostEqual(actual[1]['fields'][(0,)][0], float(F(19, 750)), delta=1e-15)
        self.assertAlmostEqual(actual[1]['fields'][(0,)][1], float(F(9, 50)), delta=1e-15)
        self.assertAlmostEqual(actual[1]['evaluation_time'], float(F(1, 6)), delta=1e-15)
        closed = uniform_reference(config)
        self.assertAlmostEqual(closed[1]['value'], float(F(19, 750)), delta=1e-15)
        self.assertAlmostEqual(closed[1]['exact_continuous'], float(F(1, 50)), delta=1e-15)

    def test_event_resets_bdf_and_alpha_to_backward_euler(self):
        for scheme in ('bdf2', 'generalized_alpha'):
            config = ramp_config(scheme)
            config['time_control'] = dict(events=[.1])
            actual = advance(config, unit_ode_system())
            self.assertEqual([row['time_order'] for row in actual], [1, 1])
            self.assertAlmostEqual(actual[-1]['fields'][(0,)][0], float(F(3, 100)), delta=1e-15)
            closed = uniform_reference(config)
            self.assertAlmostEqual(closed[-1]['value'], float(F(3, 100)), delta=1e-15)
        config = ramp_config('bdf2')
        actual = advance(config, unit_ode_system())
        self.assertEqual([row['time_order'] for row in actual], [1, 2])
        self.assertAlmostEqual(actual[-1]['fields'][(0,)][0], float(F(2, 75)), delta=1e-15)
        self.assertAlmostEqual(uniform_reference(config)[-1]['value'], float(F(2, 75)), delta=1e-15)


if __name__ == '__main__':
    unittest.main()
