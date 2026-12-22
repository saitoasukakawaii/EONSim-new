"""Reproducibility tests for retained pressure trials. No server required."""
from pathlib import Path
import tempfile
import unittest

from selective_profiles import profiles
from series import interface_load


class TrialTest(unittest.TestCase):
    def test_profiles(self):
        for size in ('34', '257'):
            settings = list(profiles(size))
            table = dict(settings)
            self.assertEqual(len(settings), len(table))
            for name, opts in settings:
                self.assertEqual(opts['-ksp_type'], 'fgmres', name)
                self.assertEqual(opts['-nonlinear_true_residual'], 'true', name)
                self.assertEqual(float(opts['-ksp_rtol']), 1.e-9, name)
                self.assertEqual(float(opts['-ksp_atol']), 1.e-12, name)
                self.assertEqual(opts['-pc_trace_compact'], 'true', name)
            self.assertEqual(table['d2']['-eon_pressure_delta_rank'], '2')
            self.assertEqual(table['s6']['-eon_pressure_refresh_interval'], '0')
            self.assertFalse(any(k.startswith('-fieldsplit_solid_sub_') for k in table['b2']))
            self.assertFalse(any(k.startswith('-trace_response_') for k in table['fixed']))
            self.assertEqual(table['fixed']['-pc_trace_impedance'], table['base']['-pc_trace_impedance'])

    def test_signed_force(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            head = 'source,node,component,fluid_residual,solid_residual\n'
            for i, data in enumerate(('cell,10,2,1,-2\n', 'outlet,10,2,1,\n')):
                (root/('sol_power_step5_rank%d_terms.csv' % i)).write_text(head+data)
            report = interface_load(root, 5, 2)
            self.assertEqual(report['rows'], 1)
            self.assertEqual(report['normalized'], 0.)
            self.assertEqual(report['fluid_l2'], 2.)
            with self.assertRaises(ValueError):
                interface_load(root, 5, 3)


if __name__ == '__main__':
    unittest.main()
