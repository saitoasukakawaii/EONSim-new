"""Reproducibility tests for retained pressure trials. No server required."""
import json
import math
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from selective_profiles import profiles
from series import interface_load
from run import mpi_session, rank_memory


def dump(ids, offsets, tags):
    """h5dump -y (no array coordinates), including a possible empty dataset."""
    def dataset(name, values):
        return ('DATASET "/%s" {\n DATATYPE H5T_STD_I64LE\n DATASPACE SIMPLE { ( %d ) / ( %d ) }\n'
                ' DATA {\n %s\n }\n}\n' % (name, len(values), len(values), ', '.join(map(str, values))))
    return (dataset('node_ids', ids)+dataset('boundary_offsets', offsets)+dataset('boundary_tags', tags)).encode()


class TrialTest(unittest.TestCase):
    def test_launcher_cleanup_on_sampler_failure(self):
        with patch('run.subprocess.Popen') as launch:
            child = launch.return_value
            child.poll.return_value = None
            with self.assertRaises(ProcessLookupError):
                with mpi_session(['mpirun'], None, {}):
                    raise ProcessLookupError()
            child.terminate.assert_called_once()
            child.wait.assert_called_once_with(timeout=15)

    def test_pid_exit_during_sampling(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            for name in ('10', '20', '30', '40', 'self'):
                (root/name).mkdir()
            (root/'30'/'status').write_text('VmRSS: 90 kB')
            (root/'40'/'status').write_text('VmRSS: 80 kB')
            (root/'40'/'smaps_rollup').write_text('Pss: 70 kB')
            def link(file):
                if Path(file).parent.name == '10':
                    raise ProcessLookupError()
                return 'eonsim'
            with patch('run.os.readlink', side_effect=link):
                self.assertEqual(rank_memory('eonsim', True, root), (170, 2, 90, 70, 1))
                self.assertEqual(rank_memory('eonsim', False, root), (170, 2, 90, 0, 0))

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

    def force_fixture(self, constraints):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        domains = dict(solid_interface=99, solid_constraints=constraints)
        (root/'case.json').write_text(json.dumps(dict(fsi=dict(domains=domains))))
        (root/'parts').mkdir()
        head = 'source,node,component,fluid_residual,solid_residual\n'
        data = ('cell,10,0,3,0\ncell,10,1,4,0\ncell,10,2,-3,0\ncell,20,0,1,-2\n',
                'outlet,20,0,2,\ncell,20,1,-4,0\ncell,20,2,4,-5\n')
        for i, chunk in enumerate(data):
            (root/('sol_power_step5_rank%d_terms.csv' % i)).write_text(head+chunk)
            (root/'parts'/('rank_%d.h5' % i)).touch()
        return root

    def test_force_by_component(self):
        root = self.force_fixture([dict(tag=11, components=[0]), dict(tag=13, components=[2]),
                                   dict(tag=99, components=[1])])
        # Node 20 appears twice and has an outlet term on the second rank.
        # Tag 99 was removed during conforming mesh assembly.
        files = [dump([20, 10], [0, 0, 2], [11, 13]), dump([20], [0, 0], [])]
        with patch('series.subprocess.check_output', side_effect=files) as run:
            result = interface_load(root, 5, 2, root/'parts')
        self.assertEqual(run.call_count, 2)
        for i, call in enumerate(run.call_args_list):
            self.assertEqual(call[0][0], ['h5dump', '-y', '-w', '0', '-d', '/node_ids', '-d',
                                          '/boundary_offsets', '-d', '/boundary_tags',
                                          str(root/'parts'/('rank_%d.h5' % i))])
        self.assertEqual(result['constraint_status'], 'ok')
        self.assertEqual((result['rows'], result['free_rows'], result['constrained_rows']), (6, 2, 4))
        self.assertEqual(result['free_net'], [1., 0., -1.])
        self.assertAlmostEqual(result['free_net_l2'], math.sqrt(2))
        self.assertAlmostEqual(result['free_denominator'], 5.+math.sqrt(29))
        self.assertAlmostEqual(result['free_normalized'], math.sqrt(2)/(5.+math.sqrt(29)))
        self.assertEqual(result['reaction'], [3., 0., -3.])
        self.assertAlmostEqual(result['reaction_l2'], math.sqrt(50))
        self.assertAlmostEqual(result['reaction_resultant_l2'], math.sqrt(18))
        self.assertAlmostEqual(result['net_l2']**2, result['free_net_l2']**2+result['reaction_l2']**2)

    def test_missing_force_metadata_keeps_total(self):
        root = self.force_fixture([dict(tag=11, components=[0])])
        base = interface_load(root, 5, 2)
        first = dump([10], [0, 1], [11])
        for status, sequence in [
                ('missing_h5dump', [FileNotFoundError()]),
                ('h5dump_failed', [subprocess.CalledProcessError(1, 'h5dump')]),
                ('invalid_boundary_data', [dump([10], [0, 2], [11])]),
                ('missing_interface_nodes', [first, first]),
                ('inconsistent_ghost_constraints', [first, dump([10, 20], [0, 0, 0], [])])]:
            with patch('series.subprocess.check_output', side_effect=sequence):
                result = interface_load(root, 5, 2, root/'parts')
            self.assertEqual(result['constraint_status'], status)
            self.assertNotIn('free_normalized', result)
            self.assertEqual(result['normalized'], base['normalized'])

    def test_all_constrained_is_not_an_equilibrium_check(self):
        root = self.force_fixture([dict(tag=99, components=[0, 1, 2])])
        with patch('series.subprocess.check_output', return_value=dump([10, 20], [0, 0, 0], [])):
            result = interface_load(root, 5, 2, root/'parts')
        self.assertEqual(result['free_status'], 'no_free_rows')
        self.assertIsNone(result['free_normalized'])
        self.assertEqual(result['reaction'], result['net'])


if __name__ == '__main__':
    unittest.main()
