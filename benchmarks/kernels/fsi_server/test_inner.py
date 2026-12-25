"""Synthetic child-solver option and nested block trace checks. No PETSc required."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from blocks import OUTER, correction, parse
from ale_levels import PHASES, summarize
from trace_samples import parse as parse_samples
from run import inner_options, run


class InterfaceSampleTest(unittest.TestCase):
    def test_frozen_pressure_audit(self):
        p = ('trace_drift generation=1 correction=1 age=0 rank=2 probe=holdout reason=2 '
             'solve_rel=1e-10 reference=4 interface_schur_rel=.1 schur_rel=.2')
        q = p.replace('correction=1 age=0', 'correction=11 age=10')
        a = ('trace_adapt generation=1 checked=1 rebuilt=1 loads=0 drift=0 '
             'weighted=0 target=.95 captured=.93 rank=2 cap=2')
        data = parse_samples([p, a, q])
        self.assertEqual([r['age'] for r in data['drift']], ['0', '10'])
        for invalid in ([p, p], [p.replace('age=0', 'age=1')], [q.replace('reason=2', 'reason=-1')],
                        [a.replace('cap=2', 'cap=1')], [q.replace('1e-10', '1e-7')],
                        [p.replace('schur_rel=.1', 'schur_rel=-.1')]):
            with self.assertRaises(ValueError):
                parse_samples(invalid)

    def test_verified_measurements(self):
        lines = ['trace_spectrum generation=1 label=error columns=2 index=1 sigma=4 energy=.8 cumulative=.8 tail=.4472135955',
                 'trace_spectrum generation=1 label=error columns=2 index=2 sigma=2 energy=.2 cumulative=1 tail=0',
                 'trace_gain generation=1 component=0 gain=10 eta=.1',
                 'trace_sample generation=1 probe=holdout index=13 reason=2 solve_rel=1e-10 reference=4 error=.25 schur_rel=.0625']
        records = parse_samples(lines)
        self.assertEqual(len(records['spectrum']), 2)
        for invalid in (lines[:1], lines + lines[:1], [lines[2].replace('gain=10', 'gain=20')],
                        [lines[-1].replace('reason=2', 'reason=-3')], [lines[-1].replace('1e-10', '1e-5')],
                        [lines[-1].replace('error=.25', 'error=nan')]):
            with self.assertRaises(ValueError):
                parse_samples(invalid)


class LevelTimingTest(unittest.TestCase):
    def test_exclusive_phases_and_inclusive_waits(self):
        logs = []
        for rank in range(2):
            logs.append((rank, 'ale_cycles levels=2 count=3 seconds=12'))
            for i in range(2):
                data = ['ale_level', 'index='+str(i), 'min_rows=8', 'max_rows=8',
                        'waitall=0.5', 'wait_calls=2', 'allgatherv=0', 'gather_calls=0']
                for phase in PHASES:
                    present = (phase == 'coarse') == bool(i)
                    data.extend([phase+'='+str(rank+1 if present else 0),
                                 phase+'_calls='+str(3 if present else 0)])
                logs.append((rank, ' '.join(data)))
        fine, coarse = summarize(logs, 2, 3)
        self.assertEqual((fine['level_mean_s'], coarse['level_mean_s']), (7.5, 1.5))
        self.assertEqual(fine['waitall_mean_s'], .5)
        for invalid in (logs[:-1], logs+logs[:1],
                        [(r, s.replace('waitall=0.5', 'waitall=100')) for r, s in logs],
                        [(r, s.replace('restriction_calls=3', 'restriction_calls=0')) for r, s in logs]):
            with self.assertRaises(ValueError):
                summarize(invalid, 2, 3)


class RunOptionsTest(unittest.TestCase):
    def test_reject_conflicting_overlays_before_launch(self):
        with tempfile.TemporaryDirectory() as root:
            case, opts, out = [Path(root)/name for name in ('case.json', 'options', 'output')]
            case.write_text(json.dumps(dict(mesh='fluid', fsi=dict(
                domains=dict(solid_mesh='solid'), initial_field_file='initial'))))
            args = ['run.py', '34', 'solver', str(case), 'parts', str(out),
                    '--steps', '1', '--tuning', str(opts)]
            for overlay, extra, reason in (
                    ('-fsi_threads 2', ['--placement', 'local'], 'one physical core'),
                    ('-pc_outer_trace true', [], '--block-trace')):
                opts.write_text(overlay)
                with patch('sys.argv', args + extra), patch('sys.stderr') as err:
                    with self.assertRaises(SystemExit):
                        run()
                    self.assertIn(reason, str(err.write.call_args))
                    self.assertFalse(out.exists())


class InnerOptionsTest(unittest.TestCase):
    def test_krylov_budget_and_recycling(self):
        prefix = '-fieldsplit_solid_ksp_'
        for method in ('gmres', 'fgmres', 'hpddm', 'gcrodr'):
            with self.subTest(method=method):
                spec = method + (':4:2' if method == 'gcrodr' else ':4')
                expected = dict(max_it='4', gmres_restart='4', rtol='1e-12', converged_maxits='true')
                if method in ('gmres', 'fgmres'):
                    expected.update(type=method, pc_side='right')
                else:
                    expected.update(type='hpddm', hpddm_variant='flexible', hpddm_type='gmres')
                if method == 'gcrodr':
                    expected.update(hpddm_type='gcrodr', hpddm_recycle='2', hpddm_recycle_target='SM')
                self.assertEqual(inner_options('solid', spec), {prefix+k: v for k, v in expected.items()})

    def test_frozen_training_keeps_the_child_solver(self):
        for method in ('frozen', 'fused', 'seed'):
            with self.subTest(method=method):
                expected = dict(ritz='2', samples='4', fused='false' if method == 'frozen' else 'true')
                if method == 'seed':
                    expected['gcrodr'] = 'true'
                self.assertEqual(inner_options('mesh', method+':2:4'),
                                 {'-fieldsplit_mesh_frozen_'+k: v for k, v in expected.items()})

    def test_invalid_dimensions_and_syntax(self):
        for spec in ('gmres:1', 'hpddm:65', 'fgmres:2:1', 'gcrodr:3', 'gcrodr:3:0',
                     'gcrodr:3:3', 'frozen:0:4', 'fused:9:16', 'frozen:3:2', 'seed:2:2',
                     'seed:1:17', 'seed:1:x', 'unknown:2'):
            with self.subTest(spec=spec), self.assertRaises(ValueError):
                inner_options('mesh', spec)


def trace(trained='solid', other='mesh'):
    # First-entry order. Self times sum to 100. Training and the proxy are
    # nested in the 25-unit child; the physical PC is shared with the proxy.
    def event(prefix, role, obj, calls, its, inclusive, own):
        return dict(prefix=prefix, role=role, object=str(obj), calls=str(calls), its=str(its),
                    inclusive=str(inclusive), self=str(own))

    child, plain = ('fieldsplit_'+field+'_' for field in (trained, other))
    return [
        event('-', 'KSPSolve', 1, 1, 3, 100, 10),
        event('-', 'PCApply', 2, 3, 0, 90, 10),
        event('fieldsplit_fluid_', 'KSPSolve', 3, 3, 3, 40, 10),
        event('fieldsplit_fluid_fieldsplit_velocity_', 'velocity_first', 4, 3, 3, 10, 10),
        event('fieldsplit_fluid_fieldsplit_pressure_', 'KSPSolve', 5, 3, 3, 20, 20),
        event(child, 'KSPSolve', 6, 3, 3, 25, 3),
        event(child, 'PCApply', 7, 3, 0, 22, 2),
        event(child+'seed_', 'KSPSolve', 8, 2, 6, 14, 4),
        event(child+'seed_', 'PCApply', 9, 6, 0, 10, 1),
        event(child, 'PCApply', 10, 9, 0, 15, 15),
        event(plain, 'KSPSolve', 11, 3, 6, 15, 3),
        event(plain, 'PCApply', 12, 6, 0, 12, 12),
    ]


class NestedTraceTest(unittest.TestCase):
    def test_seed_and_physical_pc_counted_once(self):
        cases = [('solid', 'mesh', 'solid', 'ale'), ('mesh', 'solid', 'ale', 'solid')]
        for child, plain, trained, other in cases:
            with self.subTest(child=child):
                cost = correction(trace(child, plain), shells=1)
                self.assertEqual((cost['iterations'], cost['outer'], cost['pc']), (3, 100, 90))
                self.assertEqual((cost[trained], cost[other], cost['fluid']), (25, 15, 40))
                self.assertEqual((cost['outer_other'], cost['pc_other'], cost['fluid_other']), (10, 10, 10))
                keys = ('_iterations', '_pc_calls', '_seed_solves', '_seed_iterations')
                self.assertEqual(tuple(cost[trained+k] for k in keys), (3, 9, 2, 6))
                self.assertEqual(tuple(cost[other+k] for k in keys), (6, 6, 0, 0))

    def test_duplicate_or_non_additive_events_are_rejected(self):
        events = trace()
        seed = next(e for e in events if e['prefix'].endswith('seed_') and e['role'] == 'KSPSolve')
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            correction(events + [seed], shells=1)
        seed['self'] = seed['inclusive']
        with self.assertRaisesRegex(ValueError, 'non-additive'):
            correction(events, shells=1)


class PipelineTest(unittest.TestCase):
    def test_priming_application(self):
        events = trace()
        events[0]['its'] = '2'
        with self.assertRaises(ValueError):
            correction(events, 1)
        self.assertEqual(correction(events, 1, True)['outer_pc_calls'], 3)
        events[2]['calls'] = '2'
        with self.assertRaises(ValueError):
            correction(events, 1, True)


class OuterTraceTest(unittest.TestCase):
    @staticmethod
    def detail(dot='1'):
        return dict(spmv='3', dot=dot, update='1', norm='1', scale='.25', reduce='2',
                    spmv_calls='4', dot_calls='3', update_calls='4', norm_calls='4',
                    scale_calls='4', reduce_calls='3')

    def test_exclusive_times_and_legacy(self):
        old = correction(trace(), 1)
        self.assertEqual(old['outer_rest'], old['outer_other'])
        cost = correction(trace(), 1, outer=self.detail())
        self.assertEqual(cost['outer_rest'], 1.75)
        self.assertEqual(sum(cost['outer_'+k] for k in OUTER)+cost['outer_rest'], old['outer_other'])
        self.assertEqual(cost['outer_reduce_calls'], 3)

    def test_invalid_outer_times(self):
        for row in ({}, self.detail('nan'), self.detail('-1'), self.detail('20'),
                    dict(self.detail(), reduce_calls='0'), dict(self.detail(), norm_calls='-2')):
            with self.subTest(row=row), self.assertRaises(ValueError):
                correction(trace(), 1, outer=row)

    def test_rank_and_correction_alignment(self):
        def fields(row):
            return ' '.join(k+'='+v for k, v in row.items())

        def records(rank, dot):
            lines = []
            for ordinal in (1, 2):
                prefix = f'rank={rank} attempt=1 correction={ordinal} '
                lines.extend('block_trace '+prefix+fields(event) for event in trace())
                lines.append('outer_trace '+prefix+fields(self.detail(dot)))
            return '\n'.join(lines)+'\n'

        with tempfile.TemporaryDirectory() as directory, patch('blocks.read', return_value=dict(size='34', ranks=2)):
            folder = Path(directory)
            cmd = folder/'run.json'
            cmd.write_text(json.dumps(dict(command=['-pc_outer_trace', 'true'])))
            (folder/'run.log').write_text('phase_step step=1 attempts=1 snes=2 ksp=6\n')
            (folder/'rank.0.log').write_text(records(0, '1'))
            other = folder/'rank.1.log'
            report = records(1, '2')
            other.write_text(report)
            meta, (step,) = parse(folder)
            self.assertEqual((meta['outer_traced'], meta['outer_dot_calls']), (1, 6))
            self.assertEqual((step['outer_dot_s'], meta['outer_dot_mean_s'], meta['outer_dot_max_s']), (3, 3, 4))
            self.assertEqual(step['outer_rest_s'], 2.5)
            for invalid in (report+report, report[:report.rfind('outer_trace')],
                            report.replace('dot_calls=3', 'dot_calls=4')):
                other.write_text(invalid)
                with self.assertRaises(ValueError):
                    parse(folder)
            for rank in (0, 1):
                lines = records(rank, '1').splitlines()
                (folder/f'rank.{rank}.log').write_text('\n'.join(l for l in lines if l.startswith('block_trace ')))
            cmd.write_text(json.dumps(dict(command=[])))
            meta, (step,) = parse(folder)
            self.assertEqual((meta['outer_traced'], step['outer_rest_s']), (0, 20))


if __name__ == '__main__':
    unittest.main()
