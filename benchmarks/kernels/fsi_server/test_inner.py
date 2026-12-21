"""Synthetic child-solver option and nested block trace checks. No PETSc required."""
import unittest

from blocks import correction
from run import inner_options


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


if __name__ == '__main__':
    unittest.main()
