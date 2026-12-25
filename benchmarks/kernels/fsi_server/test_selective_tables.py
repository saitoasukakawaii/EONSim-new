"""Check group isolation and alignment of sparse pressure audits."""
import unittest
from collections import defaultdict
from selective_tables import diagnostics, summarize


class TableTests(unittest.TestCase):
    def test_separate_trials(self):
        r = dict(size='34', ranks=64, steps=200, name='x', mode='prod', reuse=12, profile='base',
                 sha256='old', profile_sha256='a', placement='default', eligible=1, wall_s=12.)
        groups = list(summarize([r, dict(r, wall_s=10.), dict(r, mode='data'), dict(r, sha256='new'),
                                 dict(r, profile_sha256='b'), dict(r, placement='spread'), dict(r, eligible=0)]))
        self.assertEqual(len(groups), 5)
        self.assertEqual(groups[0]['wall_s_median'], 11.)
        self.assertAlmostEqual(groups[0]['wall_s_sd'], 2**.5)
        self.assertNotIn('wall_s_sd', groups[-1])

    def test_audit(self):
        tables = defaultdict(list)
        counts = diagnostics('probe', [
            'phase_step step=1 snes=3', 'phase_step step=2 snes=1',
            'full_schur_audit correction=1 valid=0 probe=holdout true_rel=1 schur_rel=-1',
            'full_schur_audit correction=4 valid=1 probe=residual true_rel=1e-13 schur_rel=0.25',
            'selective_refresh correction=2 kind=pressure fallback=1'], tables)
        self.assertEqual(len(tables['pressure']), 2)
        self.assertEqual(len(tables['pressure_summary']), 2)
        self.assertEqual(tables['pressure_summary'][1]['step'], '2')
        self.assertEqual(tables['pressure_summary'][1]['rms'], .25)
        self.assertEqual(counts, dict(event_pressure=1, event_fallback=1))
