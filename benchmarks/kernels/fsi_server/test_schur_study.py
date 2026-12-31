import unittest
import subprocess
import sys
import tempfile
import json
from pathlib import Path
from collections import defaultdict

import pack_study
import schur_report as report
import schur_study as study


class TrialTests(unittest.TestCase):
    def test_plan_command(self):
        with tempfile.TemporaryDirectory() as work:
            subprocess.check_call([sys.executable, '-B', str(Path(study.__file__).resolve()), 'plan'], cwd=work)
            self.assertEqual(study.plan(), json.loads((Path(work)/'p0-plan.json').read_text()))

    def test_profiles(self):
        items = study.plan()
        self.assertEqual((len(items), sum(t['task'][3] for t in items)), (160, 24200))
        for g in ('34', '257'):
            runs = [r for r in items if r['task'][0] == g]
            signatures = set()
            for name in study.ARMS:
                group = [r for r in runs if r['task'][2] == study.code_for(name)]
                self.assertEqual([r['task'][5] for r in group], [0, 1, 2, 3])
                self.assertEqual([r['task'][3] for r in group], [5, 200, 200, 200])
                self.assertEqual(len({tuple(sorted(t['options'].items())) for t in group[1:]}), 1)
                signatures.add(tuple(sorted(group[1]['options'].items())))
                for r in group:
                    _, stage, code, n, place, _ = r['task']
                    opts = r['options']
                    self.assertEqual(place, 'P64T2')
                    ref = pack_study.profile(g, study.BASE, n, stage)
                    self.assertTrue(all(opts[k] == v for k, v in ref.items()))
                    if name in ('PackSolo', 'Lump25', 'Defect50'):
                        self.assertEqual(opts, pack_study.profile(g, code, n, stage))
            self.assertEqual(len(signatures), len(study.ARMS))

    def test_replay(self):
        lines = ['linear_residual ksp_iterations=2 requested_rtol=1e-9 basis_used=6 active_history=6 predicted_norm=0.2 rhs_norm=1',
                 'outer_pack spmv_parallel_calls=0 residual_products=1 spmv_team=1 paired=1 initial_pairs=3',
                 'schur_velocity lump=0.25 defect=0.5',
                 'schur_lump adjusted=2 total=4',
                 'schur_adaptive theta=0.125 omega=0.25',
                 'schur_sweep order=2 omega=0.25 sweeps=2',
                 'vms_packets interior=1500 lanes=4',
                 'eon_icc rank=0 solid=1 fold=0 probe_relative=1e-13']
        self.assertEqual(study.evidence(lines, 'Auto2H6Fast', True)['sweeps'], 2)
        for i in range(len(lines)):
            with self.assertRaises(ValueError):
                study.evidence(lines[:i]+lines[i+1:], 'Auto2H6Fast', True)
        for old, new in [('theta=0.125', 'theta=0.12'), ('sweeps=2', 'sweeps=1'),
                         ('basis_used=6', 'basis_used=4'), ('paired=1', 'paired=0')]:
            with self.assertRaises(ValueError):
                study.evidence([s.replace(old, new) for s in lines], 'Auto2H6Fast', True)

    def test_ranking(self):
        files = defaultdict(list)
        for name, seconds in [('PackSolo', (10, 12, 14)), ('Auto2', (12, 9, 11)), ('Vms', (1, 2))]:
            for i, elapsed in enumerate(seconds, 1):
                rec = dict.fromkeys(report.MEASURED+report.FIELDS, 1)
                rec.update(repeat=i, status='passed', stage='formal', code=study.code_for(name), wall_s=elapsed,
                           max_primary_l2=1.e-12, grid='34', placement='P64T2')
                files['trials'].append(rec)
        self.assertEqual(report.rank(files)['34']['code'], 'M0N4Auto2')
        self.assertEqual(len(files['ranking']), 2)
        self.assertIn('M0N4Auto2', report.markdown(dict(planned=7, passed=7, failures=0), files['ranking']))
