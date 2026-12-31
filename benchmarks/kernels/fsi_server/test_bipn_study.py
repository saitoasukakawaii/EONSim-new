import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
from collections import defaultdict
from tempfile import TemporaryDirectory
import unittest

import bipn_report as report
import bipn_study as study
from matrix_report import timing
from p0_study import split_profile


class BipnStudy(unittest.TestCase):
    def test_frozen_windows(self):
        with TemporaryDirectory() as root:
            subprocess.run([sys.executable, '-B', str(Path(study.__file__).resolve()), 'plan'],
                           cwd=root, check=True)
            cases = json.loads((Path(root)/'p0-plan.json').read_text())
        self.assertEqual(cases, study.plan())
        self.assertEqual((len(cases), sum(r['task'][3] for r in cases)), (136, 20570))
        for grid in ('34', '257'):
            for rep in (0, 1):
                self.assertEqual(next(study.tasks(grid, rep))[2], study.REFERENCE)
            for name in study.ARMS:
                group = [r for r in cases if r['task'][0] == grid and r['task'][2] == study.code_for(name)]
                self.assertEqual([r['task'][3] for r in group], [5, 200, 200, 200])
                self.assertEqual([r['task'][-1] for r in group], [0, 1, 2, 3])
                self.assertEqual(group[1]['options'], group[2]['options'])
                self.assertEqual(group[2]['options'], group[3]['options'])
                for r in group:
                    g, stage, c, n, place, rep = r['task']
                    opt = r['options']
                    self.assertEqual(opt['-fsi_matnest'], c[1])
                    self.assertEqual(opt['-eon_outer'], 'true')
                    self.assertEqual(opt['-nonlinear_krylov_history'], '4')
                    self.assertEqual(opt['-nonlinear_true_residual'], 'true')
                    self.assertEqual((opt['-ksp_rtol'], opt['-ksp_atol']), ('1e-9', '1e-12'))
                    self.assertEqual('-eon_bipn_check' in opt,
                                     stage == 'smoke' and opt.get('-eon_bipn_fuse') == 'true')
                    if name in ('Opt', 'PackSolo', 'PackSoloVec'):
                        self.assertEqual(opt, split_profile(g, c, n, stage, place))
                    if name != 'Opt':
                        self.assertEqual((place, opt['-fsi_threads'], opt['-eon_icc_threads']), ('P64T2', '2', '1'))
        arms = [study.profile('34', 'M5N4NestBi'+s, 200, 'formal') for s in ('Plain', 'Batch', '')]
        for first, second, key in zip(arms, arms[1:], ('-eon_bipn_batch', '-eon_bipn_fuse')):
            self.assertEqual({k for k in first if first[k] != second[k]}, {key})

    def test_dispatch(self):
        gate = ('linear_residual ksp_iterations=2 requested_rtol=1e-9 basis_used=2 '
                'predicted_norm=0.2 rhs_norm=1')
        triple = ('bipn mode=3 batch=1 fuse=1 steps=2 fused=2 dropped=0 '
                  'retained=6 reductions=4 fallback=0 triples=2')
        log = ['solver_report bipn_history=2 bipn_extensions=2 bipn_columns=4 fused_h6=1', gate, triple]
        good = study.evidence(log, 'NestTriJoint', True)
        self.assertEqual((good['bipn_retained'], good['prediction_ratio']), (6, .2))
        for bad in (log[:-1], log[:2]+[triple.replace('fused=2', 'fused=0')],
                    log[:2]+[triple.replace('triples=2', 'triples=0')],
                    [log[0].replace('h6=1', 'h6=0'), gate, triple]):
            with self.assertRaises(ValueError):
                study.evidence(bad, 'NestTriJoint', True)
        with self.assertRaises(ValueError):
            study.evidence(log, 'PackSolo', True)

    def test_zip_timing(self):
        with TemporaryDirectory() as root:
            for rank in (0, 1):
                raw = ('outer_trace spmv=1.1 dot=0 update=0 scale=0 norm=0 reduce=2 spmv_calls=12\n'
                       'block_trace prefix=- role=PCApply inclusive=3 self=.5 calls=7\n')
                if rank:
                    with gzip.open(str(Path(root)/'rank.1.log.gz'), 'wt') as f:
                        f.write(raw)
                else:
                    (Path(root)/'rank.0.log').write_text(raw)
            rows = defaultdict(list)
            timing(rows, Path(root), dict(ranks=2, trial='replay', stage='formal'))
            fields = {r['metric']: r for r in rows['krylov'] + rows['blocks']}
            self.assertEqual(fields['-.PCApply']['sampled_ranks'], 2)
            self.assertEqual(fields['-.PCApply']['max_calls'], 7)
            self.assertEqual(fields['outer_spmv']['max_calls'], 12)

    def test_paired_ranking(self):
        tables = defaultdict(list)
        for code, elapsed in ((study.REFERENCE, [1, 1, 1]), (study.BASE, [10, 12, 14]),
                              ('M5N4NestBi', [8, 10, 12]), ('M0N4Tri', [1, 2])):
            for i, value in enumerate(elapsed, 1):
                row = dict.fromkeys(report.MEASURED+report.FIELDS, 1)
                row.update(grid='34', stage='formal', placement=study.placement(code[4:]), code=code,
                           repeat=i, status='passed', wall_s=value, max_primary_l2=1.e-12)
                tables['trials'].append(row)
        winner = report.rank(tables)['34']
        self.assertEqual(len(tables['ranking']), 3)
        self.assertEqual(winner['code'], 'M5N4NestBi')
        self.assertAlmostEqual(winner['paired_saving_pct'], 100./6)
        self.assertIn('M5N4NestBi', report.markdown(dict(planned=11, passed=11, failures=0), tables['ranking']))


if __name__ == '__main__':
    unittest.main()
