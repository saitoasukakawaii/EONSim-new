from collections import defaultdict
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import pack_report as report
import pack_study as study
from p0_study import split_profile


class PackStudy(unittest.TestCase):
    def test_plan(self):
        with TemporaryDirectory() as root:
            subprocess.run([sys.executable, '-B', str(Path(study.__file__).resolve()), 'plan'],
                           cwd=root, check=True)
            cases = json.loads((Path(root)/'p0-plan.json').read_text())
        self.assertEqual(cases, study.plan())
        self.assertEqual((len(cases), sum(r['task'][3] for r in cases)), (160, 24200))
        for grid in ('34', '257'):
            for rep in (0, 1):
                self.assertEqual(next(study.tasks(grid, rep))[2], study.BASE)
            profiles = set()
            for name in study.ARMS:
                group = [r for r in cases if r['task'][0] == grid and r['task'][2] == study.code_for(name)]
                self.assertEqual([r['task'][3] for r in group], [5, 200, 200, 200])
                self.assertEqual([r['task'][-1] for r in group], [0, 1, 2, 3])
                self.assertEqual(group[1]['options'], group[2]['options'])
                self.assertEqual(group[2]['options'], group[3]['options'])
                profiles.add(tuple(sorted(group[1]['options'].items())))
                for r in group:
                    g, stage, c, n, place, rep = r['task']
                    opt = r['options']
                    src = study.CONTROL if name == 'Opt' else study.BASE
                    ref = split_profile(g, src, n, stage, place)
                    if name in ('Opt', 'PackSolo'):
                        self.assertEqual(opt, ref)
                    for key in set(opt) | set(ref):
                        if opt.get(key) != ref.get(key):
                            self.assertTrue(key.startswith(('-eon_schur_velocity_', '-eon_icc_fold',
                                '-eon_outer_spmv_threads', '-fieldsplit_mesh_', '-eon_ale_')), key)
                    self.assertEqual('-eon_ale_verify' in opt, stage == 'smoke' and '-eon_ale_compact' in opt)
                    self.assertEqual(('-eon_schur_velocity_lump' in opt and '-eon_schur_velocity_defect' in opt), False)
                    if name != 'Opt':
                        self.assertEqual((place, opt['-fsi_threads'], opt['-eon_icc_threads']), ('P64T2', '2', '1'))
            self.assertEqual(len(profiles), len(study.ARMS))

    def test_execution_evidence(self):
        lines = ['linear_residual ksp_iterations=2 requested_rtol=1e-9 basis_used=2 predicted_norm=0.2 rhs_norm=1',
                 'outer_pack spmv_parallel_calls=3 residual_products=1 spmv_team=2',
                 'schur_velocity lump=0 defect=0.25',
                 'eon_icc rank=0 solid=1 fold=1 probe_relative=1e-13',
                 'ale_compact generation=1 before=1000 after=750 check=2e-16']
        good = study.evidence(lines, 'JointDefect', False)
        self.assertEqual((good['parallel_products'], good['ale_removed_pct']), (3, 25.))
        for i in range(len(lines)):
            with self.assertRaises(ValueError):
                study.evidence(lines[:i]+lines[i+1:], 'JointDefect', False)
        for a, b in (('team=2', 'team=1'), ('fold=1', 'fold=0'), ('defect=0.25', 'defect=0.1'),
                     ('check=2e-16', 'check=-1'), ('calls=3', 'calls=2')):
            with self.assertRaises(ValueError):
                study.evidence([x.replace(a, b) for x in lines], 'JointDefect', False)

    def test_pairs(self):
        tables = defaultdict(list)
        for code, elapsed in ((study.CONTROL, [1, 1, 1]), (study.BASE, [10, 12, 14]),
                              ('M0N4Fold', [8, 10, 12]), ('M0N4Spmv2', [1, 2])):
            for i, value in enumerate(elapsed, 1):
                row = dict.fromkeys(report.MEASURED+report.FIELDS, 1)
                row.update(grid='34', stage='formal', placement=study.placement(code[4:]), code=code,
                           repeat=i, status='passed', wall_s=value, max_primary_l2=1.e-12)
                tables['trials'].append(row)
        winner = report.rank(tables)['34']
        self.assertEqual(len(tables['ranking']), 3)
        self.assertEqual(winner['code'], 'M0N4Fold')
        self.assertAlmostEqual(winner['paired_saving_pct'], 100./6)
        self.assertIn('M0N4Fold', report.markdown(dict(planned=11, passed=11, failures=0), tables['ranking']))


if __name__ == '__main__':
    unittest.main()
