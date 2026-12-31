"""Fast tests for the frozen W1 design, estimator and ranking."""
import unittest
from collections import defaultdict
import pack_study as pack
import w1_study as w
import w1_audit as audit
import w1_report as report


class W1Test(unittest.TestCase):
    def test_design(self):
        items = w.plan()
        self.assertEqual(len(items),128)
        self.assertEqual(sum(x['task'][3] for x in items),19360)
        for g in w.GRID:
            for rep in range(4):
                group = list(w.tasks(g,rep))
                self.assertEqual({t[2] for t in group},{w.code_for(a) for a in w.ARMS})
                self.assertEqual(group[0][2] if rep<2 else group[-1][2] if rep==2 else group[8][2],w.BASE)
                for _,stage,code,n,layout,_ in group:
                    base = pack.profile(g,w.BASE,n,stage)
                    opts = w.profile(g,code,n,stage)
                    self.assertEqual((n,layout),(200 if rep else 5,w.LAYOUT))
                    self.assertNotIn('-eon_joint_audit',opts)
                    self.assertTrue(all(opts[k]==v for k,v in base.items()))
                    if code == w.BASE:
                        self.assertEqual(opts,base)
                    if code == w.code_for('V'):
                        name = 'Defect50' if g=='34' else 'Lump25'
                        self.assertEqual(opts,pack.profile(g,w.code_for(name),n,stage))
                    if code.endswith('VW2Adaptive'):
                        self.assertEqual(opts['-eon_solid_coarse_adaptive'],'true')
                        self.assertEqual(opts['-eon_schur_wall_steps'],'2')
                        self.assertIn('-eon_schur_velocity_'+('defect' if g=='34' else 'lump'),opts)
        for item in audit.plan():
            self.assertEqual(item['task'][1:4],['audit','M0N4Audit',200])
            self.assertNotIn('-pc_outer_trace',item['options'])
            self.assertIn('-eon_joint_audit',item['options'])

    def test_audit(self):
        for grid in w.GRID:
            v = 'defect' if grid=='34' else 'lump'
            ref = 'joint_reference correction={} probe={} source_correction={} scaled=1 velocity='+v
            lines = [ref.format(1,'holdout',0)+' valid=0 status=diverged',
                     ref.format(4,'output',3)+' valid=1 status=ok reason=2 true_rel=1e-9 reference=.01 held_rel=1.1']
            for name in w.METHODS:
                t,d,s,a = w.settings(grid,name)[:4]
                e = 1 if name=='PackSolo' else .5
                lines.append(('joint_schur correction=4 probe=output method={} valid=1 schur_rel={} '
                              'gain={} velocity_weight={} wall_steps={} wall_weight={} omega=0.4').format(
                              name,e,1-e*e,t+d,s,a))
            scores = audit.assess(lines,3,grid)[2]
            self.assertEqual((scores['invalid'],scores['valid_outputs']),(1,1))
            self.assertEqual(scores['scores'][-1]['median_gain'],.75)
            for bad in (lines[:-1], lines+[lines[-1]], [r.replace('1e-9','1e-6') for r in lines],
                        [r.replace('gain=0.75','gain=-0.75') for r in lines]):
                with self.assertRaises(ValueError):
                    audit.assess(bad,3,grid)

    def test_ranking(self):
        files = defaultdict(list)
        for name,times in [('PackSolo',[10,20,30]),('VW1',[8,19,31]),('W4',[1,2])]:
            for i,time in enumerate(times,1):
                r = dict.fromkeys(report.MEASURED+report.FIELDS+['max_primary_l2'],1.)
                r.update(grid='34',code=w.code_for(name),repeat=i,stage='formal',wall_s=time,
                         placement=w.LAYOUT,status='passed')
                files['trials'].append(r)
        top = report.rank(files)
        self.assertEqual(len(files['ranking']),2)
        self.assertEqual(top['34']['code'],w.code_for('VW1'))
        self.assertAlmostEqual(top['34']['paired_saving_pct'],5.)
        self.assertIn('VW1',report.markdown(dict(planned=8,passed=8,failures=0),files['ranking']))

    def test_matched_interactions(self):
        rs = [dict(grid='34',code=w.code_for(name),repeat=i,stage='formal',status='passed',
                   **dict.fromkeys(report.MEASURED, value+i))
              for name,value in [('PackSolo',100),('V',96),('W1',97),('VW1',91)] for i in range(1,4)]
        x = report.contrasts(rs)
        self.assertEqual(x[0]['median_interaction'],-2)
        self.assertEqual(x[0]['added_to_a'],-5)
        self.assertEqual(report.contrasts(rs[:-1]),[])
