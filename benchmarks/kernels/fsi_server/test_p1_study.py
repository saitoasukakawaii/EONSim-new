"""P1 frozen design, Schur diagnostics and incomplete ranking regression."""
import unittest
from collections import defaultdict

import p1_audit as audit
import p1_report as report
import p1_study as p


class P1Test(unittest.TestCase):
    def test_plan(self):
        design=p.plan()
        probes=p.audit_plan()
        self.assertEqual(len(design),136)
        self.assertEqual(sum(t['task'][3] for t in design),20570)
        self.assertEqual(len({t['trial'] for t in design+probes}),170)
        for g in p.GRID:
            for rep in range(4):
                runs=list(p.tasks(g,rep))
                self.assertEqual(len(runs),17)
                self.assertEqual({r[2] for r in runs},{p.code_for(a) for a in p.ARMS[g]})
                if rep<2:
                    self.assertEqual(runs[0][2],p.BASE)
                for _,stage,code,n,place,_ in runs:
                    self.assertEqual((n,place),(200 if rep else 5,p.LAYOUT))
                    x=p.profile(g,code,n,stage)
                    self.assertNotIn('-eon_pressure_live_audit',x)
                    self.assertEqual('-pc_outer_trace' in x,rep>0)
                    if code in (p.BASE,p.code_for('PackSolo')):
                        source=p.code_for(p.ORIGIN[g]) if code==p.BASE else code
                        self.assertEqual(x,p.w.profile(g,source,n,stage))
        for t in probes:
            g,stage,c,n,layout,rep=t['task']
            self.assertEqual((stage,n,layout,rep),('audit',200,p.LAYOUT,0))
            self.assertEqual(t['options']['-eon_pressure_live_audit'],'true')
            self.assertNotIn('-pc_outer_trace',t['options'])
            for k,v in p.profile(g,c,n,'smoke').items():
                if k!='-eon_ale_verify':
                    self.assertEqual(t['options'][k],v)

    def test_switches(self):
        for g in p.GRID:
            x=p.profile(g,p.code_for('Full'),200,'formal')
            for k in ('-fsi_coo_tiles','-eon_outer_spmv_tiles','-eon_icc_pair_tiles',
                      '-eon_pressure_output_monitor','-eon_ale_compact'):
                self.assertEqual(x[k],'true')
            self.assertEqual(x['-fieldsplit_mesh_pc_type'],'hypre')
            self.assertEqual(x['-eon_ale_drop_budget'],'0.015')
            base=p.profile(g,p.BASE,200,'formal')
            for name in ('Periodic','Delayed','Drift','Strict'):
                test=p.profile(g,p.code_for(name),200,'formal')
                self.assertTrue(all(test[k]==v for k,v in base.items()))
                self.assertTrue(all(k.startswith(('-eon_pressure_','-eon_refresh_'))
                                    for k in set(test)-set(base)))

    def test_probe(self):
        gate='linear_residual step=1 newton=1 requested_rtol=1e-9'
        prefix='live_schur age=0 generation=1 valid=1 status=ok reason=2 true_rel=1e-10 reference=1 seconds=1 '
        a=prefix+'probe=holdout source=0 correction=1 held_rel=2 refreshed_rel=2'
        b=prefix+'probe=output source=1 correction=2 held_rel=0.25 refreshed_rel=0.125'
        _,rec=audit.assess([gate,a,gate,b],1)
        self.assertEqual((rec['samples'],rec['improved'],rec['median_gap']),(1,1,.125))
        for bad in ('',b.replace('1e-10','1e-5'),b.replace('source=1','source=0'),
                    b.replace('valid=1','valid=0'),b.replace('0.25','nan')):
            with self.assertRaises(ValueError):
                audit.assess([gate,a,gate,bad],1)

    def test_early(self):
        gate='linear_residual step=2 newton=1 requested_rtol=1e-3 ksp_iterations=7'
        obs=('early_krylov initial=1 unit_defect=1.2 r1=0.9 r5=0.2 r10=-1 '
             't1=0.1 t5=0.5 t10=-1 post=0.01 local=0.2 wait=0.1 remote=0.1')
        data,metrics=audit.early([obs,gate])
        self.assertEqual(metrics['r10_count'],0)
        self.assertEqual(metrics['r5_count'],1)
        self.assertAlmostEqual(data[0]['rate5'],3.2188758249)
        for wrong in ('',obs.replace('r5=0.2','r5=nan'),obs.replace('r10=-1','r10=0')):
            with self.assertRaises(ValueError):
                audit.early([wrong,gate])

    def test_rank(self):
        files=defaultdict(list)
        for g in p.GRID:
            for code,cost in [('Base',100),('Drift',90),('Kernels',95),('KernelDrift',83),('Tri',50)]:
                for i in (1,2,3):
                    if code=='Tri' and i==3:
                        continue
                    r=dict.fromkeys(report.MEASURED+report.FIELDS,1.)
                    r.update(grid=g,status='passed',stage='formal',code=p.code_for(code),
                             wall_s=cost,repeat=i,placement=p.LAYOUT,max_primary_l2=1e-9)
                    files['trials'].append(r)
        winners=report.rank(files)
        self.assertEqual(len(files['ranking']),8)
        for g in p.GRID:
            self.assertEqual(winners[g]['code'],p.code_for('KernelDrift'))
            self.assertAlmostEqual(winners[g]['paired_saving_pct'],17.)
        self.assertTrue(all(c['median_interaction']==-2 for c in report.contrasts(files['trials'])
                            if c['metric']=='wall_s'))
        md=report.markdown(dict(planned=30,passed=28,failures=2),files['ranking'])
        columns=0
        for line in md.splitlines():
            if line.startswith('|'):
                if not columns:
                    columns=line.count('|')
                self.assertEqual(line.count('|'),columns)
            else:
                columns=0
        self.assertIn('KernelDrift',md)
        self.assertNotIn('M0N4Tri',md)
