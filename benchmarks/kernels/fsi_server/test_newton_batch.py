import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import newton_batch as batch
from newton_report import results


class NewtonTests(unittest.TestCase):
    def lines(self):
        return ['phase_step initial_norm=1 residual=0 step=1 attempts=1 time=.002 dt=.002 snes=2 ksp=1',
                'trace_setup refresh=1 nest=0 split_seconds=0 coupling_seconds=0',
                'solver_report ksp=eon_arnoldi domain_rejections=0 krylov_spmm=1 snes_reason=2 ksp_reason=2 pc_rebuild_retries=0 dofs=299930 krylov_history=4 krylov_retain_on_refresh=1']+[
                'field_residual name='+f+' accepted=1 rms=0 limit=1 constraint_max=0 constraint_limit=1'
                for f in ('pressure','velocity','structure','mesh')]+[
                'outer_pack prepare_seconds=0 packed=1','outer_pack prepare_seconds=0 packed=1',
                'correction_time step=1 newton=1 pc_attempt=1',
                'correction_time step=1 newton=2 pc_attempt=1',
                'linear_residual step=1 newton=1 attempt=1 pc_attempt=1 ksp_reason=2 ksp_iterations=1 '
                'history=4 forcing=1 guard=1 staged=0 A=mpiaij P=mpiaij rhs_norm=1 norm=.0005 '
                'requested_rtol=.001 requested_atol=1e-12 limit=.001 fixed_ratio=500000 ratio=.5',
                'linear_residual step=1 newton=2 attempt=1 pc_attempt=1 ksp_reason=2 ksp_iterations=0 '
                'history=4 forcing=1 guard=1 staged=0 A=mpiaij P=mpiaij rhs_norm=0 norm=0 '
                'requested_rtol=1e-9 requested_atol=1e-12 limit=1e-12 fixed_ratio=0 ratio=0']

    def test_replay(self):
        log=self.lines()
        r=batch.replay(log,'34','M0N4',1)
        self.assertEqual((r['over_fixed'],r['exploratory']),(1,False))
        for bad in (log[:-1],log+['Option left: name:-x'],log[:-1]+[log[-1].replace('attempt=1','attempt=2')],
                    log[:-1]+[log[-1].replace('norm=0 ','norm=nan ')]):
            with self.assertRaises(ValueError):
                batch.replay(bad,'34','M0N4',1)
        log[-1]=log[-1].replace('rhs_norm=0','rhs_norm=.5').replace('rtol=1e-9','rtol=.01').replace('limit=1e-12','limit=.005')
        self.assertTrue(batch.replay(log,'34','M0N4',1)['exploratory'])

    def test_profiles(self):
        for g in batch.GRIDS:
            for code in batch.CODES:
                opts=batch.profile(g,code,False,200)
                if code[-1] in '12':
                    self.assertFalse(any('krylov_' in k for k in opts))
                if code[1]=='2':
                    self.assertFalse({'-nonlinear_krylov_spmm','-eon_outer_spmv'} & set(opts))
                self.assertNotIn('-snes_ksp_ew',opts)
                self.assertEqual(opts['-ksp_rtol'],'1e-9')
        with self.assertRaises(ValueError):
            batch.profile('34','M0N0',False,201)

    def test_maximum_and_separate_ranking(self):
        class Dry(batch.Batch):
            def trial(self,g,stage,code,n,ref=None,repeat=0,skip=None):
                assert not skip and 0<n<=200
                d=dict(grid=g,stage=stage,code=code,steps=n,repeat=repeat,protocol=batch.protocol(code),
                       trial='%s-%s-%d-%s'%(g,stage,repeat,code),status='passed',over_fixed=0,
                       wall_s=1.,peak_fixed=.2)
                self.log.append(d)
                return d
        with TemporaryDirectory() as d:
            driver=Dry(Path(d),'unused',0)
            for grid in batch.GRIDS:
                driver.grid(grid)
            self.assertEqual(len(driver.log),58)
            ranking,_,_=results(driver.log)
            self.assertEqual([len(ranking[k]) for k in ('fixed','ew2')],[4,2])
            batch.finish(Path(d),driver.log,batch.atomic,batch.save)
            self.assertIn('ranking',json.loads((Path(d)/'report/summary.json').read_text()))
            driver.log[17]['status']='failed'
            self.assertLess(sum(map(len,results(driver.log)[0].values())),6)

    def test_orders(self):
        self.assertEqual(batch.interleave(['a']),[['a']])
        self.assertEqual([''.join(x) for x in batch.interleave(list('ab'))],['ab','ba','ab'])
        self.assertEqual([''.join(x) for x in batch.interleave(list('abc'))],['abc','bca','cab'])


if __name__=='__main__':
    unittest.main()
