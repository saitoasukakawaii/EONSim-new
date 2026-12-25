import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from multiprocessing.pool import ThreadPool

from p0_study import plan,pairs,profile,BITS
from fast_validate import _force
import series

class P0(unittest.TestCase):
    def test_split(self):
        p=plan(True)
        self.assertEqual(len(p),104)
        self.assertEqual(sum(w['task'][3] for w in p),15730)
        for item in p:
            g,stage,code,n,place,rep=item['task']
            base=profile(g,'M0N4Opt',n,stage)
            opts=item['options']
            changed={k for k in set(base)|set(opts) if opts.get(k)!=base.get(k)}
            self.assertFalse(changed-{'-eon_fsi_accel','-eon_icc_threads','-eon_icc_pair','-fsi_threads'})
            mask=int(opts['-eon_fsi_accel'])
            self.assertEqual(mask,1283+(12288 if 'Pack' in code else 0)+(34816 if 'Vec' in code else 0))
            self.assertEqual(opts.get('-eon_icc_pair')=='true','Pair' in code)
            self.assertEqual(opts.get('-fsi_threads')=='2','Solo' in code)
            self.assertEqual(int(opts.get('-eon_icc_threads',1)),1 if place=='P64' or 'Solo' in code else 2)
        for g in ('34','257'):
            runs=[w['task'] for w in p if w['task'][0]==g and w['task'][1]=='formal']
            self.assertEqual(runs[0][2:5],['M0N4Opt',200,'P64'])
            for rep in (1,2,3):
                self.assertEqual(len({(w[2],w[4]) for w in runs if w[5]==rep}),13)

    def test_design(self):
        p=plan()
        self.assertEqual(len(p),80)
        self.assertEqual(sum(w['task'][3] for w in p),10645)
        for g in ('34','257'):
            for c,place in pairs(g):
                trials=[r for r in p if r['task'][0]==g and r['task'][2]==c and r['task'][4]==place]
                self.assertEqual([r['task'][3] for r in trials if r['task'][1]=='formal'],[200]*3)
                self.assertEqual(trials[0]['task'][1],'smoke')
                for r in trials:
                    self.assertEqual(r['options']['-nonlinear_krylov_history'],'4')
                    self.assertEqual(r['options']['-ksp_rtol'],'1e-9')
                    self.assertEqual(r['options']['-ksp_atol'],'1e-12')

    def test_switches(self):
        for g in ('34','257'):
            opt=profile(g,'M0N4Opt',40,'short')
            for code,mask in BITS.items():
                opts=profile(g,'M0N4'+code,40,'short')
                self.assertEqual(int(opts.pop('-eon_fsi_accel')),1283|mask)
                self.assertEqual(opts,{k:v for k,v in opt.items() if k!='-eon_fsi_accel'})
        self.assertEqual(profile('257','M0N4All',200,'formal')['-fieldsplit_mesh_pc_hypre_boomeramg_max_levels'],'4')

    def test_ordered_terms(self):
        with TemporaryDirectory() as d, ThreadPool(3) as pool:
            root=Path(d)
            files=[root/('sol_power_step5_rank%d_terms.csv'%r) for r in range(3)]
            for f,a in zip(files,['1e16','-1e16','1']):
                f.write_text('node,component,fluid_residual,solid_residual\n5,1,'+a+',2\n')
            self.assertEqual(series.interface_load(root,5,3),_force(pool,root,5,3,None,{}))
            files[-1].write_text('node,component,fluid_residual,solid_residual\n4,4,1,0\n')
            with self.assertRaises(ValueError): _force(pool,root,5,3,None,{})
            files[-1].unlink()
            with self.assertRaises(ValueError): _force(pool,root,5,3,None,{})

if __name__=='__main__':
    unittest.main()
