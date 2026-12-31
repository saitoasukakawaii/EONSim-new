"""No Slurm or MPI calls. Validate frozen graph, gates and failure paths."""
from pathlib import Path
import json
import os
import tempfile
import unittest
from unittest import mock
from types import SimpleNamespace

import matrix_submit as submit
import matrix_report as report
from matrix_batch import schedule, label
from matrix_plan import JOBS,HOURS,GRID,CORE,PLACEMENT,manifest,spec,refresh,OBJECTS
from matrix_verify import affinity


class MatrixStudy(unittest.TestCase):
    def test_all_paths(self):
        cases=[]
        frozen=manifest()
        for i in range(1,11):
            batch=schedule(i,cases)
            self.assertTrue(batch)
            self.assertEqual(len(batch),len(set(map(label,batch))))
            for g,s,c,n,p,j in batch:
                o=spec(g,c,n,s)
                self.assertEqual(o['-ksp_rtol'],'1e-9')
                self.assertEqual(o['-ksp_atol'],'1e-12')
                self.assertLessEqual(n,200)
                self.assertLessEqual(PLACEMENT[p][0]*PLACEMENT[p][1],128)
                self.assertFalse(int(c[1]) in (2,4) and '-eon_outer_spmv' in o)
                cases.append(dict(grid=g,stage=s,code=c,placement=p,status='passed',wall_s=1.,steps=n,repeat=j))
        for g in GRID:
            trials=[r for r in cases if r['grid']==g]
            self.assertLessEqual(len(trials),frozen['plan'][g]['max_trials'])
            self.assertLessEqual(sum(r['steps'] for r in trials),frozen['plan'][g]['max_steps'])
            for c in CORE:
                self.assertEqual([r['repeat'] for r in trials if r['stage']=='formal' and r['code']==c
                                  and r['placement']=='P128'],[1,2,3])
        self.assertFalse(schedule(8,[]))
        with self.assertRaises(ValueError):
            spec('34','M0N0',201,'formal')

    def test_policies(self):
        for g in GRID:
            for n in (7,8,9):
                for r in range(6):
                    p=spec(g,'M5N%dR%d'%(n,r),200,'formal')
                    self.assertEqual(int(p['-nonlinear_forcing_strategy']),n)
                    self.assertEqual(p['-pc_trace_impedance'],'0.04' if g=='34' else '0.1')
            for key in OBJECTS:
                self.assertIn('-eon_'+key+'_max_age',refresh(g,5))
        self.assertEqual(refresh('257',0),{})
        self.assertNotEqual(refresh('34',4),refresh('257',4))

    def test_binding(self):
        info=dict(affinity={'mask.0':'Cpus_allowed_list: 0-1','mask.1':'Cpus_allowed_list: 64-65'})
        self.assertEqual(affinity(info,2,2),4)
        info['affinity']['mask.1']='Cpus_allowed_list: 1-2'
        with self.assertRaises(ValueError):
            affinity(info,2,2)

    def test_submission_and_partial_report(self):
        with tempfile.TemporaryDirectory() as tmp:
            start=Path.cwd()
            try:
                os.chdir(tmp)
                Path('manifest.json').write_text(json.dumps(manifest()))
                Path('snapshot.json').write_text(json.dumps(dict(batch=Path.cwd().name)))
                Path('source.sha256').write_text('mock')
                calls=[]
                def fake(cmd,**kw):
                    if calls:
                        self.assertIn('--dependency=afterany:'+str(len(calls)),cmd)
                    calls.append(cmd)
                    return SimpleNamespace(returncode=0,stdout=str(len(calls)).encode(),stderr=b'')
                receipt='\n'.join('%d|PENDING|128|debug|%s|%s-JOB%02d'%(i+1,'afterany:'+str(i) if i else '',
                                  Path.cwd().name,i) for i in range(len(JOBS)))
                with mock.patch.object(submit,'ROOT',Path.cwd()),mock.patch.dict(os.environ,{},clear=True),\
                     mock.patch('subprocess.check_call'),mock.patch('subprocess.run',side_effect=fake),\
                     mock.patch('subprocess.check_output',return_value=receipt.encode()) as check,\
                     mock.patch('builtins.print'):
                    self.assertEqual(submit.submit(),0)
                    self.assertEqual(check.call_count,1)
                    self.assertEqual(len(calls),len(JOBS))
                    self.assertEqual(len(calls),len(HOURS))
                    with self.assertRaises(FileExistsError):
                        submit.submit()
                    self.assertEqual(check.call_count,1)
                    with mock.patch.object(report,'ROOT',Path.cwd()):
                        report.report()
                    self.assertTrue(Path('report/report.html').is_file())
                    self.assertEqual(json.loads(Path('completion.json').read_text())['status'],'partial')
            finally:
                os.chdir(str(start))
