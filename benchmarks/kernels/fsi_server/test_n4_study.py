"""Local contract tests, no calls to a real scheduler."""
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest import mock

import matrix_submit
import matrix_report
from matrix_batch import label
from n4_plan import JOBS,GRID,PLACEMENT,schedule,manifest,pairs,spec
import n4_report

class N4Study(unittest.TestCase):
    def test_independence(self):
        work=[schedule(j) for j in range(1,5)]
        self.assertEqual(len(set(label(w) for batch in work for w in batch)),sum(map(len,work)))
        seen={}
        for j,batch in enumerate(work):
            refs=set()
            for g,stage,c,n,p,r in batch:
                self.assertLessEqual(n,200)
                self.assertEqual(128,PLACEMENT[p][0]*PLACEMENT[p][1])
                if (g,n) not in refs:
                    self.assertNotIn((g,n),seen)
                    self.assertEqual((c,p),('M0N0','P128'))
                    self.assertNotEqual(stage,'diagnostic')
                    refs.add((g,n))
                    seen[g,n]=j
                if stage=='formal':
                    self.assertEqual(n,200)
                    self.assertIn((g,'smoke',c,5,p,0),batch)
                    self.assertEqual(spec(g,c,n,stage)['-pc_outer_trace'],'true')
        for g in GRID:
            for c,p in pairs(g):
                self.assertEqual(sorted(w[-1] for batch in work for w in batch
                         if w[:5]==(g,'formal',c,200,p)),[1,2,3])
            for ca,cb in [('M5N4Fuse','M5N4NoLower'),('M5N9R5','M5N9R5NoLower')]:
                a,b=(spec(g,c,200,'formal') for c in (ca,cb))
                self.assertEqual(int(a.pop('-eon_fsi_accel'))^int(b.pop('-eon_fsi_accel')),16)
                self.assertEqual(a,b)
        with self.assertRaises(ValueError):spec('34','M0N4',201,'formal')

    def test_submission_graph(self):
        with TemporaryDirectory() as temp:
            start=Path.cwd()
            try:
                os.chdir(temp)
                Path('manifest.json').write_text(json.dumps(manifest()))
                Path('snapshot.json').write_text(json.dumps(dict(batch=Path.cwd().name)))
                Path('source.sha256').write_text('mock')
                calls=[]
                expected=[None,'100','100','100','100','101:102:103:104']
                def fake(cmd,**kw):
                    idx=len(calls)
                    deps=[s for s in cmd if s.startswith('--dependency=')]
                    self.assertEqual(deps,['--dependency=afterany:'+expected[idx]] if idx else [])
                    self.assertEqual(cmd[-1],'n4')
                    calls.append(cmd)
                    return SimpleNamespace(returncode=0,stdout=str(idx+100).encode(),stderr=b'')
                receipt='\n'.join('%d|PENDING|128|debug|%s|%s-JOB%02d'%(100+i,
                    ','.join('afterany:'+k+'(unfulfilled)' for k in v.split(':')) if v else '(null)',
                    Path.cwd().name,i) for i,v in enumerate(expected))
                with mock.patch.object(matrix_submit,'ROOT',Path.cwd()),mock.patch.dict(os.environ,{},clear=True),\
                     mock.patch('subprocess.check_call'),mock.patch('subprocess.run',side_effect=fake),\
                     mock.patch('subprocess.check_output',return_value=receipt.encode()) as check,\
                     mock.patch('builtins.print'):
                    self.assertEqual(matrix_submit.submit(n4=True),0)
                    self.assertEqual(check.call_count,1)
                    self.assertEqual(len(calls),len(JOBS))
                    with self.assertRaises(FileExistsError):matrix_submit.submit(n4=True)
                    self.assertEqual(len(calls),len(JOBS))
                    with mock.patch.object(matrix_report,'ROOT',Path.cwd()):
                        matrix_report.report(n4=True)
                    self.assertEqual(json.loads(Path('completion.json').read_text())['status'],'partial')
            finally:os.chdir(str(start))

    def test_paired_metrics(self):
        f=dict(statistics=[],blocks=[],krylov=[],accuracy=[],contrasts=[],ranking=[])
        groups={}
        for c,w in [('M0N4',4.),('M0N4Opt',3.)]:
            head=dict(grid='257',code=c,placement='P64T2',protocol='ew2')
            f['statistics'].append(dict(head,metric='wall_s',median=w,minimum=w,maximum=w))
            records=[]
            for j in (1,2,3):
                t=c+str(j)
                records.append(dict(trial=t,repeat=j,jacobian_s=1,element_s=2,pss_gib=7,
                                  cpu_fraction=.75,residual_reuses=200))
                f['blocks'].append(dict(trial=t,scope='formal',metric='ale',max_s=j))
                f['accuracy'].append(dict(trial=t,metric='/interface/velocity',relative_l2=1.e-9))
            groups[('257','ew2',c,'P64T2')]=records
        n4_report.compare(groups,f)
        self.assertEqual(next(r['saved'] for r in f['contrasts'] if r['metric']=='wall_s'),1.)
        self.assertEqual(next(r['median'] for r in f['statistics'] if r['metric']=='block/ale'),2.)
