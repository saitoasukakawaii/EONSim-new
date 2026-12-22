"""Deterministic report checks. The interaction test uses Node when available."""
import contextlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import selective_report as report


class TestReport(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.base = 'a'*64
        (self.root/'baseline.txt').write_text(self.base+'  base\n')

    def record(self, key, mode='prod', **values):
        m = dict(size='257',name=key,profile='257-base',ranks=128,reuse=480,steps=200,
                 placement='default',sha256=self.base,profile_sha256='d'*64,
                 wall_s=12,linear_s=6,assembly_s=2,ksp_solve_s=5,ksp=200,
                 snes=200,max_residual_ratio=.97,peak_rss_gib=34)
        m.update(values)
        raw = m
        if mode=='data':
            raw = dict(meta=m,steps=[dict(step=i+1,ksp=1) for i in range(m['steps'])])
        path = self.root/('257-'+key+'-'+mode+'.json')
        path.write_text(json.dumps(raw))
        return path

    def build(self):
        target = self.root/'index.html'
        with contextlib.redirect_stdout(io.StringIO()):
            report.build(self.root,self.root,target)
        page = target.read_text(encoding='utf8')
        return json.loads(page.split('id="payload">')[1].split('</script>')[0])

    def test_exclusions_and_diagnostic_scope(self):
        self.record('ok')
        self.record('missing','partial')
        self.record('missing','data')
        self.record('unsafe',max_residual_ratio=1.01)
        self.record('abort',exit=59)
        self.record('diag','data')
        self.record('ins','data')
        (self.root/'257-ins-levels.log').touch()
        self.record('test','data')
        (self.root/'257-test-probes.log').write_text(
            'trace_drift correction=18 probe=residual age=2 schur_rel=.05\n'
            'pressure_audit correction=18 probe=residual two_solve_rel=.04\n'
            'selective_refresh correction=18 kind=delta rank=2\n')
        x = self.build()
        self.assertEqual(x['excluded'],3)
        self.assertEqual({r['name']:r['source'] for r in x['runs']},
                         {'ok':'prod','diag':'diag','ins':'mg','test':'audit'})
        audit = next(r for r in x['runs'] if r['source']=='audit')
        self.assertEqual(audit['probes']['trace_drift'][0]['schur_rel'],.05)

    def test_interface_and_time(self):
        p = self.record('case',steps=2)
        (self.root/'257-case-sol.csv').write_text('accepted_dt\n0.1\n0.25\n')
        (self.root/'257-case.json').write_text('{"interface":{"velocity":{"max_abs":0.004}}}')
        (self.root/'257-case-force.json').write_text('{"normalized":0.03,"net_l2":1,"step":2}')
        r = report.read_run(p)
        self.assertAlmostEqual(r['duration'],.35)
        self.assertEqual(r['interface']['velocity'],.004)
        self.assertEqual(r['interface']['normalized'],.03)

    @unittest.skipUnless(shutil.which('node'),'Node required for interaction check')
    def test_selector_grouping(self):
        self.record('a',placement='compact')
        self.record('b',reuse=240)
        self.record('c',sha256='a'*63+'c')
        self.record('d',profile_sha256='e'*64)
        for i,v in enumerate((10,12,14)):
            self.record('ref'+str(i),wall_s=v)
        self.record('scale64',ranks=64)
        self.record('scale128',ranks=128)
        self.record('diag','data')
        self.build()
        # Only execute the freshly generated script in this temporary fixture.
        js = r"""
const assert = require('node:assert/strict'), fs=require('node:fs');
const page=fs.readFileSync('index.html','utf8');
const fields=Object.fromEntries([...page.matchAll(/\bid="([^"]+)"/g)].map(x=>[x[1],{value:''}]));
const document={getElementById:id=>fields[id]};
fields.payload.textContent=page.split('id="payload">')[1].split('</script>')[0];
const code=page.split('<script>')[1].split('</script>')[0];
const test=()=>{
  assert.equal(aa.sha,'a'.repeat(64));assert.equal(aa.placement,'default');
  assert.equal(aa.reuse,480);assert.equal(aa.n,3);assert.equal(aa.m.wall_s,12);
  assert.equal(aa.sd,2);assert.equal(aa.median,12);assert.equal(aa.source,'prod');
  assert.equal(pool.length,5);assert.equal(new Set(pool.map(label)).size,5);
  assert.equal(scaleSets[0].length,2);
  assert.match(fields.scaleBody.innerHTML,/polyline/);
  fields.window.value='diag-200'; fields.window.onchange();
  assert.equal(pool.length,1);assert.equal(aa.source,'diag');
  fields.window.value='prod-200'; fields.window.onchange();
  fields.candidate.value=String(pool.find(g=>g.reuse===240).id); fields.candidate.onchange();
  assert.equal(bb.reuse,240);
  for(const el of Object.values(fields))assert(!/undefined|NaN|Infinity/.test(el.innerHTML||''));
};
require('node:vm').runInNewContext(code+'\n('+test.toString()+')()', {document,fields,assert});
"""
        subprocess.run(['node','-e',js],cwd=self.root,check=True)


if __name__ == '__main__':
    unittest.main()
