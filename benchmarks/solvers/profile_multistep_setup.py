"""SOLVER-02: fixed fluid/elastic FSI, solver_report only, first/later step statistics."""

# Support direct execution and the historical scripts/ import entrypoints.
import sys as _sys
from pathlib import Path as _Path
_REPOSITORY_ROOT = _Path(__file__).resolve().parents[2]
if str(_REPOSITORY_ROOT / 'scripts') not in _sys.path:
    _sys.path.insert(0, str(_REPOSITORY_ROOT / 'scripts'))

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import statistics
import subprocess
import time
from benchmark_nonlinear_setup import fields, ROOT
from profile_schur_mesh import PHASES, fields as owned_fields, delta, integer, measurement

TIMERS = ['setup_seconds', 'schur_setup_seconds', 'solve_seconds', 'assembly_seconds',
          'ghost_seconds', 'linear_seconds', 'finalize_seconds', 'rss_max_bytes'] + list(PHASES)


def parse(text, marker):
    reports = [dict(re.findall(r'(\w+)=([^\s]+)', line)) for line in text.splitlines() if line.startswith('solver_report ')]
    steps = [dict(re.findall(r'(\w+)=([^\s]+)', line)) for line in text.splitlines() if line.startswith(marker+'=')]
    if len(reports) != 10 or len(steps) != 10 or [integer(s, marker, 1) for s in steps] != list(range(1,11)):
        raise RuntimeError('Expected exactly 10 accepted steps/reports; investigate retries or missing output')
    # Counts alone cannot associate a report with its accepted step.
    events = ['report' if line.startswith('solver_report ') else 'step'
              for line in text.splitlines()
              if line.startswith('solver_report ') or line.startswith(marker+'=')]
    if events != ['report', 'step'] * 10:
        raise RuntimeError('Expected a solver report before each accepted step')
    for report, step in zip(reports, steps):
        if integer(report, 'domain_rejections') != 0:
            raise RuntimeError('Rejected evaluation')
        for key in TIMERS:
            report[key] = measurement(report, key)
        for key in ('snes_reason', 'ksp_reason'):
            report[key] = integer(report, key, 1)
        report['linear_iterations'] = integer(report, 'linear_iterations')
        report.update(step=integer(step, marker, 1), residual=measurement(step, 'residual'),
                      snes_iterations=integer(step, 'snes_iterations'))
        if any(report[k] > report['assembly_seconds']*1.0001+1e-9 for k in PHASES):
            raise RuntimeError('Phase exceeds enclosing assembly time')
    return reports


def verify_solid_outputs(work, ranks_list):
    """Validate the separate elastic FSI solid output, including repeat and rank agreement."""
    baseline=None
    checks=[]
    for ranks in ranks_list:
        repeat_reference=None
        for repeat in range(3):
            output=work/f'elastic-r{ranks}-n{repeat}_solid.vtu'
            current=owned_fields(output,ranks)
            if baseline is None:baseline=current
            if repeat_reference is None:repeat_reference=current
            checks.append(dict(ranks=ranks,repeat=repeat,rank_delta=delta(baseline,current),
                               repeat_delta=delta(repeat_reference,current)))
    return checks


def detailed_statistics(runs):
    def stats(values):
        return dict(median=statistics.median(values),minimum=min(values),maximum=max(values))
    per_run=[dict(case=r['case'],ranks=r['ranks'],repeat=r['repeat'],
                  metrics={k:stats([s[k] for s in r['steps']]) for k in TIMERS}) for r in runs]
    per_step=[]
    for case,ranks in sorted({(r['case'],r['ranks']) for r in runs}):
        group=[r for r in runs if r['case']==case and r['ranks']==ranks]
        for step in range(10):
            per_step.append(dict(case=case,ranks=ranks,step=step+1,
                                 metrics={k:stats([r['steps'][step][k] for r in group]) for k in TIMERS}))
    return dict(per_run=per_run,per_step=per_step)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--executable', type=Path, required=True)
    ap.add_argument('--mpiexec', required=True)
    ap.add_argument('--work', type=Path, required=True)
    ap.add_argument('--ranks', type=int, nargs='+', default=[1,2,4])
    a=ap.parse_args()
    if a.ranks != sorted(set(a.ranks)) or not a.ranks or a.ranks[0] != 1 or any(r not in (1,2,4) for r in a.ranks):
        ap.error('Use an ascending unique subset of 1/2/4 beginning with 1')
    exe=a.executable.resolve(); work=a.work.resolve(); work.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
    runs=[]; commands=[]
    def run(cmd, log):
        commands.append(cmd); start=time.perf_counter()
        with log.open('w') as f: subprocess.run(cmd,cwd=ROOT,env=env,stdout=f,stderr=subprocess.STDOUT,check=True,timeout=180)
        return time.perf_counter()-start,log.read_text()
    cases={}
    for name,relative,marker in [('fluid','cases/fluid/transient.yaml','fluid_step'),('elastic','cases/fsi/elastic.yaml','fsi_step')]:
        case=ROOT/relative;cases[name]=dict(path=relative,sha256=hashlib.sha256(case.read_bytes()).hexdigest(),yaml=case.read_text())
        rank_reference=None
        for ranks in a.ranks:
            part=work/f'{name}-part{ranks}'
            run([str(exe),'-case',str(case),'-prepare',str(part),'-parts',str(ranks)],work/f'{name}-prepare{ranks}.log')
            reference=None
            for repeat in range(3):
                stem=f'{name}-r{ranks}-n{repeat}';output=work/(stem+'.vtu')
                cmd=[a.mpiexec,'-n',str(ranks),str(exe),'-case',str(case),'-partition',str(part),'-output',str(output),'-solver_report']
                wall,text=run(cmd,work/(stem+'.log'));steps=parse(text,marker);current=fields(output)
                physical=owned_fields(output,ranks)
                if rank_reference is None:rank_reference=physical
                rank_delta=delta(rank_reference,physical)
                if reference is None:reference=current
                if len(reference)!=len(current) or any(abs(x-y)>1e-10*(1+abs(y)) for x,y in zip(current,reference)):raise RuntimeError('Repeated output differs')
                runs.append(dict(case=name,ranks=ranks,repeat=repeat,wall_seconds=wall,steps=steps,rank_delta=rank_delta,max_delta=max(abs(x-y) for x,y in zip(current,reference))))
                (work/'partial.json').write_text(json.dumps(runs,indent=2))
                print(name,ranks,repeat,'passed',flush=True)
    summary=[]
    for name in cases:
        for ranks in a.ranks:
            group=[r for r in runs if r['case']==name and r['ranks']==ranks]
            for phase in ('first','later'):
                # A later-step sample is the mean of steps 2–10 in one run; n remains three.
                metrics={}
                for key in TIMERS:
                    samples=[statistics.mean(s[key] for s in (r['steps'][:1] if phase=='first' else r['steps'][1:])) for r in group]
                    metrics[key]=dict(median=statistics.median(samples),minimum=min(samples),maximum=max(samples))
                summary.append(dict(case=name,ranks=ranks,phase=phase,metrics=metrics))
    solid_checks=verify_solid_outputs(work,a.ranks)
    result=dict(detailed_statistics=detailed_statistics(runs),solid_checks=solid_checks,source_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),cases=cases,commands=commands,runs=runs,summary=summary,cpu_max=Path('/sys/fs/cgroup/cpu.max').read_text().strip(),memory_max=Path('/sys/fs/cgroup/memory.max').read_text().strip(),threads=1)
    (work/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(f'PASS: {len(runs)} runs, {10*len(runs)} accepted steps; summaries in results.json')


if __name__=='__main__':main()
