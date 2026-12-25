"""One entry, one durable receipt per sbatch, one aggregate queue query."""
from pathlib import Path
import base64
import datetime
import hashlib
import json
import os
import re
import socket
import subprocess
import sys
import traceback
from matrix_plan import JOBS,HOURS,manifest

ROOT=Path.cwd()


def save(name,value):
    temp=Path(name+'.partial')
    temp.write_text(json.dumps(value,sort_keys=True,indent=2)+'\n')
    temp.replace(Path(name))


def submit(packed=False,n4=False):
    if n4:
        from n4_plan import JOBS,HOURS,manifest
    elif packed:
        from packed_plan import JOBS,HOURS,manifest,PREVIOUS
    else:
        from matrix_plan import JOBS,HOURS,manifest
    os.umask(0o077)
    plan=json.loads(Path('manifest.json').read_text())
    meta=json.loads(Path('snapshot.json').read_text())
    if ROOT.name!=meta['batch'] or plan!=json.loads(json.dumps(manifest())):
        raise RuntimeError('wrong working directory or changed manifest')
    for f in ('frozen.sha256','source.sha256','inputs.sha256'):
        subprocess.check_call(['sha256sum','-c','--quiet',f])
    if os.environ.get('SLURM_JOB_ID'):
        raise RuntimeError('submission from an allocation forbidden')
    Path('submission.lock').mkdir()
    script='source/benchmarks/kernels/fsi_server/matrix.slurm'
    ids={}
    deps={}
    errors=[]
    receipt=[]
    previous=PREVIOUS if packed else None
    for i,(name,hours) in enumerate(zip(JOBS,HOURS)):
        if n4:
            # The workers do not depend on one another. A failed worker
            # must not suppress either the other grids or the final audit.
            previous=(':'.join(ids['JOB%02d'%j] for j in range(1,i)) if i==len(JOBS)-1
                      else ids.get('JOB00'))
        key='JOB%02d'%i
        cmd=['sbatch','--parsable','--time=%02d:00:00'%hours,'--job-name='+ROOT.name+'-'+key]
        if previous:
            cmd+=['--dependency=afterany:'+previous]
        if packed:
            cmd+=['--nice=10000']
        cmd.extend([script,str(i)])
        if packed:
            cmd.append('packed')
        elif n4:
            cmd.append('n4')
        try:
            proc=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=45)
            raw=proc.stdout.decode().strip()
            receipt.append(key+' '+raw+' '+proc.stderr.decode(errors='replace').strip())
            job=raw.split(';')[0]
            if proc.returncode or not re.fullmatch('[1-9][0-9]*',job) or job in ids.values():
                raise ValueError('invalid sbatch receipt '+raw)
            ids[key]=job
            deps[key]=dict(name=name,job=job,afterany=previous,hours=hours)
            previous=job
            save('job_ids.json',ids)
            save('job_dependencies.json',deps)
        except Exception as exc:
            errors.append(key+' '+str(exc))
            if packed or n4 or i==0:
                break
    if ids:
        try:
            cmd=['squeue','-h','-j',','.join(ids.values()),'-o','%i|%T|%C|%P|%E|%j']
            query=subprocess.check_output(cmd,timeout=30).decode().strip()
            receipt.append(query)
            seen={s.split('|')[0]:s.split('|') for s in query.splitlines()}
            for key,d in deps.items():
                row=seen.get(d['job'])
                if not row or row[1] not in ('RUNNING','PENDING','COMPLETING','COMPLETED') or row[2]!='128' or row[3]!='debug' or (
                    d['afterany'] and ('afterany:' not in row[4] or
                       set(d['afterany'].split(':'))!=set(re.findall(r':([0-9]+)',row[4])))) or row[5]!=ROOT.name+'-'+key:
                    errors.append('receipt mismatch '+key)
        except Exception as exc:
            errors.append('single queue verification '+str(exc))
    save('job_ids.json',ids)
    save('job_dependencies.json',deps)
    missing=['JOB%02d'%i for i in range(len(JOBS)) if 'JOB%02d'%i not in ids]
    Path('submission_receipt.txt').write_text('\n'.join(receipt+errors)+'\n')
    meta.update(server=socket.gethostname(),directory=str(ROOT),job_ids=ids,dependencies=deps,missing=missing,
                verified=not errors and not missing,errors=errors,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                report=str(ROOT/'report/report.html'),completion=str(ROOT/'completion.json'),
                source_hash=hashlib.sha256(Path('source.sha256').read_bytes()).hexdigest(),
                max_trials=sum(v['max_trials'] for v in plan['plan'].values()),
                max_steps=sum(v['max_steps'] for v in plan['plan'].values()),wall_estimate_hours=plan['wall_estimate_hours'],
                partition_policy='2534 parts64 hash matched, JOB00 freezes parts32/128 before trials',
                binary='JOB00 binary.sha256',manual_review_only=True)
    save('handoff.json',meta)
    files=['handoff.json','job_ids.json','job_dependencies.json','submission_receipt.txt']
    data=json.dumps({f:Path(f).read_text() for f in files}).encode()
    print('HANDOFF='+base64.b64encode(data).decode(),flush=True)
    return int(bool(errors or missing))


if __name__=='__main__':
    if sys.argv[1:] not in ([],['packed'],['n4']):
        raise SystemExit('unknown plan')
    sys.exit(submit(sys.argv[1:]==["packed"],sys.argv[1:]==["n4"]))
