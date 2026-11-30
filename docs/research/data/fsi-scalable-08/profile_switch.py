"""Exercise the coarse KSP on a bounded Open MPI allocation, recording rank exits."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys


def rank_run(binary, *options):
    rank = int(os.environ['OMPI_COMM_WORLD_RANK'])
    path = Path(f'rank-{rank}.json')
    cmd = [binary, *options]
    row = dict(command=cmd, rank=rank, state='entered')
    path.write_text(json.dumps(row))
    with open(f'rank-{rank}.log', 'w') as log:
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        try:
            status = proc.wait(timeout=30)
        except subprocess.TimeoutExpired:
            proc.kill()
            status = proc.wait()
            row['timeout'] = True
    row.update(state='returned', status=status)
    path.write_text(json.dumps(row))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('binary', type=Path)
    cli.add_argument('output', type=Path)
    cli.add_argument('--original', action='store_true')
    args = cli.parse_args()
    binary = args.binary.resolve(strict=True)
    args.output.mkdir(parents=True, exist_ok=False)
    results = []
    modes = ('last-on',) if args.original else ('last-on','last-off','on','off','io_change','io_final')
    for size in ((2,) if args.original else (2,4)):
        for mode in modes:
            work = args.output / f'{size}-{mode}'
            work.mkdir()
            options = ['-pc_test_profile_'+mode, 'true'] if mode.startswith('io_') else ['-pc_test_profile_switch', mode]
            cmd = ['mpiexec','--map-by','core','--bind-to','core','-n',str(size),
                   sys.executable,str(Path(__file__).resolve()),'rank',str(binary),*options]
            with (work/'launcher.log').open('w') as log:
                proc = subprocess.Popen(cmd,cwd=work,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
                try:
                    launcher = proc.wait(timeout=50)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid,signal.SIGKILL)
                    launcher = proc.wait()
            ranks = []
            for rank in range(size):
                path = work / f'rank-{rank}.json'
                row = json.loads(path.read_text()) if path.exists() else dict(rank=rank,state='unobserved')
                ranks.append(row)
            if args.original:
                entered = all((work/f'rank-{r}.log').exists() and
                              f'profile_switch_enter rank={r} enabled={int(r==size-1)}' in
                              (work/f'rank-{r}.log').read_text() for r in range(size))
                # Save evidence for inspection. An unrelated launcher or executable error is insufficient.
                blocked = [r for r,row in enumerate(ranks) if row.get('timeout') and
                           f'profile_switch_return rank={r} ' not in (work/f'rank-{r}.log').read_text()]
                passed = entered and bool(blocked)
            else:
                passed = launcher==0 and all(row.get('status')==0 for row in ranks)
                if mode.startswith('io_'):
                    failed_ranks = [r for r in range(size) if 'coarse_profile_write_failed' in
                                    (work/f'rank-{r}.log').read_text()] if passed else []
                    phase = 'generation' if mode=='io_change' else 'destruction'
                    joined = f'profile_io_test phase={phase} ranks={size} joined=1'
                    passed = passed and failed_ranks==[size-1] and joined in (work/'rank-0.log').read_text()
            results.append(dict(size=size,mode=mode,command=cmd,launcher_status=launcher,ranks=ranks,passed=passed))
            (args.output/'results.json').write_text(json.dumps(dict(binary=str(binary),
                binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),results=results),indent=2)+'\n')
    return 0 if all(row['passed'] for row in results) else 1


if __name__=='__main__':
    if sys.argv[1:2]==['rank']:
        rank_run(*sys.argv[2:])
    else:
        sys.exit(main())
