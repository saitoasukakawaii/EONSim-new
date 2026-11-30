"""Run an independently pinned C20 timing manifest. See --help for manifest fields."""
import argparse
import hashlib
import json
import os
import re
from pathlib import Path
import statistics
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'fsi-scalable-06'))
from formal_c20 import same_partition
sys.path[:0] = [str(HERE.parent / 'fsi-scalable-05'), str(HERE.parent / 'fsi-scalable-02')]
from tube_protocol import output_manifest, select
from resource_accounting import verify_direct_memory_receipt


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read(path):
    return json.loads(path.read_text())


def pinned(spec):
    path = Path(spec['path']).resolve(strict=True)
    require(digest(path) == spec['sha256'], f'Identity differs: {path}')
    return path


def git(root, *args):
    return subprocess.check_output(['git', *args], cwd=root, text=True).strip()


def partition(folder, index):
    require(index and set(index) == {p.name for p in folder.iterdir() if p.is_file()},
            'Partition file inventory differs')
    for name, sha in index.items():
        require(digest(folder / name) == sha, f'Changed partition shard {name}')


def window(folder, binary_hash, source, lu=False):
    row = read(folder / 'window.json')
    require(row['case'] == 'C' and row['steps'] == 20 and row.get('start_step', 0) == 0
            and row['accepted_steps'] == list(range(1, 21)) and row['exit_code'] == 0
            and row['compiled_source'] == source and row['binary'] == binary_hash
            and digest(folder / 'solve.log') == row['log_sha256'], f'Ineligible window {folder}')
    require(row['profile'] == ('lu' if lu else 'fixed-1e-6') and row['qualification'] ==
            ('awaiting_independent_crosscheck' if lu else 'independent_pair_passed'),
            f'Missing independent qualification in {folder}')
    if lu:
        verify_direct_memory_receipt(row)
    require(row['policy'] == select('CALIBRATED-v2', 'lu' if lu else 'fixed-1e-6'),
            'Candidate tolerance differs')
    for name in ('case.json', 'fluid.msh', 'solid.msh'):
        require(digest(folder / name) == row['inputs'][name], f'Changed input {name}')
    require(row['outputs'] == output_manifest(folder, 20, row['ranks']), 'Window outputs changed')
    part = Path(row['command'][row['command'].index('-partition') + 1])
    partition(part, row['partition'])
    return row, part


def arm(spec):
    binary = pinned(spec['binary'])
    build_file = pinned(spec['build'])
    runner = pinned(spec['runner'])
    root = runner.parents[4]
    require(runner == root / 'docs/research/data/fsi-scalable-05/run_window.py'
            and git(root, 'rev-parse', 'HEAD') == spec['script_commit']
            and not git(root, 'status', '--porcelain', '--untracked-files=normal'),
            'Runner must use the declared clean checkout')
    build = read(build_file)
    source = build['source']
    require(build_file == binary.parent / 'build-receipt.json' and build['binary'] == spec['binary']['sha256']
            and source == spec['source'] and git(root, 'rev-parse', source + '^{tree}') == spec['tree'],
            'Build identity mismatch')
    ref_file = pinned(spec['reference'])
    pilot_file = pinned(spec['pilot'])
    require(ref_file.name == pilot_file.name == 'window.json', 'Expected original window receipts')
    ref, _ = window(ref_file.parent, build['binary'], source, lu=True)
    pilot, part = window(pilot_file.parent, build['binary'], source)
    require(ref['ranks'] == 64 and pilot['inputs'] == ref['inputs']
            and pilot['reference_outputs'] == ref['outputs']
            and pilot['reference_receipt'] == spec['reference']['sha256']
            and pilot['layout'] == spec['layout'] and pilot['allocated_cpus'] == 128, 'Pilot and reference mismatch')
    expected = {'pc':'physics'}
    child_pc = spec.get('child_pc','jacobi')
    require(child_pc in ('jacobi','lu') and (child_pc=='jacobi' or spec['measured']), 'Invalid child solver')
    if spec['measured']:
        expected['coarse_policy']='measured_single_owner'
        if child_pc=='lu': expected['child_pc']='lu'
        from physics_telescope import measured_receipt
        measured_receipt((pilot_file.parent/'solve.log').read_text(),pilot['ranks'],20,child_pc)
        option = pilot['linear']['effective_options'].get('-pc_plan_coarse_child_lu','false')
        require(option == ('true' if child_pc=='lu' else 'false'), 'Pilot command differs from effective controls')
    require(pilot['preconditioner']==expected,'Pilot effective policy mismatch')
    return binary, runner, ref_file, pilot, part


def slurm_fields(text):
    return dict(token.split('=',1) for token in text.split() if '=' in token)


def verify_full_node(job, allocation, partition, node, queue, privacy):
    """Prove a full non-shared node when Slurm 20.02 reports NO for --exclusive."""
    j,p,n=map(slurm_fields,(allocation,partition,node))
    require(j.get('JobId')==job and j.get('JobState')=='RUNNING' and j.get('OverSubscribe')=='NO'
            and j.get('NumCPUs')=='128' and j.get('NumNodes')=='1' and j.get('Partition')==p.get('PartitionName')
            and p.get('OverSubscribe')=='NO' and j.get('NodeList')==n.get('NodeName')
            and n.get('CPUAlloc')==n.get('CPUTot')=='128' and n.get('CPUEfctv','128')=='128',
            'Full-node Slurm job, partition and allocated CPU proof differs')
    tres=j.get('AllocTRES') or j.get('TRES','')
    allocated=slurm_fields(tres.replace(',',' '))
    require(allocated.get('cpu')=='128' and allocated.get('node')=='1','Missing full-node CPU TRES')
    require(privacy.strip().lower()=='none','Cannot independently enumerate competing jobs')
    active=[line.split('|') for line in queue.splitlines() if line.strip()]
    require(active==[[job,'RUNNING',n['NodeName']]],'Node has another active allocation or queue record differs')


def allocation_evidence(job, allocation):
    data=dict(job=allocation)
    j=slurm_fields(allocation)
    if j.get('OverSubscribe')=='EXCLUSIVE':
        return data
    require(j.get('OverSubscribe')=='NO' and j.get('Partition') and j.get('NodeList'),
            'Job is not exclusive')
    def query(*cmd):
        return subprocess.check_output(cmd,text=True).strip()
    data['partition']=query('scontrol','show','partition','-o',j['Partition'])
    data['node']=query('scontrol','show','node','-o',j['NodeList'])
    data['queue']=query('squeue','-a','-h','-w',j['NodeList'],'-t','RUNNING,COMPLETING,SUSPENDED',
                        '-o','%i|%T|%N')
    config=query('scontrol','show','config')
    private=re.findall(r'^\s*PrivateData\s*=\s*(\S+)\s*$',config,re.M)
    require(len(private)==1,'Missing Slurm job-visibility setting')
    data['privacy']=private[0]
    verify_full_node(job,allocation,data['partition'],data['node'],data['queue'],data['privacy'])
    return data


def main():
    cli = argparse.ArgumentParser(description=__doc__, epilog='Each named arm pins binary, build, runner, '
        'reference and pilot using {path,sha256}, plus source, tree, script_commit, layout and measured. '
        'Declare two or three ordered arms, recommended, candidate, and optionally uncontracted.')
    cli.add_argument('manifest', type=Path)
    cli.add_argument('manifest_sha256')
    cli.add_argument('output', type=Path)
    cli.add_argument('--check-only', action='store_true')
    args = cli.parse_args()
    require(digest(args.manifest) == args.manifest_sha256, 'Campaign manifest identity mismatch')
    manifest = read(args.manifest)
    specs = manifest['arms']
    names = tuple(specs)
    recommended, candidate = manifest['recommended'], manifest['candidate']
    require(set(names) == {recommended, candidate, *([manifest['uncontracted']] if 'uncontracted' in manifest else [])}
            and len(names) in (2, 3) and recommended != candidate
            and all(s['layout'] in ('64x2','128x1') and type(s['measured']) is bool for s in specs.values())
            and all(specs[n]['layout'] == '128x1' and specs[n]['measured'] for n in (recommended,candidate))
            and ('uncontracted' not in manifest or not specs[manifest['uncontracted']]['measured']),
            'Invalid experimental controls')
    arms = {n: arm(specs[n]) for n in names}
    first, second = arms[recommended], arms[candidate]
    require((first[3]['binary'],first[3]['preconditioner']) != (second[3]['binary'],second[3]['preconditioner']), 'Identical measured execution controls')
    for key in ('thread_environment','rank_bindings','numa_by_rank','cpu_topology'):
        require(first[3][key] == second[3][key], 'Measured controls differ in '+key)
    dependencies = ('scripts','docs/research/data/fsi-scalable-02','docs/research/data/fsi-scalable-05')
    def script_trees(runner):
        return [git(runner.parents[4],'rev-parse','HEAD:'+path) for path in dependencies]
    required_trees = script_trees(first[1])
    require(all(script_trees(a[1]) == required_trees for a in arms.values()),
            'Timing runner and validation dependencies differ across arms')
    for i, n in enumerate(names):
        for m in names[:i]:
            a, b = arms[n], arms[m]
            require(a[3]['inputs'] == b[3]['inputs'] and a[3]['policy'] == b[3]['policy'],
                    'Incompatible inputs or policy')
            if specs[n]['layout'] == specs[m]['layout']:
                require(same_partition(a[4], b[4], a[3]['partition'], b[3]['partition']),
                        'Incompatible equal-layout partitions')
    if args.check_only:
        return
    affinity = sorted(os.sched_getaffinity(0))
    job = os.environ['SLURM_JOB_ID']
    topology = subprocess.check_output(['lscpu','-p=CPU,CORE,SOCKET'],text=True)
    physical = {(core,socket) for line in topology.splitlines() if line and not line.startswith('#')
                for cpu,core,socket in [map(int,line.split(','))] if cpu in affinity}
    allocation = subprocess.check_output(['scontrol','show','job','-o',job],text=True)
    exclusive=allocation_evidence(job,allocation)
    require(len(physical) == len(affinity) == 128 and os.environ.get('SLURM_JOB_NUM_NODES') == '1', 'Expected one 128-core node')
    args.output.mkdir(parents=True, exist_ok=False)
    order = [names, names, names[::-1], names] if len(names)==2 else [names,names,names[1:]+names[:1],names[2:]+names[:2]]
    receipt = dict(comparison_scope='declared arms only; fastest uncontracted selection requires independent evidence',
                   script_trees=dict(zip(dependencies,required_trees)),manifest=manifest, manifest_sha256=args.manifest_sha256, script_sha256=digest(Path(__file__)),
                   job=job, affinity=affinity, allocation=allocation, exclusive_evidence=exclusive, qualification='open', runs=[], order=order,
                   timing='T_prepare + T_job; excludes scheduling, postprocessing and pilot checkpoints')
    target = args.output / 'campaign.json'
    def save():
        tmp = target.with_suffix('.tmp')
        tmp.write_text(json.dumps(receipt, indent=2, allow_nan=False)+'\n')
        tmp.replace(target)
    results = {n:[] for n in names}
    try:
        for group, sequence in enumerate(order):
            for n in sequence:
                binary, runner, ref, pilot, part = arms[n]
                for key in ('binary','build','runner','reference','pilot'):
                    pinned(specs[n][key])
                require(git(runner.parents[4], 'rev-parse', 'HEAD') == specs[n]['script_commit']
                        and not git(runner.parents[4], 'status','--porcelain','--untracked-files=normal'),
                        'Runner checkout changed during campaign')
                folder = args.output.resolve() / f'{group}-{names.index(n)}'
                cmd = [sys.executable,str(runner),'C','20','fixed-1e-6',str(binary),str(folder),
                       '--reference',str(ref.parent),'--c-layout',specs[n]['layout'],'--limit','1500','--formal']
                if specs[n]['measured']:
                    cmd.append('--measured-coarse')
                    if specs[n].get('child_pc')=='lu': cmd.append('--coarse-child-lu')
                sample = dict(group=group,arm=n,command=cmd,folder=str(folder))
                receipt['runs'].append(sample)
                save()
                status = subprocess.run(cmd)
                sample['exit_code'] = status.returncode
                status.check_returncode()
                row, actual = window(folder, pilot['binary'], pilot['compiled_source'])
                require(row['formal'] and row['job']==job and 'checkpoint' not in row
                        and row['linear']['effective_options'].get('-linear_componentwise_error')=='false'
                        and all(row[k]==pilot[k] for k in ('inputs','policy','layout','preconditioner','reference_receipt',
                                                          'reference_outputs','allocated_cpus','thread_environment','numa_by_rank','cpu_topology'))
                        and row.get('rank_bindings') == pilot.get('rank_bindings')
                        and row.get('hybrid_bindings') == pilot.get('hybrid_bindings')
                        and same_partition(part,actual,pilot['partition'],row['partition'])
                        and row['T_total']==row['T_prepare']+row['T_job'], 'Formal window mismatch')
                sample.update({k:row[k] for k in ('T_total','T_prepare','T_job','total_active_rank_hours',
                                                 'total_allocated_core_hours','rss_peak','thread_environment')})
                sample.update(window_sha256=digest(folder/'window.json'),newton=row['linear']['corrections'],
                              ksp=row['linear']['ksp_iterations'],prepare_rss_peak=row['partition_preparation']['rss_peak'])
                if group:
                    results[n].append(row['T_total'])
                save()
        receipt['results'] = {n:dict(samples=v,median=statistics.median(v),minimum=min(v),maximum=max(v))
                              for n,v in results.items()}
        receipt['comparisons'] = {n:dict(paired_seconds=[v-b for v,b in zip(results[candidate],results[n])],
            reduction=1-statistics.median(results[candidate])/statistics.median(results[n]))
            for n in names if n != candidate}
        receipt['qualification']='three_formal_rounds'
    except Exception as error:
        receipt.update(qualification='failed',reason=str(error))
        raise
    finally:
        save()


if __name__ == '__main__':
    main()
