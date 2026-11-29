"""Warm and interleave three equal-core configurations in one exclusive Slurm job."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time


WINDOW = Path(__file__).resolve().parent.parent/'fsi-scalable-05'/'run_window.py'
CONFIGS = ('128x1','64x2','64x2-measured')
ORDER = (CONFIGS, CONFIGS, ('64x2-measured','128x1','64x2'), ('64x2','64x2-measured','128x1'))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def same_partition(left,right,left_index,right_index):
    if left_index==right_index:
        return True
    if left_index.keys()!=right_index.keys() or left_index['manifest.yaml']!=right_index['manifest.yaml']:
        return False
    # HDF5 container metadata can vary across preparations. Compare every
    # dataset and attribute after matching manifest, shard name and hierarchy.
    import h5py
    import numpy as np
    for name in left_index:
        if left_index[name]==right_index[name]:
            continue
        with h5py.File(left/name) as a,h5py.File(right/name) as b:
            a_names=[];b_names=[]
            a.visit(a_names.append);b.visit(b_names.append)
            if a_names!=b_names:
                return False
            for key in ['/',*a_names]:
                x,y=a[key],b[key]
                if type(x)!=type(y) or x.attrs.keys()!=y.attrs.keys():
                    return False
                if any(not np.array_equal(x.attrs[k],y.attrs[k]) for k in x.attrs):
                    return False
                if isinstance(x,h5py.Dataset) and (x.shape!=y.shape or x.dtype!=y.dtype
                                                    or not np.array_equal(x[()],y[()])):
                    return False
    return True


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('binary',type=Path)
    cli.add_argument('reference',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('qualified',type=Path,nargs='+',help='C20 pilot directories in the campaign configuration order')
    mode=cli.add_mutually_exclusive_group()
    mode.add_argument('--followup',nargs=2,type=Path,metavar=('CORE_CAMPAIGN','PURE_MEASURED_PILOT'),
                     help='compare the qualified 128x1-measured pilot with the fastest formal core configuration')
    mode.add_argument('--production-pair',nargs=2,type=Path,metavar=('CORE_598','FOLLOWUP_600'),
                      help='compare final-build 64x2 baseline and 128x1-measured pilots selected by 598 and 600')
    args = cli.parse_args()
    binary=args.binary.resolve(strict=True)
    reference=args.reference.resolve(strict=True)
    build=json.loads((binary.parent/'build-receipt.json').read_text())
    output=args.output.resolve()
    job=os.environ['SLURM_JOB_ID']
    if len(os.sched_getaffinity(0))!=128:
        cli.error('requires a single 128-core allocation')
    pilots={}
    pilot_dirs={}
    extra='128x1-measured'
    configs=('64x2',extra) if args.production_pair else CONFIGS
    if len(args.qualified)!=len(configs):
        cli.error('expected C20 pilots in this order: '+', '.join(configs))
    candidates=list(zip(configs,args.qualified))
    if args.followup:
        candidates.append((extra,args.followup[1]))
    for config,path in candidates:
        path=path.resolve(strict=True)
        pilot=json.loads((path/'window.json').read_text())
        if (pilot['qualification']!='independent_pair_passed' or pilot['steps']!=20 or pilot['case']!='C'
                or pilot['layout']!=config.split('-')[0] or pilot['binary']!=digest(binary)
                or pilot['compiled_source']!=build['source'] or pilot['log_sha256']!=digest(path/'solve.log')
                or pilot['reference_receipt']!=digest(reference/'window.json')
                or ('measured_coarse' in pilot)!=config.endswith('-measured')):
            cli.error('unqualified or mismatched C20 pilot '+config)
        pilots[config]=pilot
        pilot_dirs[config]=path
    if not args.production_pair and not same_partition(pilot_dirs['64x2']/'partition',pilot_dirs['64x2-measured']/'partition',
                          pilots['64x2']['partition'],pilots['64x2-measured']['partition']):
        raise ValueError('Measured and baseline 64-rank pilots use different partitions')
    orders=ORDER
    comparison={}
    if args.production_pair:
        if build['source']!='2a108060792d667a136c9190030dc8a7a3f2d055' or build['binary']!=digest(binary):
            raise ValueError('Production timing requires the verified final compatibility build')
        # Predeclared selectors from two independently audited prior campaigns.
        # Their timings select configurations only. New measurements require
        # new-build pilots and the same new-build C64 LU reference.
        core_path,follow_path=[path.resolve(strict=True)/'campaign.json' for path in args.production_pair]
        hashes=[digest(core_path),digest(follow_path)]
        if hashes!=['b0d94144bd1834d7a24d772afcf6092db76e7ec18e6204d366054a74850b2ad7',
                    'e7d75b5347782ff476197b02426ab16e291f8f325bfa99c99a1a99385a79194f']:
            raise ValueError('Different selection campaigns than qualified 598 and 600')
        core=json.loads(core_path.read_text())
        follow=json.loads(follow_path.read_text())
        baseline=min(('128x1','64x2'),key=lambda name:core['results'][name]['median'])
        selected=min(follow['results'],key=lambda name:follow['results'][name]['median'])
        if configs!=(baseline,selected) or follow['prior_campaign_sha256']!=hashes[0]:
            raise ValueError('Final pair disagrees with the archived selector medians')
        orders=(configs,configs,configs[::-1],configs)
        comparison=dict(selection_campaigns=hashes,comparator=baseline,
                        pilots={name:dict(window_sha256=digest(path/'window.json'),T_total=pilots[name]['T_total'])
                                for name,path in pilot_dirs.items()})
    if args.followup:
        campaign_path=args.followup[0].resolve(strict=True)/'campaign.json'
        core=json.loads(campaign_path.read_text())
        if (core['qualification']!='three_interleaved_rounds' or set(core['results'])!=set(CONFIGS)
                or core['binary']!=build['binary'] or core['source']!=build['source']
                or core['reference']!=digest(reference/'window.json')):
            raise ValueError('Mismatched original formal campaign')
        if pilots[extra]['T_total']>=min(pilots[name]['T_total'] for name in CONFIGS):
            raise ValueError('128x1-measured pilot did not improve on the three core pilots')
        if not same_partition(pilot_dirs['128x1']/'partition',pilot_dirs[extra]/'partition',
                              pilots['128x1']['partition'],pilots[extra]['partition']):
            raise ValueError('Measured and baseline 128-rank pilots use different partitions')
        original_samples={name:[] for name in CONFIGS}
        for group,order in enumerate(ORDER):
            for name in order:
                records=[row for row in core['runs'] if row['group']==group and row['config']==name]
                folder=campaign_path.parent/f'{group}-{name}'
                if len(records)!=1 or records[0]['window_sha256']!=digest(folder/'window.json'):
                    raise ValueError('Original campaign window identity mismatch')
                row=json.loads((folder/'window.json').read_text())
                if (row['T_total']!=records[0]['T_total'] or row['job']!=core['job'] or not row['formal']
                        or row['qualification']!='independent_pair_passed' or row['binary']!=build['binary']
                        or row['compiled_source']!=build['source'] or row['reference_receipt']!=core['reference']
                        or row['layout']!=name.split('-')[0] or ('measured_coarse' in row)!=name.endswith('-measured')):
                    raise ValueError('Original campaign window mismatch')
                if group:
                    original_samples[name].append(row['T_total'])
        for name in CONFIGS:
            values=original_samples[name]
            if len(values)!=3 or statistics.median(values)!=core['results'][name]['median']:
                raise ValueError('Original campaign median mismatch')
        winner=min(CONFIGS,key=lambda name:statistics.median(original_samples[name]))
        configs=(winner,extra)
        orders=(configs,configs,configs[::-1],configs)
        comparison=dict(prior_campaign_sha256=digest(campaign_path),comparator=winner,
                        pilots={name:dict(window_sha256=digest(path/'window.json'),T_total=pilots[name]['T_total'])
                                for name,path in pilot_dirs.items()})
    output.mkdir(parents=True,exist_ok=False)
    samples={config:[] for config in configs}
    receipt=dict(job=job,source=build['source'],binary=build['binary'],reference=digest(reference/'window.json'),
                 qualification='open',order=[list(row) for row in orders],runs=[],**comparison)
    receipt_path=output/'campaign.json'
    def save():
        receipt_path.write_text(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    save()
    for group,order in enumerate(orders):
        for config in order:
            folder=output/f'{group}-{config}'
            cmd=[sys.executable,str(WINDOW),'C','20','fixed-1e-6',str(binary),str(folder),
                 '--reference',str(reference),'--c-layout',config.split('-')[0],'--limit','1500','--formal']
            if config.endswith('-measured'):
                cmd.append('--measured-coarse')
            run=dict(group=group,config=config,command=cmd,start_ns=time.time_ns())
            receipt['runs'].append(run)
            save()
            completed=subprocess.run(cmd)
            run.update(exit_code=completed.returncode,end_ns=time.time_ns())
            save()
            completed.check_returncode()
            row=json.loads((folder/'window.json').read_text())
            pilot=pilots[config]
            if (row['qualification']!='independent_pair_passed' or row['accepted_steps']!=list(range(1,21))
                    or row['binary']!=build['binary'] or row['compiled_source']!=build['source']
                    or row['job']!=job or not row['formal'] or row['allocated_cpus']!=128
                    or row['reference_receipt']!=receipt['reference'] or row['log_sha256']!=digest(folder/'solve.log')
                    or any(row[k]!=pilot[k] for k in ('inputs','policy','preconditioner','layout'))
                    or ('measured_coarse' in row)!=config.endswith('-measured')
                    or row['linear']['effective_options'].get('-linear_componentwise_error')!='false'):
                raise ValueError('Ineligible formal window '+config)
            if not same_partition(pilot_dirs[config]/'partition',folder/'partition',
                                  pilot['partition'],row['partition']):
                raise ValueError('Formal partition differs from pilot '+config)
            stats={key:row[key] for key in ('T_job','T_prepare','T_total','rss_peak','active_rank_hours',
                                             'allocated_core_hours','total_active_rank_hours','total_allocated_core_hours')}
            stats['peak_total_rss']=max(row['rss_peak'],row['partition_preparation']['rss_peak'])
            stats.update(newton=row['linear']['corrections'],ksp=row['linear']['ksp_iterations'],
                         physical=row['qualification'],window_sha256=digest(folder/'window.json'))
            run.update(stats)
            if group:
                samples[config].append(stats['T_total'])
            save()
    medians={name:statistics.median(values) for name,values in samples.items()}
    if args.followup or args.production_pair:
        receipt.update(qualification='three_production_pairs' if args.production_pair else 'three_followup_pairs',results={
            name:dict(samples=values,median=medians[name],minimum=min(values),maximum=max(values),
                      change_vs_comparator=medians[name]/medians[configs[0]]-1)
            for name,values in samples.items()})
    else:
        receipt.update(qualification='three_interleaved_rounds',results={
            name:dict(samples=values,median=medians[name],minimum=min(values),maximum=max(values),
                      change_vs_128x1=medians[name]/medians['128x1']-1,
                      change_vs_best_baseline=medians[name]/min(medians['128x1'],medians['64x2'])-1)
            for name,values in samples.items()})
    save()


if __name__=='__main__':
    main()
