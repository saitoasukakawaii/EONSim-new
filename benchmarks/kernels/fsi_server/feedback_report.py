"""Read completed P0 trials only. Match a candidate to the same layout and repeat."""
from collections import defaultdict
from pathlib import Path
import json,os,sys,statistics as st
from multiprocessing import Pool
from matrix_batch import load,save,ROOT,atomic
from matrix_report import timing
from newton_report import table,leaves,stats
from matrix_plan import require
from feedback_study import plan

KEYS='wall_s process_s kernel_s element_s insert_s assembly_s jacobian_s linear_s pc_setup_s ksp_solve_s ksp snes peak_rss_gib pss_gib verification_s strict_count strict_its linear_per_it_ms trip_builds trip_seconds trip_frozen trip_min_rank trip_max_rank max_rho ritz_attempts ritz_hits pressure_builds max_residual_ratio fused_products'.split()
BLOCKS={'velocity_s':'fieldsplit_fluid_fieldsplit_velocity_.velocity_first',
        'pressure_s':'fieldsplit_fluid_fieldsplit_pressure_.KSPSolve',
        'structure_s':'fieldsplit_solid_.KSPSolve','ale_s':'fieldsplit_mesh_.KSPSolve',
        'triangular_s':'fieldsplit_solid_sub_.triangular_s',
        'pc_apply_s':'-.PCApply','pc_self_s':'-.PCApply.self',
        'spmv_s':'outer_spmv','dot_s':'outer_dot','update_s':'outer_update',
        'reduce_s':'outer_reduce','norm_s':'outer_norm','scale_s':'outer_scale'}
def analyze(item):
    folder=ROOT/'trials'/item['trial']
    rec=dict(trial=item['trial'],status='missing')
    try:
        rec=load(folder/'status.json')
        if rec['status']!='passed':return rec,[],[]
        require(rec['verification_workers']==15 and not rec['relaxed_steps'],'unexpected verification mode')
        require(rec['binary']==load(ROOT/'ready.json')['sha256'],'unexpected binary')
        path=folder/'output'
        ac=load(path/'accuracy.json')
        errors=[dict(trial=rec['trial'],**v) for v in leaves(ac)]
        prim=[]
        for region,keys in [('fluid',['velocity','pressure','mesh_displacement']),('solid',['velocity','displacement'])]:
            for k in keys:
                val=ac['snapshots']['final'][region]['fields']['PointData/'+k]
                rec[region+'_'+k+'_l2']=val['relative_l2']
                if val['relative_l2'] is not None:prim.append(val['relative_l2'])
        rec['max_primary_l2']=max(prim) if len(prim)==5 else None
        detail=defaultdict(list)
        if rec['stage']!='smoke':
            timing(detail,path,rec)
            metrics={r['metric']:r for r in detail['blocks']+detail['krylov']}
            for k,key in BLOCKS.items():
                if rec['code']=='M0N4Strong' and key.startswith('fieldsplit_'):
                    key='rcr_bulk_'+key.replace('velocity_first','KSPSolve')
                require(key in metrics and metrics[key]['sampled_ranks']==rec['ranks'],'incomplete '+key)
                rec[k]=metrics[key]['max_s']
        return rec,detail['blocks']+detail['krylov'],errors
    except Exception as exc:
        rec.update(status='incomplete',reason=repr(exc))
        return rec,[],[]

def main(split=False):
    expected=plan(split)
    control='M0N4PackSolo'
    require(expected==load(ROOT/'p0-plan.json'),'plan changed')
    target=ROOT/'report'
    target.mkdir(exist_ok=True)
    files=defaultdict(list)
    groups=defaultdict(list)
    with Pool(16) as pool:
        for r,blocks,errors in pool.imap(analyze,expected):
            files['trials'].append(r)
            files['blocks'].extend(blocks)
            files['accuracy'].extend(errors)
            if r['status']!='passed':
                files['failures'].append(r)
            elif r['stage']=='formal':
                groups[r['grid'],r['placement'],r['code']].append(r)
    ranks=[]
    for (grid,place,code),rs in groups.items():
        if sorted(r['repeat'] for r in rs)!=[1,2,3]:continue
        head=dict(grid=grid,placement=place,code=code)
        ref=groups.get((grid,'P64T2',control),[])
        baseline={r['repeat']:r for r in ref}
        row=dict(head)
        for key in KEYS+list(BLOCKS)+(['fused_updates','icc_threads'] if split else []):
            numbers=[r[key] for r in rs]
            summary=stats(numbers)
            row[key]=summary['median']
            if len(baseline)==3:
                before=[baseline[r['repeat']][key] for r in rs]
                summary['base_median']=st.median(before)
                if min(before)>0:
                    summary['median_paired_saving_pct']=st.median(100*(1-y/x) for x,y in zip(before,numbers))
            files['statistics'].append(dict(head,metric=key,**summary))
            if key=='wall_s':
                row['paired_saving_pct']=summary.get('median_paired_saving_pct')
                row['wall_min']=min(numbers)
                row['wall_max']=max(numbers)
        row['max_primary_l2']=max(r['max_primary_l2'] for r in rs) if all(r['max_primary_l2'] is not None for r in rs) else None
        row['peak_max_gib']=max(r['peak_rss_gib'] for r in rs)
        row['max_true_residual_ratio']=max(r['max_residual_ratio'] for r in rs)
        ranks.append(row)
    ranks.sort(key=lambda r:(int(r['grid']),r['wall_s']))
    files['ranking']=ranks
    for name in ('trials','blocks','accuracy','failures','statistics','ranking'):
        table(target/(name+'.csv'),files[name],atomic)
    top={}
    for row in ranks:
        if row['paired_saving_pct'] is not None and row['code']!='M0N4Opt':
            top.setdefault(row['grid'],row)
    done=dict(planned=len(expected),passed=len(expected)-len(files['failures']),failures=len(files['failures']),
              job=os.environ['SLURM_JOB_ID'],ranked=len(ranks),fastest=top)
    save(target/'summary.json',done)
    for g,row in top.items():
        selected=next(x for x in expected if x['task'][0]==g and x['task'][2]==row['code']
                      and x['task'][1]=='formal')
        atomic(target/(g+'-best.opts'),''.join('%s %s\n'%i for i in sorted(selected['options'].items())))
    lines=['# FSI P0 三轮 200 步对照','',
           '时间单位为秒。Strong 的速度时间包含多轮速度求解，Compact 记录 velocity_first。三轮中位数按同一网格、配置和线程布局统计，节时为相同轮次相对 {0} 的中位数。仅完整通过三轮的方案参与排名。子块计时取各进程累计值的最大值，嵌套项不能相加。融合模式的 SpMV 含首轮本地点积。精度相对同网格和窗口的 64×1 M0N4Opt。'.format(control),'',
           '共 {} 组，完成 {} 组。失败及缺失明细见 failures.csv。'.format(done['planned'],done['passed']),'',
           '|网格|布局|方案|总耗时|节时 %|Krylov|装配|线性|速度|压力|结构|ALE|三角|峰值 GiB|最大主场相对 L2|',
           '|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for r in ranks:
        seq=[r[k] for k in 'grid placement code wall_s paired_saving_pct ksp assembly_s linear_s velocity_s pressure_s structure_s ale_s triangular_s peak_max_gib max_primary_l2'.split()]
        lines.append('|'+'|'.join('NA' if v is None else ('%.5g'%v if isinstance(v,float) else str(v)) for v in seq)+'|')
    atomic(target/'report.md','\n'.join(lines)+'\n')
    print(json.dumps(done,sort_keys=True))
    require(not files['failures'] and len(top)==2,'see failures.csv')
if __name__=='__main__':
    require(sys.argv[1:] in ([],['--split']),'unknown study')
    main(True)
