"""Replay original-equation and kernel admission independently of PETSc reasons."""
import math
import json
import re
from types import SimpleNamespace
import numpy as np

from compare_fields import compare,metrics
from series import interface_load
from summarize import rows
from matrix_plan import GRID,N,require


def affinity(info,ranks,threads):
    masks=info['affinity']
    require(len(masks)==ranks,'missing launch masks')
    taken=set()
    for rank in range(ranks):
        key='mask.'+str(rank)
        mask=re.search(r'Cpus_allowed_list:\s*(\S+)',masks[key]).group(1)
        cpus=set()
        for span in mask.split(','):
            bounds=list(map(int,span.split('-')))
            cpus.update(range(bounds[0],bounds[-1]+1))
        require(len(cpus)==threads and not taken.intersection(cpus) and max(cpus)<128 and
                len(set(x//64 for x in cpus))==1,'invalid binding '+key+' '+mask)
        taken.update(cpus)
    return len(taken)


def verify(lines,grid,code,n,opts,ranks,threads,local=False):
    m,k=int(code[1]),int(code[3])
    rtol=float(opts.get('-ksp_rtol',1e-9))
    atol=float(opts.get('-ksp_atol',1e-12))
    require(0<rtol<1 and math.isfinite(atol) and atol>=0,'invalid linear tolerances')
    def param(key,default):
        return float(opts.get('-eon_'+key,default))
    gamma=float(opts.get('-nonlinear_forcing_gamma',.9))
    alpha=float(opts.get('-nonlinear_forcing_alpha',1.5))
    gates=list(rows(lines,'linear_residual'))
    phases=list(rows(lines,'phase_step'))
    reports=list(rows(lines,'solver_report'))
    fields=list(rows(lines,'field_residual'))
    packs=list(rows(lines,'outer_pack'))
    require(len(phases)==len(reports)==n and len(fields)==4*n,'missing field evidence')
    require(len(gates)==len(packs)==len(list(rows(lines,'correction_time')))>0,'missing corrections')
    for switch,key in [('-eon_outer_fixed_halo','persistent'),('-eon_outer_single','single')]:
        if opts.get(switch)=='true':
            require(all(p.get(key)=='1' for p in packs),'outer fallback '+key)
    unused=[r for r in lines if r.startswith('Option left:') and 'source: code' not in r]
    require(not unused,'unused options '+str(unused[:3]))
    require(not any(r.startswith(('linear_residual_unavailable','pc_rebuild_retry','linear_iteration_limit',
                                  'linear_correction_retry','krylov_rejected')) for r in lines),'recovery or missing gate')
    if threads>1:
        team,=rows(lines,'fsi_team')
        require(int(team['min'])==int(team['max'])==threads,'assembly thread fallback')
        icc=list(rows(lines,'eon_icc'))
        requested=int(opts.get('-eon_icc_threads',threads))
        require(requested==threads or (requested==1 and int(opts.get('-fsi_threads',1))==threads),
                'implicit ICC team change')
        require({int(r['rank']) for r in icc}==set(range(ranks)) and all(
            r['packed']=='1' and int(r['team'])==requested for r in icc),'ICC thread fallback')
        if opts.get('-eon_icc_pair')=='true':
            require(all(r.get('paired')=='1' and 0<int(r['levels'])<=int(r['original_levels'])
                        for r in icc),'ICC pair schedule inactive')
    updates=list(rows(lines,'nest_update'))
    checked=[float(u['check']) for u in updates if float(u['check'])>=0]
    require(bool(m)==bool(checked) and all(int(u['mode'])==m and math.isfinite(float(u['check']))
            and float(u['check'])<=1e-11 for u in updates),'matrix action or mode')
    if m>=3:
        events=list(rows(lines,'nest_coo'))
        require(len(events)==len(gates) and all(u['conversion']=='0' for u in updates),'native COO evidence')
    if m==5:
        require(all(r['root_aij']=='0' and int(r['mask'])==65535 for r in events) and
                all(r['direct']=='1' and int(r['leaves'])==16 for r in updates),'stale A or AIJ')
        costs=list(rows(lines,'nest_cost'))
        require(len(costs)==n and len(list(rows(lines,'nest_refresh')))==len(gates) and
                all(int(r['single'])+int(r['batch'])==int(r['halos']) for r in costs),'M5 halo or refresh')
        # A logical eight-column prediction is implemented as two H4 exchanges.
        batches=sum(int(r.get('krylov_spmm_calls',0))+int(r.get('fused_h8',0)) for r in reports)
        require(bool(int(costs[-1]['single']))==(opts.get('-eon_outer_spmv')=='true') and
                int(costs[-1]['batch'])==batches,'M5 dispatch')
        if n>=5 and opts.get('-nonlinear_krylov_spmm')=='true' and opts.get('-nonlinear_krylov_history')=='4':
            require(int(costs[-1]['batch'])>0,'no fused H4')
    flags=int(opts.get('-eon_fsi_accel',0))
    fused=sum(int(p.get('fused_products',0)) for p in packs)
    fused_updates=sum(int(p.get('fused_updates',0)) for p in packs)
    if flags&32768:
        require(fused_updates>0 and all(int(p.get('fused_updates',0))==int(d['ksp_iterations'])
                for p,d in zip(packs,gates)),'incomplete Arnoldi updates')
    if flags&2048:
        require(fused>0 and all(int(p.get('fused_products',0))==int(d['ksp_iterations'])
                for p,d in zip(packs,gates)),'incomplete fused Arnoldi products')
    if flags&4096:
        require(any(v.get('direct')=='1' for v in rows(lines,'p0_coo')),'missing COO spans')
    if flags&16384:
        traced=list(rows(lines,'eon_icc'))
        require(traced and all(v.get('interleave')=='1' and v.get('packed')=='1'
                               for v in traced),'ICC traversal fallback')
    reuse=sum(int(d.get('residual_reuse',0)) for d in gates)
    widths=8 if opts.get('-eon_bipn_history')=='3' else 6
    calls=[sum(int(r.get('fused_h%d'%w,0)) for r in reports) for w in range(1,widths+1)]
    if flags:
        require(all(int(r['fsi_accel'])==flags for r in reports),'kernel selection changed')
        require(sum(calls)==sum(int(r.get('krylov_spmm_calls',0)) for r in reports),'history accounting')
        require(not (flags&2) or reuse>0,'residual cache never exercised')
        if m==5:
            modes=list(rows(lines,'nest_kernels'))
            require(modes and all(int(r['flags'])==flags and int(r['history_max'])==(6 if flags&1 else 4)
                    and int(r['persistent'])==int(bool(flags&8)) for r in modes),'native kernel dispatch')
            if flags&16:
                require(any(int(r['lower'])>0 for r in rows(lines,'nest_acceleration')),'lower sweep fallback')
    pos=0
    relaxed=0
    aip='seqaij' if ranks==1 else 'mpiaij'
    history=int(opts.get('-nonlinear_krylov_history',0))
    dt=.002 if local else GRID[grid][2]
    for step,(s,r) in enumerate(zip(phases,reports),1):
        count=int(s['snes'])
        require(int(s['step'])==step and int(s['attempts'])==1 and math.isclose(float(s['time']),step*dt)
                and math.isclose(float(s['dt']),dt) and int(r['ranks'])==ranks and
                (local or int(r['dofs'])==GRID[grid][1]),'trajectory, partition or dt')
        require(int(r['snes_reason'])>0 and int(r['ksp_reason'])>0 and int(r['domain_rejections'])==0 and
                int(r['pc_rebuild_retries'])==0 and r['ksp']=='eon_arnoldi' and
                int(r['jacobian_assemblies'])>=count and math.isfinite(float(s['initial_norm'])) and
                0<=float(s['residual'])<=max(1e-10,1e-6*float(s['initial_norm'])),'Newton or tangent gate')
        require(int(r.get('krylov_history',0))==history and int(r.get('krylov_spmm_fallbacks',0))==0 and
                int(r.get('krylov_spmm',0))==int(opts.get('-nonlinear_krylov_spmm')=='true'),'history fallback')
        part=fields[4*step-4:4*step]
        require({f['name'] for f in part}=={'velocity','pressure','mesh','structure'} and
                all(f['accepted']=='1' and 0<=float(f['rms'])<=float(f['limit']) and
                    0<=float(f['constraint_max'])<=float(f['constraint_limit']) for f in part),'field or constraints')
        previous=prior_eta=0
        strict=False
        its=0
        for j in range(1,count+1):
            d=gates[pos]
            require((int(d['step']),int(d['newton']))==(step,j) and d['pc_attempt']==d['attempt']=='1'
                and d['A']==('nest' if m in (2,4,5) else aip) and d['P']==('nest' if m in (1,3,5) else aip)
                and int(d['strategy'])==(k if k>=7 else 0) and int(d['history'])==history
                and int(d['guard'])==int(d['forcing'])==int(k>=2) and int(d['staged'])==int(k>=6)
                and int(d['ksp_reason'])>0 and int(packs[pos]['packed'])==int(opts.get('-eon_outer_spmv')=='true'),
                'wrong path, ordinal, strategy or fallback')
            pos+=1
            b,norm=float(d['rhs_norm']),float(d['norm'])
            require(math.isfinite(b) and b>=0 and 0<=float(d['predicted_norm'])<=max(1e-30,b*1.000001),'rhs or predictor')
            eta=rtol
            if j==1:
                first=b
            if k>=2:
                strict=strict or (k<6 and j==2 and opts.get('-eon_p0_ew')=='true' and
                                  (b<=param('early_low',.075)*first or b>=param('early_high',.35)*previous)) or j>=3 or (previous>0 and b>=param('stagnation',.9)*previous) or (
                    j>1 and ((k<6 and b<=param('terminal_ratio',.02)*first) or (k>=7 and (b<=param('stage_close',.002)*first or b>=param('stage_slow',.25)*previous or k==8))))
                if not strict and b>0:
                    initial=float(opts.get('-nonlinear_forcing_initial',N[k][1]))
                    cap=float(opts.get('-nonlinear_forcing_max',N[k][2]))
                    proposal=gamma*(b/previous)**alpha if previous else initial
                    if previous and gamma*prior_eta**alpha>param('safeguard_floor',.1):
                        proposal=max(proposal,gamma*prior_eta**alpha)
                    eta=max(rtol,min(cap,proposal))
                    if k==8:
                        eta=float(d['cost_budget'])
                        require(max(rtol,param('budget_min',1e-4))<=eta<=min(cap,param('budget_max',.01)),'cost range')
                    if k==9 and j==1 and (int(d['pc_changed']) or float(d['prediction_ratio'])>param('history_poor',.8)):
                        eta=max(rtol,eta*param('history_tighten',.25))
                    if j==2 and k==6:
                        eta=min(eta,max(rtol,param('stage_cap',1e-4)))
                    if j==2 and k>=7:
                        eta=max(rtol,min(eta,param('stage_target',2e-7)*previous/b))
            previous=b
            prior_eta=eta
            fixed=max(atol,b*rtol)
            dynamic=max(atol,b*eta)
            require(math.isclose(eta,float(d['requested_rtol']),rel_tol=1e-12) and
                    float(d['requested_atol'])==atol and 0<=norm<=dynamic and
                    math.isclose(float(d['ratio']),norm/dynamic) and math.isclose(float(d['fixed_ratio']),norm/fixed)
                    and math.isclose(float(d['limit']),dynamic),'EW replay or true residual at %d/%d'%(step,j))
            if j==count and (eta>rtol or norm>fixed):
                relaxed+=1
            its+=int(d['ksp_iterations'])
        require(its==int(s['ksp']),'iteration total')
    require(pos==len(gates),'extra corrections')
    return dict(relaxed_steps=relaxed,kernel_flags=flags,fused_products=fused,fused_updates=fused_updates,residual_reuses=reuse,history_calls=calls,projection_hits=sum(int(r['nonzero_guess']) for r in gates),
                projection_opportunities=sum(int(r['basis_used'])>0 for r in gates),
                spmm_calls=sum(int(r.get('krylov_spmm_calls',0)) for r in reports),
                worst_action=max(checked or [0.]),max_fixed=max(float(d['fixed_ratio']) for d in gates))


def physics(folder,reference,parts,n,nr,ref_ranks,save):
    force=interface_load(folder,n,nr,parts)
    save(folder/'force.json',force)
    require(force['constraint_status']=='ok' and force['free_status']=='ok','interface forces or constraints')
    result=compare(SimpleNamespace(reference=reference,candidate=folder,steps=n,interval=n,interface=True,
                                   stem='sol',ranks=ref_ranks,candidate_ranks=nr))
    base=json.loads((reference/'force.json').read_text())
    result['force']={key:metrics(np.atleast_1d(base[key]),np.atleast_1d(force[key])) for key in
                     ('reaction','reaction_l2','free_net','free_net_l2','free_normalized')}
    for k in ('velocity','displacement','mesh_velocity'):
        require(k in result['interface'],'incomplete interface '+k)
    save(folder/'accuracy.json',result)
    return dict(free_normalized=force['free_normalized'],reaction_l2=force['reaction_l2'])
