"""Offline selective-refresh FSI comparisons. Uses only Python's standard library.

Run from the repository root with python -B benchmarks/kernels/fsi_server/selective_report.py.
--results, --aux and --out override the defaults. Log fields and labels are
allowlisted. Neither site-specific paths nor command lines are copied to HTML.
"""
import argparse
import csv
import json
import math
from pathlib import Path
from collections import defaultdict

BUILD = Path(__file__).resolve().parents[3] / 'build'
FEATURES = ('velocity', 'pressure', 'fluid_other', 'solid', 'ale', 'pc_other',
            'outer_spmv', 'outer_dot', 'outer_norm', 'outer_reduce', 'outer_update',
            'outer_scale', 'outer_rest', 'outer', 'pc')
METRICS = ('wall_s','kernel_s','insert_s','assembly_s','linear_s','pc_setup_s','ksp_solve_s',
           'snes','ksp','peak_rss_gib','max_residual_ratio','outer_pc_calls','ale_pc_calls',
           'solid_pc_calls','outer_traced','unused','rank_peak_kib','sampled_pss_kib') + tuple(
    field+suffix for field in FEATURES for suffix in ('_mean_s','_max_s','_calls'))
FIELD_NAMES = {
    'fluid': {'velocity':'流体速度','pressure':'压力','fluid_algorithmic_acceleration':'流体算法加速度',
              'mesh_displacement':'ALE 位移','mesh_velocity':'ALE 速度','mesh_algorithmic_acceleration':'ALE 算法加速度'},
    'solid': {'displacement':'结构位移','velocity':'结构速度','algorithmic_acceleration':'结构算法加速度'},
    'sol.csv': {'stage_mass_residual':'阶段质量残差','endpoint_inlet_flow':'入口流量',
                'endpoint_outlet_flow':'出口总流量','endpoint_wall_flux':'壁面通量',
                'evaluation_body_balance':'作用平衡记录','evaluation_power_balance':'功率平衡记录',
                'secant_mass_residual':'割线质量残差'},
    'sol_pressure_faces.csv': {'endpoint_mean_pressure':'各面平均压力','endpoint_outward_flow':'各面外向流量'}
}
PROBES = {
    'trace_drift': 'correction probe age rank interface_schur_rel schur_rel solve_rel',
    'pressure_audit': 'correction probe d_rel chb_rel coupling_rel local_inverse_rel wall_rel base_pc_res '
                      'velocity_true nodal_rel two_solve_rel',
    'full_schur_audit': 'correction probe valid status reason iterations scaled true_rel reference '
                        'schur_rel target_gap_rel two_solve_gap_rel seconds',
    'selective_refresh': 'correction kind drift rank seconds fallback after_fit',
    'solid_coarse': 'generation builds rank coverage reason',
    'trace_adapt': 'generation rebuilt rank captured',
}
LEVEL_KEYS = ('pre','post','coarse','residual','restrict','interpolate','waitall','cycle')


def fields(path):
    if not path.is_file():
        return {}
    data = json.loads(path.read_text(encoding='utf8'))
    out = {}
    for group, columns in FIELD_NAMES.items():
        if group.endswith('.csv'):
            samples = data.get('csv',{}).get(group,{}).get('columns',{})
        else:
            table = data.get('snapshots',{}).get('final',{}).get(group,{}).get('fields',{})
            samples = {k.removeprefix('PointData/'):v for k,v in table.items()}
        for key,label in columns.items():
            if key in samples:
                out[label] = [samples[key].get(k) for k in ('relative_l2','max_abs','reference_l2','max_relative','near_zero_max_abs')]
    return out


def probes(path):
    records = defaultdict(list)
    if path.is_file():
        with path.open(encoding='utf8') as f:
            for line in f:
                tag,_,params = line.partition(' ')
                if tag not in PROBES:
                    continue
                row = {}
                for token in params.split():
                    key,sep,val = token.partition('=')
                    if not sep or key not in PROBES[tag].split():
                        continue
                    if key in ('kind','probe','reason','status'):
                        row[key] = val
                    else:
                        v = float(val)
                        if math.isfinite(v) and not (key == 'after_fit' and v < 0):
                            row[key] = int(v) if v.is_integer() else v
                if tag == 'full_schur_audit':
                    # Failed references carry sentinel or partial norms. Keep
                    # their status for counts, never export them as errors.
                    for key in ('true_rel','reference','schur_rel','target_gap_rel','two_solve_gap_rel'):
                        if row.get('valid') != 1 or row.get(key,-1) < 0:
                            row.pop(key,None)
                records[tag].append(row)
    return records


def configuration(path):
    """Display selected requested options, never embed arbitrary command tokens."""
    if not path.is_file():
        return {}
    names = {
        'nonlinear_krylov_history':'Krylov 历史长度', 'ksp_gmres_restart':'Restart',
        'fieldsplit_solid_pc_asm_overlap':'结构重叠', 'pc_trace_response':'界面响应',
        'pc_trace_impedance':'阻抗先验', 'pc_trace_regions':'区域数',
        'eon_pressure_refresh_interval':'压力检查间隔', 'eon_pressure_refresh_tolerance':'触发阈值',
        'eon_pressure_max_age':'压力最大年龄', 'eon_pressure_delta_rank':'增量秩上限',
        'eon_full_schur_interval':'完整 Schur 诊断间隔', 'eon_full_schur_scale':'完整参考缩放',
        'eon_solid_refresh_interval':'结构刷新间隔', 'eon_ale_refresh_interval':'ALE 刷新间隔',
        'eon_solid_coarse_type':'结构校正', 'eon_solid_coarse_rank':'粗空间秩上限',
        'eon_solid_coarse_modes':'结构模态', 'eon_solid_coarse_energy':'目标能量',
    }
    for field,label in [('mesh','ALE'),('solid','结构'),('fluid_fieldsplit_pressure','压力')]:
        prefix = 'fieldsplit_'+field+'_pc_'
        names[prefix+'type'] = label+' PC'
        for key,title in {'smooth_type':'平滑器','smooth_num_levels':'混合层数','agg_nl':'激进粗化层数',
                          'max_coarse_size':'粗层阈值','nodal_relaxation':'节点平滑'}.items():
            names[prefix+'hypre_boomeramg_'+key] = label+' '+title
    tokens = json.loads(path.read_text(encoding='utf8'))
    if not isinstance(tokens,list):
        return {}
    out = {}
    for a,b in zip(tokens,tokens[1:]):
        key = str(a).removeprefix('-')
        if key in names and len(str(b))<=48 and all(c.isalnum() or c in '.,+-_' for c in str(b)):
            out[names[key]] = str(b)
    return out


def window_time(path, steps):
    if not path.is_file():
        return None
    with path.open(encoding='utf8',newline='') as f:
        rows = list(csv.DictReader(f))
    if len(rows)!=steps:
        raise ValueError(f'incomplete time series in {path}')
    return round(math.fsum(float(r['accepted_dt']) for r in rows),12)


def interface(prefix,path):
    out = {}
    if path.is_file():
        data = json.loads(path.read_text(encoding='utf8')).get('interface',{})
        for key in ('displacement','velocity','mesh_velocity'):
            if key in data:
                out[key] = data[key].get('max_abs')
    force = path.with_name(prefix+'-force.json')
    if force.is_file():
        load = json.loads(force.read_text(encoding='utf8'))
        for key in ('normalized','net_l2','step','free_net_l2','free_normalized','reaction_l2'):
            if key in load:
                out[key] = load[key]
    return out


def read_run(path):
    prod = path.name.endswith('-prod.json')
    prefix = path.name.removesuffix('-prod.json' if prod else '-data.json')
    raw = json.loads(path.read_text(encoding='utf8'))
    m = raw.get('meta',raw)
    values = {k:float(m[k]) for k in METRICS if m.get(k) is not None}
    essentials = ('wall_s','assembly_s','linear_s','ksp_solve_s','snes','ksp','peak_rss_gib')
    if (int(m.get('exit',0)) or m.get('resource_guard') or m.get('trace_error')
            or m.get('status','success')!='success' or m.get('success') is False
            or any(values[k]<0 for k in essentials) or values['snes']==0
            or not all(math.isfinite(v) for v in values.values()) or values['wall_s']<=0
            or not 0 <= values['max_residual_ratio'] <= 1 or int(m.get('rejected',0))
            or min(int(m[k]) for k in ('steps','ranks','reuse'))<=0):
        raise ValueError(f'{prefix} has invalid timing or convergence metadata')
    name = str(m['name'])
    scale = name.lower().startswith('scale')
    p = probes(path.with_name(prefix+'-probes.log')) if not prod else {}
    # Diagnostic costs are not comparable across kinds of instrumentation.
    traced = path.with_name(prefix+'-levels.log').is_file()
    audit = p.get('trace_drift') or p.get('pressure_audit')
    source = 'prod' if prod else ('mg' if traced else 'full' if p.get('full_schur_audit')
                                  else 'audit' if audit else 'diag')
    history = raw.get('steps',[])
    if not isinstance(history,list):
        history = []
    if not prod and (len(history) != int(m['steps']) or
                    any(int(x['step'])!=i+1 for i,x in enumerate(history)) or
                    sum(int(x['ksp']) for x in history) != values['ksp']):
        raise ValueError(f'{prefix} has inconsistent per-step history')
    if values.get('outer_traced'):
        total = sum(values[k+'_mean_s'] for k in FEATURES[:-2])
        if not math.isclose(total, values['outer_mean_s'], rel_tol=2e-6, abs_tol=1.e-7):
            raise ValueError(f'{prefix} has inconsistent block and Krylov timing')
    cycles = raw.get('cycles') or []
    return dict(size=str(m['size']), name=name, source=source, scale=scale, profile=str(m['profile']),
                placement=str(m.get('placement','default')), ranks=int(m['ranks']), steps=int(m['steps']),
                reuse=int(m['reuse']), sha=str(m['sha256']), profile_sha=str(m.get('profile_sha256','')),
                vals=values, probes=p, interface=interface(prefix,path.with_name(prefix+'.json')),
                duration=window_time(path.with_name(prefix+'-sol.csv'),int(m['steps'])),
                errors=fields(path.with_name(prefix+'.json')),
                config=configuration(path.with_name(prefix+'-opts.json')),
                cycles=len(cycles) if cycles else None,
                series=[[int(x['step']),int(x['ksp']),x.get('outer_s')] for x in history])


def read_levels(aux):
    collections = []
    for path in sorted(aux.glob('*-mg.csv')):
        size = path.name.split('-')[0]
        groups = defaultdict(list)
        with path.open(encoding='utf-8-sig',newline='') as stream:
            for x in csv.DictReader(stream):
                groups[(x['np'],x['global_rows'],x['functions'],x['levels'])].append(x)
        for (np,rows,functions,n),group in groups.items():
            first = [r for r in group if r['level']=='0']
            cycles = sum(int(r['cycles']) for r in first)
            if cycles<=0 or len(group)!=int(n)*len(first):
                raise ValueError(f'incomplete hierarchy in {path}')
            def usec(key,subset):
                return sum(float(r[key+'_mean_s']) for r in subset)*1e6/cycles
            data = []
            for i in range(int(n)):
                subset = [r for r in group if int(r['level'])==i]
                fields = {k:usec(k,subset) for k in LEVEL_KEYS[:-1]}
                fields['level'] = i
                for k in ('rows','nnz'):
                    fields[k] = [min(int(t[k]) for t in subset),max(int(t[k]) for t in subset)]
                fields['mib'] = max(sum(int(t[k]) for k in ('matrix_bytes','p_bytes','r_bytes'))
                                    for t in subset)/2**20
                data.append(fields)
            collections.append(dict(size=size,rows=int(rows),ranks=int(np),functions=int(functions),
                                    generations=len(first),cycles=cycles,cycle=usec('cycle',first),
                                    setup=sum(float(t['setup_mean_s']) for t in first),levels=data))
    return collections


def build(results, aux, out):
    paths = sorted([*results.glob('*-data.json'),*results.glob('*-prod.json')])
    partial = {t.name.removesuffix('-partial.json') for t in results.glob('*-partial.json')}
    runs = []
    excluded = len(partial)
    for path in paths:
        if path.stem.rsplit('-',1)[0] in partial:
            continue
        try:
            runs.append(read_run(path))
        except (ValueError,KeyError,TypeError) as err:
            print(f'Excluded {path.name}: {err}')
            excluded += 1
    if not runs:
        raise ValueError(f'no result records in {results}')
    manifest = results/'baseline.txt'
    base = manifest.read_text(encoding='utf8').split() if manifest.is_file() else []
    states = dict(runs=runs,levels=read_levels(aux),excluded=excluded,baseline=base[0] if base else '')
    payload = json.dumps(states,ensure_ascii=False,allow_nan=False,separators=(',',':'))
    out.parent.mkdir(parents=True,exist_ok=True)
    html = PAGE.replace('/*SCRIPT*/',SCRIPT).replace('/*JSON*/',payload.replace('<',r'\u003c'))
    out.write_text(html,encoding='utf8')
    print(f"{out}   {len(runs)} runs   {len(states['levels'])} AMG hierarchies")


PAGE = r"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8"><title>FSI · 选择性刷新与多级预条件</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; script-src 'unsafe-inline'; style-src 'unsafe-inline'">
<style>
:root{--ink:#112f39;--muted:#526b73;--line:#dbe5e7;--paper:#f3f6f6;--a:#50679f;--b:#008371;--warn:#9f5223}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font:14px/1.65 "Segoe UI","Microsoft YaHei",sans-serif;font-variant-numeric:tabular-nums}
main,header>div{max-width:1260px;margin:auto;padding:0 26px}
header{background:#0d3440;color:#fff;padding:31px 0 22px}
header p,header a{color:#c7dee1}
h1{font-size:clamp(22px,3.3vw,36px);font-weight:600;letter-spacing:.02em;line-height:1.3;margin:8px 0}
.kicker{font-size:11px;font-weight:700;color:#72dac8;letter-spacing:.21em}
nav{display:flex;gap:9px 24px;flex-wrap:wrap;margin-top:18px;font-size:13px}
a{color:var(--b);text-decoration:none}a:hover{text-decoration:underline}
section{background:white;margin:18px 0;padding:20px 22px 24px;border:1px solid var(--line);border-radius:14px;scroll-margin:24px}
h2,h3,p{margin:0 0 9px}
h2{font-size:20px;font-weight:650;letter-spacing:.01em}
h2 span{color:var(--b);font:600 13px monospace;margin-right:10px}
h3{font-size:15px;margin-top:16px}
small,.note{font-size:12px;color:var(--muted);display:block;overflow-wrap:anywhere}
.filters,.pair,.tiles,.duo{display:grid;gap:16px}
.filters{grid-template-columns:1fr 1.4fr 1fr;align-items:end}
.pair,.duo{grid-template-columns:repeat(2,minmax(0,1fr));margin-top:12px}
label{font-size:12px;font-weight:600;color:var(--muted);min-width:0;display:block}
select,button{font:inherit;cursor:pointer;color:var(--ink)}
select{font-size:14px;font-weight:500;background:#fff;width:100%;min-width:0;border:1px solid #b7cacd;padding:9px;border-radius:7px;margin-top:4px}
select:focus-visible,button:focus-visible{outline:3px solid #d79639}
button{border:0;background:transparent;color:var(--b);padding:3px 5px;text-decoration:underline;text-underline-offset:3px}
button:hover{background:#d9f2eb}
.tiles{grid-template-columns:repeat(4,minmax(0,1fr));gap:10px;margin:16px 0}
.tile{border:1px solid var(--line);padding:15px;border-radius:10px}
.tile b{display:block;font-size:clamp(19px,2.1vw,27px);font-weight:610;overflow-wrap:anywhere}
.tile strong{font-size:12px}
.good{color:var(--b)}.worse{color:var(--warn)}
.callout{font-size:13px;background:#eef7f5;border-radius:8px;padding:12px 14px;border-left:3px solid var(--b);margin:14px 0;overflow-wrap:anywhere}
.box{border:1px solid var(--line);border-radius:9px;padding:14px;min-width:0}
.scroll{overflow:auto;max-height:450px;border-bottom:1px solid var(--line)}
table{width:100%;border-collapse:collapse;white-space:nowrap;text-align:right;font-size:13px}
th,td{padding:7px 10px;border-top:1px solid #e6edee}
th{font-weight:600;font-size:12px;position:sticky;top:0;background:#eff4f5;color:#33515c;z-index:1}
th:first-child,td:first-child{text-align:left}
tr.active{background:#e1f4ee}tr.ref{background:#edf0fb}
tbody tr:hover{background:#f3f7f8}
.legend{display:flex;flex-wrap:wrap;gap:5px 16px;font-size:12px;color:var(--muted);margin:8px 0}
i.key{width:10px;height:10px;display:inline-block;border-radius:3px;margin-right:5px}
.stacks{display:grid;grid-template-columns:68px 1fr 90px;gap:10px;align-items:center;margin:10px 0;font-size:13px}
.track,.stack{height:23px;background:#f1f4f6;border-radius:4px;overflow:hidden;display:flex}
.stack{background:transparent}
.stacks b{text-align:right;font-weight:600}
.chart{overflow:auto}
svg{display:block;width:100%;min-width:470px;height:auto;max-height:340px}
svg text{font:12px "Segoe UI","Microsoft YaHei",sans-serif;fill:var(--muted)}
circle.pick{cursor:pointer;stroke:#fff;stroke-width:1.5px}
circle.pick:hover{stroke:#0d3440;stroke-width:3px}
footer{margin:22px 0 32px;font-size:12px;color:var(--muted)}
#baseline{border-left:5px solid var(--a)}#candidate{border-left:5px solid var(--b)}
[hidden]{display:none!important}
@media(max-width:800px){main,header>div{padding:0 13px}section{padding:16px 13px}.duo,.pair{grid-template-columns:1fr}.tiles{grid-template-columns:1fr 1fr}.filters{grid-template-columns:1fr 1fr}.filters>:nth-child(2){grid-column:1/-1;grid-row:2}.stacks{grid-template-columns:42px 1fr 72px;gap:6px;font-size:11px}}
@media print{body{background:white}section{break-inside:avoid}.scroll{max-height:none}.chart, .scroll{overflow:visible}nav{display:none}}
</style></head>
<body>
<header><div><div class="kicker">EONSIM &nbsp; / &nbsp; MONOLITHIC FSI</div>
<h1>局部刷新与多级预条件</h1><p id="headline"></p>
<nav><a href="#overview">方案对照</a><a href="#ranking">用时与内存</a><a href="#physical">计算精度</a>
<a href="#blocks">Krylov 与子块</a><a href="#pressure">压力误差</a><a href="#refresh">刷新与粗空间</a>
<a href="#levels">AMG 层级</a><a href="#scaling">强扩展</a></nav></div></header>
<main>
<section id="overview">
<div class="filters">
<label>单元网格<select id="mesh"></select></label>
<label>计时口径与独立窗口<select id="window"></select></label>
<label>并行规模<select id="ranks"></select></label>
</div>
<div class="pair"><label>对照 A<select id="baseline"></select></label><label>候选 B<select id="candidate"></select></label></div>
<div id="overviewBody"></div>
</section>
<section id="ranking">
<div class="pair"><h2><span>01</span>耗时分布与内存</h2><label>排名依据<select id="order"><option value="wall_s">完整求解时间</option><option value="linear_s">线性求解时间</option><option value="peak_rss_gib">峰值 RSS 合计</option><option value="ksp">外层迭代次数</option></select></label></div>
<div id="rankBody"></div></section>
<section id="physical"><h2><span>02</span>末场与历程差异</h2>
<div id="fieldBody"></div></section>
<section id="blocks"><h2><span>03</span>外层 Krylov 与分块计时</h2>
<p class="note">下面的各个诊断面板独立选轮。网格与上方联动，计时和误差均来自所示轮次。</p>
<div class="filters"><label>诊断窗口<select id="blockWindow"></select></label><label>诊断 A<select id="blockA"></select></label><label>诊断 B<select id="blockB"></select></label></div>
<div id="blockBody"></div></section>
<section id="pressure"><h2><span>04</span>压力 Schur 补的方向误差</h2>
<div class="filters"><label>探针方向<select id="probe"></select></label><label>独立诊断轮<select id="audit"></select></label><label>比较指标<select id="error"></select></label></div>
<div id="auditBody"></div></section>
<section id="refresh"><h2><span>05</span>局部刷新与冻结空间</h2>
<div class="pair"><label>刷新记录<select id="events"></select></label><label>粗空间或增量秩<select id="coarse"></select></label></div>
<div class="duo"><div id="eventBody"></div><div id="coarseBody"></div></div></section>
<section id="levels"><h2><span>06</span>原生 BoomerAMG 逐层剖析</h2>
<label>基线插桩诊断的层次结构<select id="hierarchy"></select></label><div id="levelBody"></div></section>
<section id="scaling"><h2><span>07</span>单节点强扩展</h2>
<label>同一窗口下的并行试验<select id="scale"></select></label><div id="scaleBody"></div></section>
<footer>本页完全离线。方案排序只比较相同网格、步数、秩数和计时口径的独立试验。单个窗口不代表完整心动周期。RSS 采样可能重复计算共享页或漏掉瞬时峰值。空项表示本批没有可用数据。</footer>
</main>
<script type="application/json" id="payload">/*JSON*/</script>
<script>/*SCRIPT*/</script></body></html>"""


SCRIPT = r"""'use strict';
const $=id=>document.getElementById(id);
const data=JSON.parse($('payload').textContent);
const modes={prod:'生产计时',diag:'分块诊断',audit:'压力诊断',full:'完整 Schur 诊断',mg:'AMG 插桩'};
const grids={'34':'34 万 · 336,428 单元','257':'257 万 · 2,575,978 单元'};
const A='#50679f',B='#008371',gold='#bd733b',ink='#163946';
const esc=x=>String(x).replace(/[&<>"']/g,ch=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]));
const ok=Number.isFinite, vals=a=>a.filter(ok), sum=a=>a.reduce((s,x)=>s+x,0);
const avg=a=>a.length?sum(a)/a.length:null, extrema=a=>a.length?Math.max(...a):null;
const mean=(a,key)=>avg(vals(a.map(x=>x[key])));
const num=(x,n=3)=>ok(x)?x.toLocaleString('en-US',{maximumFractionDigits:n,minimumFractionDigits:n}):'—';
const sci=v=>ok(v)?(v===0?'0':v.toExponential(2)):'—';
const nice=v=>!ok(v)?'—':v===0?'0':Math.abs(v)<.001?sci(v):num(v,Math.abs(v)<1?4:Math.abs(v)<100?2:1);
const pct=v=>!ok(v)?'—':nice(v*100)+'%';
const ratio=(a,b)=>ok(a)&&ok(b)&&b!==0?a/b:null;
const unique=a=>[...new Set(a)];
const html=(id,s)=>{$(id).innerHTML=s};
function select(id,entries,preferred){
  const box=$(id);
  box.innerHTML=entries.length?entries.map(([v,t])=>'<option value="'+esc(v)+'">'+esc(t)+'</option>').join(''):'<option value="">暂无记录</option>';
  box.disabled=!entries.length;
  const hit=entries.find(e=>String(e[0])===String(preferred));
  box.value=entries.length?String((hit||entries[0])[0]):'';
}
const note=s=>'<p class="note">'+s+'</p>';
const callout=s=>'<div class="callout">'+s+'</div>';
const noRecords=s=>callout(s+'。本轮未测项目不按零值处理。');
function table(headers,rows,classes=[]){
  return '<div class="scroll"><table><thead><tr>'+headers.map(x=>'<th>'+x+'</th>').join('')+
  '</tr></thead><tbody>'+rows.map((row,i)=>'<tr class="'+(classes[i]||'')+'">'+row.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
}
const badge=(color,t)=>'<span><i class="key" style="background:'+color+'"></i>'+esc(t)+'</span>';
const legend=items=>'<div class="legend">'+items.map(([label,color])=>badge(color,label)).join('')+'</div>';
function change(before,after){
  if(!(before>0)||!ok(after))return '—';
  const v=after/before-1;
  return '<strong class="'+(v<0?'good':v>0?'worse':'')+'">'+(v>0?'+':'')+num(100*v,2)+'%</strong>';
}
const card=(label,value,extra)=>'<div class="tile"><small>'+label+'</small><b>'+value+'</b>'+extra+'</div>';
function stacks(parts,rows,unit='s'){
  const top=Math.max(...rows.map(r=>sum(r[1])),1e-15);
  return legend(parts)+rows.map(([name,row])=>'<div class="stacks"><span>'+esc(name)+'</span><div class="track">'+
    row.map((v,i)=>'<span title="'+esc(parts[i][0])+' '+nice(v)+' '+unit+'" style="background:'+parts[i][1]+';width:'+100*Math.max(0,v)/top+'%"></span>').join('')+
    '</div><b>'+nice(sum(row))+' '+unit+'</b></div>').join('');
}
// Each series has [x, y, tooltip, optional selection id] points in measured units.
function plot(series,xlabel,ylabel,scatter=false){
  const items=series.map(([label,color,points])=>[label,color,points.filter(p=>ok(p[0])&&ok(p[1]))]).filter(r=>r[2].length);
  if(!items.length)return noRecords('没有可绘制的观测');
  const all=items.flatMap(z=>z[2]),xs=all.map(p=>p[0]),ys=all.map(p=>p[1]);
  let x0=Math.min(...xs),x1=Math.max(...xs),y0=scatter?Math.min(...ys):Math.min(0,...ys),y1=Math.max(...ys);
  if(x1===x0){x0-=.5;x1+=.5}
  if(y1===y0){y1+=Math.max(1,Math.abs(y1)*.02)}
  if(scatter){let margin=(x1-x0)*.07;x1+=margin;x0-=margin;y0-=.15*(y1-y0)}
  y1+=.1*(y1-y0);
  const X=v=>78+565*(v-x0)/(x1-x0),Y=v=>236-196*(v-y0)/(y1-y0);
  let out='<div class="chart"><svg role="img" aria-label="'+esc(ylabel+' · '+xlabel)+'" viewBox="0 0 680 286"><text x="10" y="18">'+esc(ylabel)+'</text>';
  for(let k=0;k<=4;k++){
    const v=y0+(y1-y0)*k/4,y=Y(v);
    out+='<path d="M78 '+y+'H643" stroke="#e2eaec"/><text x="70" y="'+(y+4)+'" text-anchor="end">'+nice(v)+'</text>';
  }
  for(let k=0;k<=4;k++){
    const v=x0+(x1-x0)*k/4;
    out+='<text x="'+X(v)+'" y="257" text-anchor="middle">'+(scatter?num(v,3):Number(v.toFixed(2)))+'</text>';
  }
  out+='<text x="360" y="281" text-anchor="middle">'+esc(xlabel)+'</text>';
  for(const [label,color,pts] of items){
    if(!scatter)out+='<polyline fill="none" stroke="'+color+'" stroke-width="2.2" points="'+pts.map(p=>X(p[0])+','+Y(p[1])).join(' ')+'"/>';
    for(const [x,y,t,id] of pts){
      const at=ok(id)?' class="pick" data-id="'+id+'"':'';
      out+='<circle fill="'+color+'" cx="'+X(x)+'" cy="'+Y(y)+'" r="'+(scatter?6:pts.length>80?1.4:3.1)+'"'+at+
        '><title>'+esc(t||label+' · '+x+' · '+nice(y))+'</title></circle>';
    }
  }
  return legend(items)+out+'</svg></div>';
}
const runs=data.runs;
const buckets=new Map();
for(const [idx,r] of runs.entries()){
  r.idx=idx;
  r.win=r.source+'-'+r.steps+(r.scale?'-scale':'');
  const key=JSON.stringify([r.size,r.win,r.ranks,r.profile,r.reuse,r.placement,r.sha,r.profile_sha]);
  if(!buckets.has(key))buckets.set(key,[]);
  buckets.get(key).push(r);
}
const groups=[...buckets.values()].map((reps,id)=>{
  const r=reps[0], fields=unique(reps.flatMap(x=>Object.keys(x.vals)));
  const m=Object.fromEntries(fields.map(k=>[k,mean(reps.map(x=>x.vals),k)]));
  const times=reps.map(x=>x.vals.wall_s).sort((a,b)=>a-b),n=times.length;
  return {...r,reps,id,m,n,lo:times[0],hi:times[n-1],median:(times[Math.floor(n/2)]+times[Math.floor((n-1)/2)])/2,
    sd:n>1?Math.sqrt(sum(times.map(t=>(t-m.wall_s)**2))/(n-1)):null};
});
function shortConfig(r){
  const c=r.config||{},list=[];
  const fields=[['压力检查间隔','P'],['结构刷新间隔','S'],['ALE 刷新间隔','ALE'],['增量秩上限','Δr']];
  for(const [key,prefix] of fields)if(+c[key]>0)list.push(prefix+' '+c[key]);
  if(c['结构校正'])list.push(c['结构校正']+' '+(c['粗空间秩上限']||''));
  return list.length?' · '+list.join(' / '):'';
}
function abbrev(value,digests){
  if(!value)return '—';
  let n=8;
  while(n<value.length&&digests.some(x=>x!==value&&x.startsWith(value.slice(0,n))))++n;
  return value.slice(0,n);
}
const binaries=unique(runs.map(x=>x.sha));
for(const r of runs){
  const same=runs.filter(x=>x.win===r.win&&x.profile===r.profile&&x.size===r.size&&x.sha===r.sha&&x.reuse===r.reuse&&x.ranks===r.ranks&&x.placement===r.placement);
  const signatures=unique(same.map(x=>x.profile_sha||''));
  r.signature=abbrev(r.sha,binaries)+(signatures.length>1?' / 配置 '+abbrev(r.profile_sha,signatures):'');
}
const label=r=>r.profile+shortConfig(r)+' · 复用 '+r.reuse+' · '+r.placement+' · '+runs[r.idx].signature;
const windowLabel=r=>modes[r.source]+' · '+r.steps+' 步'+(r.scale?' · 扩展':'');
const trial=r=>label(r)+' / '+r.name+' · '+r.steps+' 步 · '+r.ranks+' 秩';
const options=rs=>rs.map(r=>[r.idx,trial(r)]);
function priority(r){
  if((r.profile==='base'||r.profile===r.size+'-base')&&r.reuse===(r.size==='34'?12:480))return 0;
  if(['ref','ru480','base',r.size+'-base'].includes(r.profile))return 1;
  if(r.name==='ref'||r.name==='sref'||r.name==='ref500')return 2;
  return 3;
}
const byRef=(a,b)=>priority(a)-priority(b)||
  Number(b.placement==='default')-Number(a.placement==='default')||
  Number(b.sha===data.baseline)-Number(a.sha===data.baseline)||
  (b.n||1)-(a.n||1)||a.profile.localeCompare(b.profile);
let pool=[],local=[],aa,bb,diagnostics=[],activeLevels=[],scaleSets=[];
function setup(){
  const sizes=unique(runs.map(r=>r.size)).sort((a,b)=>Number(b)-Number(a));
  select('mesh',sizes.map(s=>[s,grids[s]||s]),sizes[0]);
  const prod=runs.filter(r=>r.source==='prod'&&!r.scale).length,scale=runs.filter(r=>r.scale).length;
  $('headline').textContent=runs.length+' 轮有效计算　·　'+prod+' 轮生产计时　·　'+(runs.length-prod-scale)+' 轮诊断　·　'+scale+' 轮扩展试验'+
    (data.excluded?'　·　已排除 '+data.excluded+' 份不完整或未通过的记录':'');
  meshChanged();
}
function meshChanged(){
  local=runs.filter(r=>r.size===$('mesh').value);
  const score=r=>(r.scale?500:0)+Object.keys(modes).indexOf(r.source)*100+(r.steps===200?0:r.steps>=500?5:20);
  const comparable=r=>groups.filter(q=>r.size===q.size&&q.win===r.win&&q.ranks===r.ranks).length>1;
  const list=[...local].sort((a,b)=>Math.floor(score(a)/100)-Math.floor(score(b)/100)||Number(comparable(b))-Number(comparable(a))||score(a)-score(b)||b.steps-a.steps);
  select('window',unique(list.map(r=>r.win)).map(k=>[k,windowLabel(list.find(r=>r.win===k))]),list[0].win);
  windowChanged();loadLevels();loadScale();
}
function windowChanged(){
  const rs=local.filter(r=>r.win===$('window').value);
  select('ranks',unique(rs.map(r=>r.ranks)).sort((a,b)=>b-a).map(n=>[n,n+' MPI 进程']),rs[0].size==='34'?64:128);
  ranksChanged();
}
function ranksChanged(){
  pool=groups.filter(g=>g.size===$('mesh').value&&g.win===$('window').value&&g.ranks===+$('ranks').value).sort(byRef);
  const entries=pool.map(g=>[g.id,label(g)+' · '+g.n+' 轮']);
  const best=[...pool].sort((a,b)=>Number(b.n>=3)-Number(a.n>=3)||a.m.wall_s-b.m.wall_s);
  select('baseline',entries,pool[0].id);
  select('candidate',entries,(best.find(g=>g.id!==pool[0].id)||best[0]).id);
  compare();
}
function compare(){
  aa=groups[+$('baseline').value];bb=groups[+$('candidate').value];
  const a=aa.m,b=bb.m;
  const gap=Math.max(aa.lo,bb.lo)<=Math.min(aa.hi,bb.hi);
  let msg=aa.id===bb.id?'当前两列为同一个方案。':aa.source!=='prod'?'当前为诊断轮，计时包含监测开销。不可直接用于生产排名。':
    aa.scale||aa.steps<200?'该窗口用于筛选或并行扩展，不计入正式的长时程比较。':
    Math.min(aa.n,bb.n)<3?'独立轮数不足三轮，暂不判断稳定提速。':
    gap?'两组用时范围重叠，当前实测表现接近。':'两组用时范围未重叠。差异按各自独立重复的均值计算。';
  const costs=x=>ratio(x.ksp_solve_s*1000,x.ksp);
  let text='<div class="tiles">'+[['整体求解 · 秒','wall_s',3],['线性求解 · 秒','linear_s',3],['Krylov 迭代','ksp',0],['峰值 RSS 合计 · GiB','peak_rss_gib',3]].map(([name,key,d])=>
    card(name,num(b[key],d),change(a[key],b[key])+'<small>A　'+num(a[key],d)+'</small>')).join('')+'</div>'+callout(msg);
  const part=x=>[x.assembly_s,x.linear_s,x.wall_s-x.assembly_s-x.linear_s];
  if([a,b].every(x=>part(x)[2]>=0)){
    text+=stacks([['装配','#5496bd'],['线性求解',B],['其他','#d8b471']],[['A',part(a)],['B',part(b)]]);
  }else{text+=note('独立阶段最大秩之和超过总体，未绘制互斥分解。')}
  text+=note('其他为整体减去装配和线性阶段后的差额。各阶段取最大秩，内核、写入和 PC 建立均为子计时，不重复叠加。');
  const metrics=[['整体求解','wall_s'],['装配','assembly_s'],['　单元内核','kernel_s'],['　矩阵写入','insert_s'],['线性求解','linear_s'],
    ['　PC 建立','pc_setup_s'],['　KSP 求解','ksp_solve_s']];
  text+='<div class="duo"><div>'+table(['阶段 · 秒','A','B','B / A 变化'],metrics.map(([l,k])=>[l,num(a[k]),num(b[k]),change(a[k],b[k])]))+'</div>';
  const counts=[['线性修正',a.snes,b.snes],['外层迭代',a.ksp,b.ksp],['迭代 / 修正',ratio(a.ksp,a.snes),ratio(b.ksp,b.snes)],['毫秒 / 迭代',costs(a),costs(b)]];
  text+='<div>'+table(['迭代成本', 'A','B','B / A 变化'],counts.map(([l,x,y])=>[l,nice(x),nice(y),change(x,y)]));
  const d1=(b.ksp-a.ksp)*costs(a)/1000,d2=b.ksp*(costs(b)-costs(a))/1000;
  if(ok(costs(a))&&ok(costs(b))){
    text+=note('以 A 的平均单次成本计算，迭代次数变化贡献 '+num(d1)+' s。按 B 的次数计算，单次成本变化贡献 '+num(d2)+' s。二者合计对应 KSP 求解时间差。');
    if(a.ksp_solve_s>0)text+=stacks([['相对 A 的迭代次数',A],['相对 A 的每次成本',B]],
      [['次数',[100*b.ksp/a.ksp,0]],['成本',[0,100*costs(b)/costs(a)]]],'%');
  }
  const dt=unique(vals([...aa.reps,...bb.reps].map(r=>r.duration)));
  const timeRange=dt.length?'接受步时长合计 '+dt.join(' / ')+' s。':'本批未附完整物理时程。';
  text+='</div></div>'+note('每轮 '+aa.steps+' 步。'+timeRange+'每轮从初值重新推进。');
  if([...aa.reps,...bb.reps].some(r=>r.vals.unused>0))text+=callout('所选记录含未消费的命令行参数。解释差异前请核对原始日志。');
  const keys=unique([aa,bb].flatMap(g=>g.reps.flatMap(r=>Object.keys(r.config||{}))));
  if(keys.length){
    const value=(g,k)=>unique(g.reps.map(r=>r.config?.[k]||'—')).map(esc).join(' / ');
    const settings=keys.map(k=>[esc(k),value(aa,k),value(bb,k)]).sort((x,y)=>Number(y[1]!==y[2])-Number(x[1]!==x[2]));
    text+='<details><summary>核对启动配置 · '+settings.filter(z=>z[1]!==z[2]).length+' 项差异</summary>'+
      note('优先列出不同的显式请求值。未传参数以横线表示，实际启用状态应结合诊断面板确认。')+
      table(['配置项','对照 A','候选 B'],settings,settings.map(z=>z[1]!==z[2]?'active':''))+'</details>';
  }
  html('overviewBody',text);
  ranking();accuracy();loadBlocks();loadAudit();loadEvents();
}
function ranking(){
  const key=$('order').value||'wall_s';
  const list=[...pool].sort((x,y)=>x.m[key]-y.m[key]);
  const point=g=>[g.m.peak_rss_gib,g.m.wall_s,label(g)+' · '+num(g.m.peak_rss_gib)+' GiB · '+num(g.m.wall_s)+' s',g.id];
  let text=note('按同一口径排序。点击图中圆点或表格中的方案名切换候选 B。标准差为样本标准差。每组使用同一程序、配置、布局与复用上限。');
  if(aa.source==='prod'&&!aa.scale&&aa.steps>=200){
    const formal=list.filter(g=>g.n>=3);
    if(!formal.length)text+=callout('还没有配置达到三轮长时程计时，表中仅展示已完成的样本。');
    else{
      const fastest=[...formal].sort((x,y)=>x.m.wall_s-y.m.wall_s)[0];
      const close=formal.filter(g=>g!==fastest&&g.lo<=fastest.hi&&g.hi>=fastest.lo);
      text+=callout('至少三轮的配置中，整体均值最低为 '+esc(label(fastest))+'，用时 '+num(fastest.m.wall_s)+' s。'+
        (close.length?'另有 '+close.length+' 个配置的耗时范围与之重叠。':formal.length===1?'目前仅这一组达到三轮。':''));
    }
  }
  text+=plot([['其他方案','#99b3bb',list.filter(g=>g!==aa&&g!==bb).map(point)],['对照 A',A,[point(aa)]],['候选 B',B,[point(bb)]]],
    '峰值 RSS 合计均值 · GiB','整体求解均值 · s',true);
  text+=table(['方案与复用上限','轮次','均值 s','中位数','最小','最大','标准差','线性 s','迭代数','RSS GiB'],
    list.map(g=>['<button data-id="'+g.id+'">'+esc(label(g))+'</button>',g.n,num(g.m.wall_s),num(g.median),num(g.lo),num(g.hi),num(g.sd),num(g.m.linear_s),nice(g.m.ksp),num(g.m.peak_rss_gib)]),
    list.map(g=>g===bb?'active':g===aa?'ref':''));
  if(list.some(g=>ok(g.m.rank_peak_kib)||ok(g.m.sampled_pss_kib))){
    const maxKey=(g,k)=>{const v=extrema(vals(g.reps.map(r=>r.vals[k])));return v==null?'—':num(v/1048576);};
    text+='<details><summary>核对各轮中最高的内存采样值</summary>'+table(['方案','单进程 RSS 峰值 GiB','全部进程 RSS GiB','PSS 采样 GiB'],list.map(g=>[esc(label(g)),maxKey(g,'rank_peak_kib'),num(extrema(g.reps.map(r=>r.vals.peak_rss_gib))),maxKey(g,'sampled_pss_kib')]))+'</details>';
  }
  html('rankBody',text);
}
function accuracy(){
  const labels=unique([...aa.reps,...bb.reps].flatMap(r=>Object.keys(r.errors)));
  const record=g=>g.reps.map(r=>esc(r.name)).join('，')+'　程序 SHA-256 '+esc(g.sha)+
    (g.profile_sha?'　配置 SHA-256 '+esc(g.profile_sha):'');
  let text=note('A　'+record(aa))+note('B　'+record(bb));
  text+=table(['验收记录','A','B'],[['最大真残差 / 验收阈值',...[aa,bb].map(g=>num(extrema(g.reps.map(r=>r.vals.max_residual_ratio)),8))],
    ['有差异文件的轮数',...[aa,bb].map(g=>g.reps.filter(r=>Object.keys(r.errors).length).length+' / '+g.n)]]);
  if(labels.length){
    const worst=(g,k,i)=>sci(extrema(vals(g.reps.map(r=>r.errors[k]?.[i]))));
    text+=note('显示各自相对同网格参考计算的最坏差异，不能作为 A 与 B 的直接场差。质量残差、通量、压力面及平衡记录来自全历程，其余为末场。参考量近零时优先看绝对差。');
    text+=table(['量','A 相对 L2','B 相对 L2','A 最大绝对差','B 最大绝对差','B 最大相对差','B 近零处绝对差'],labels.map(k=>[esc(k),worst(aa,k,0),worst(bb,k,0),worst(aa,k,1),worst(bb,k,1),worst(bb,k,3),worst(bb,k,4)]));
  }else text+=noRecords('所选记录未附同窗口末场差异文件');
  const gapLabels={displacement:'界面位移最大差',velocity:'流固速度最大差',mesh_velocity:'网格与结构速度最大差',
    free_net_l2:'自由分量残量 L2',free_normalized:'自由分量归一化不平衡',reaction_l2:'约束反力 L2',
    net_l2:'全部分量残量 L2',normalized:'含约束的归一化残量'};
  const peak=(g,k)=>extrema(vals(g.reps.map(r=>r.interface?.[k])));
  const gaps=Object.keys(gapLabels).filter(k=>[aa,bb].some(g=>ok(peak(g,k))));
  if(gaps.length){
    text+='<h3>界面连续性与作用平衡</h3>'+table(['独立核验','A','B'],gaps.map(k=>[gapLabels[k],sci(peak(aa,k)),sci(peak(bb,k))]));
    text+=note('连续性在末场共用活动节点核对。自由分量按结构约束的标签与方向筛选，以两侧各自力范数之和归一化。全部分量包含支座反力。按各轮观测最大值统计。');
  }
  html('fieldBody',text);
}

const byMatch=(r,g)=>r.profile===g.profile&&r.reuse===g.reuse&&r.ranks===g.ranks&&r.placement===g.placement&&r.sha===g.sha;
function loadBlocks(){
  diagnostics=local.filter(r=>!r.scale&&r.vals.outer_traced&&r.source!=='prod').sort(byRef);
  const key=r=>r.win+'/'+r.ranks;
  const choices=unique(diagnostics.map(key)).map(k=>{
    const r=diagnostics.find(x=>key(x)===k);
    return [k,windowLabel(r)+' · '+r.ranks+' 秩'];
  });
  const best=diagnostics.find(r=>key(r)===key(bb))||
    diagnostics.find(r=>r.source==='diag'&&r.steps===bb.steps&&r.ranks===bb.ranks)||
    diagnostics.find(r=>r.source==='diag');
  select('blockWindow',choices,best?key(best):'');
  blockChanged();
}
function blockChanged(){
  const rs=diagnostics.filter(r=>r.win+'/'+r.ranks===$('blockWindow').value);
  const a=rs.find(r=>byMatch(r,aa))||rs[0];
  const b=rs.find(r=>byMatch(r,bb))||rs.find(r=>r!==a)||a;
  select('blockA',options(rs),a?.idx);
  select('blockB',options(rs),b?.idx);
  showBlocks();
}
function showBlocks(){
  if($('blockA').disabled){html('blockBody',noRecords('没有带外层细分的诊断'));return}
  const a=runs[+$('blockA').value],b=runs[+$('blockB').value];
  let text=note('诊断表采用单轮的进程累计均值和最大值。每行包括该操作内部的通信。不同操作可能在不同进程上达到最大值。');
  if(!byMatch(a,aa)||!byMatch(b,bb)||aa.steps!==a.steps)text+=callout('当前诊断组合与顶部对照不同。请按这里显示的试验名称、进程数和步数读取结果。');
  const sub=[['速度','velocity'],['压力','pressure'],['流体其余','fluid_other'],['结构','solid'],['ALE','ale'],['PC 其余','pc_other']];
  const op=[['整体切线 SpMV','outer_spmv'],['点积','outer_dot'],['范数','outer_norm'],['MPI 归约','outer_reduce'],['向量更新','outer_update'],['缩放','outer_scale'],['其余','outer_rest']];
  const colors=['#4685a1','#288c79','#90beb8','#525c95','#bc7a43','#b7b1a6'];
  text+=stacks(sub.map(([label],i)=>[label,colors[i]]),[a,b].map((r,i)=>[i?'B':'A',sub.map(([,k])=>r.vals[k+'_mean_s'])]));
  const one=([l,k])=>{
    const m=k+'_mean_s',count=b.vals[({ale:'ale_pc_calls',solid:'solid_pc_calls',pc:'outer_pc_calls'})[k]||k+'_calls'];
    return [l,num(a.vals[m],4),num(b.vals[m],4),change(a.vals[m],b.vals[m]),num(b.vals[k+'_max_s'],4),
            num(ratio(b.vals[k+'_max_s'],b.vals[m]),2),num(count,0),count?nice(1e6*b.vals[m]/count):'—'];
  };
  text+=table(['诊断事件','A 均值 s','B 均值 s','变化','B 最大 s','B 最大 / 均值','B 调用','B 微秒 / 次'],
              [...sub,['预条件器合计','pc'],...op,['外层总计','outer']].map(one));
  if(a.series.length||b.series.length)
    text+='<h3>逐步迭代数</h3>'+plot([['A',A,a.series],['B',B,b.series]].map(([l,c,x])=>[l,c,x.map(([step,n,t])=>[step,n,'步 '+step+' · '+n+' 次 · 外层 '+num(t,4)+' s'])]),'时间步','Krylov 迭代数');
  html('blockBody',text);
}
const directions={residual:'真实压力右端',constant:'常量',smooth:'低频平滑',high:'高频',holdout:'预留方向',independent:'独立正弦'};
const fullGaps={full_error:'保留近似对完整耦合',target_gap_rel:'节点速度逆与结构求解对完整耦合',two_solve_gap_rel:'双求解对完整耦合'};
const errNames={...fullGaps,full_true_rel:'完整参考真残差',
  schur_rel:'保留近似对节点速度逆与结构求解',interface_schur_rel:'界面项误差',d_rel:'压力块变化',chb_rel:'节点速度项变化',
  coupling_rel:'界面耦合变化',local_inverse_rel:'局部逆近似',wall_rel:'结构响应差异',base_pc_res:'基础 PC 作用残差',
  nodal_rel:'节点速度逆与结构求解对双求解',two_solve_rel:'保留近似对双求解',solve_rel:'结构参考真残差',velocity_true:'速度参考真残差'};
function samples(r){
  const rows=new Map();
  for(const q of [...(r.probes.trace_drift||[]),...(r.probes.pressure_audit||[])]){
    const tag=q.probe+'@'+q.correction;
    rows.set(tag,{...rows.get(tag),...q});
  }
  // The two logs both name their action error schur_rel, with different references.
  for(const q of r.probes.full_schur_audit||[]){
    if(q.valid!==1||!q.probe||!ok(q.correction))continue;
    const tag=q.probe+'@'+q.correction;
    rows.set(tag,{...rows.get(tag),probe:q.probe,correction:q.correction,full_error:q.schur_rel,
      target_gap_rel:q.target_gap_rel,two_solve_gap_rel:q.two_solve_gap_rel,full_true_rel:q.true_rel});
  }
  return [...rows.values()].sort((x,y)=>x.correction-y.correction);
}
function loadAudit(){
  const rs=local.filter(r=>r.probes.trace_drift||r.probes.pressure_audit||r.probes.full_schur_audit)
    .sort((a,b)=>b.steps-a.steps||byRef(a,b));
  const hasFull=r=>r.probes.full_schur_audit?.some(q=>q.valid===1);
  const best=rs.find(r=>r.idx===bb.idx)||rs.find(r=>byMatch(r,bb)&&hasFull(r))||
    rs.find(r=>byMatch(r,bb))||rs.find(hasFull)||rs.find(r=>r.probes.pressure_audit)||rs[0];
  select('audit',rs.map(r=>[r.idx,trial(r)+(r.probes.full_schur_audit?' · 完整 Schur':'')]),best?.idx);
  auditChanged();
}
function auditChanged(){
  const rs=$('audit').disabled?[]:samples(runs[+$('audit').value]);
  const full=rs.filter(x=>ok(x.full_error));
  const preferred=full.find(q=>q.probe==='residual')||full[0];
  select('probe',unique(rs.map(x=>x.probe)).map(k=>[k,directions[k]||k]),preferred?.probe||'residual');
  probeChanged();
}
function probeChanged(){
  const rs=$('audit').disabled?[]:samples(runs[+$('audit').value]).filter(r=>r.probe===$('probe').value);
  select('error',Object.entries(errNames).filter(([k])=>rs.some(r=>ok(r[k]))),$('error').value||'schur_rel');
  showAudit();
}
function showAudit(){
  if($('audit').disabled){html('auditBody',noRecords('尚无独立压力参考数据。刷新触发量见下节'));return}
  const r=runs[+$('audit').value],k=$('error').value;
  const full=r.probes.full_schur_audit||[],invalid=full.filter(q=>q.valid!==1);
  let text='';
  if(full.length){
    const reasons=invalid.map(q=>q.status||'未知');
    const counts=unique(reasons).map(s=>esc(s)+' × '+reasons.filter(t=>t===s).length);
    text+=callout('完整耦合参考全轮有效 '+(full.length-invalid.length)+' 次，无效 '+invalid.length+' 次'+
      (counts.length?'（'+counts.join('，')+'）':'')+'。仅有效参考计入完整耦合误差。');
  }
  if($('error').disabled){html('auditBody',text+noRecords('本轮没有可用的方向误差'));return}
  const points=samples(r).filter(v=>v.probe===$('probe').value);
  const series=key=>points.filter(q=>ok(q[key])).map(q=>[q.correction,q[key]*100,'修正 '+q.correction+' · '+pct(q[key])+' · 年龄 '+(q.age??'—')]);
  const keys=Object.keys(errNames).filter(key=>points.some(p=>ok(p[key])));
  const rows=keys.map(key=>{
    const valid=points.filter(q=>ok(q[key])),peak=valid.reduce((b,x)=>x[key]>b[key]?x:b);
    return [errNames[key],valid.length,pct(Math.sqrt(avg(valid.map(q=>q[key]**2)))),pct(peak[key]),peak.correction];
  });
  const gaps=Object.keys(fullGaps).map((key,i)=>[errNames[key],[B,A,gold][i],series(key)]);
  if(gaps.some(s=>s[2].length)){
    text+='<h3>同一完整耦合参考下的方向误差</h3>'+plot(gaps,'线性修正序号','相对误差 · %');
    text+=note('完整参考联合求解速度、结构、ALE 等全部非压力自由度。三条曲线均以完整 Schur 作用的范数归一化。参考求解须收敛且独立真残差不超过 10⁻⁸。');
  }else if(full.length)text+=note('所选方向没有通过校验的完整耦合参考。');
  text+=plot([[errNames[k],B,series(k)]],'线性修正序号','相对量 · %');
  text+=table(['独立诊断项','样本数','RMS','最大','峰值修正序号'],rows,keys.map(key=>key===k?'active':''));
  text+=note('表中“对”字后为参考。节点速度逆与结构求解采用当前节点逆和完整结构响应，界面项也用该参考归一化。双求解分别求解速度块和结构块。真残差衡量参考解的收敛性。各项不可直接相加，也不能解读成物理末场误差。');
  html('auditBody',text);
}
const kinds={parent:['整体',ink],pressure:['压力',B],solid:['结构',A],ale:['ALE','#ba6f37'],delta:['低秩','#8b62a8'],retain:['保留','#90a7ab']};
function loadEvents(){
  const rs=local.filter(r=>r.probes.selective_refresh).sort((x,y)=>y.steps-x.steps);
  select('events',options(rs),(rs.find(r=>r.idx===+$('audit').value&&!$('audit').disabled)||rs.find(r=>byMatch(r,bb))||
    rs.find(r=>r.probes.selective_refresh.some(x=>x.drift>=0))||rs[0])?.idx);
  const choices=[];
  for(const r of local){
    if(r.probes.solid_coarse)choices.push([r.idx+'-solid','结构 · '+trial(r)]);
    if(r.probes.trace_adapt)choices.push([r.idx+'-trace','界面 · '+trial(r)]);
    if(r.probes.selective_refresh?.some(t=>t.kind==='delta'))choices.push([r.idx+'-delta','增量 · '+trial(r)]);
  }
  select('coarse',choices,choices.find(([key])=>local.some(r=>r.idx===Number(key.split('-')[0])&&byMatch(r,bb)))?.[0]);
  showEvents();showCoarse();
}
function showEvents(){
  if($('events').disabled){html('eventBody',noRecords('没有刷新决策记录'));return}
  const r=runs[+$('events').value],rows=r.probes.selective_refresh;
  const tags=unique(rows.map(x=>x.kind));
  const max=Math.max(r.vals.snes,2,...rows.map(x=>x.correction));
  let marks='<div class="chart"><svg viewBox="0 0 560 '+(tags.length*28+42)+'" aria-label="预条件器刷新序号">';
  tags.forEach((tag,i)=>{
    const [name,color]=kinds[tag]||[tag,A],y=i*28+12;
    marks+='<text x="6" y="'+(y+5)+'">'+esc(name)+'</text><path d="M60 '+y+'H537" stroke="#d8e4e5"/>';
    for(const q of rows.filter(x=>x.kind===tag)){
      const x=60+477*(q.correction-1)/(max-1);
      marks+='<rect x="'+(x-1.5)+'" y="'+(y-8)+'" width="3" height="16" rx="1" fill="'+color+'"><title>修正 '+q.correction+' · '+esc(name)+'</title></rect>';
    }
  });
  marks+='<text x="60" y="'+(tags.length*28+19)+'">1</text><text x="270" y="'+(tags.length*28+19)+'">修正序号</text><text x="535" text-anchor="end" y="'+(tags.length*28+19)+'">'+max+'</text></svg></div>';
  let text='<h3>刷新位置与开销</h3>'+marks+table(['事件','次数','记录耗时 s','回退'],tags.map(k=>{
    const events=rows.filter(x=>x.kind===k),sec=vals(events.map(t=>t.seconds));
    return [esc(kinds[k]?.[0]||k),events.length,sec.length?num(sum(sec),4):'—',sum(events.map(t=>t.fallback||0))];
  }));
  const drift=rows.filter(q=>ok(q.drift)&&q.drift>=0);
  const fits=drift.filter(q=>ok(q.after_fit)&&q.after_fit>=0);
  if(drift.length){
    text+=plot([['触发漂移',gold,drift.map(q=>[q.correction,100*q.drift])],
      ['拟合后复核',B,fits.map(q=>[q.correction,100*q.after_fit,'修正 '+q.correction+' · '+pct(q.after_fit)+
        (q.fallback?' · 回退':' · 接受')])]],'线性修正序号','漂移 · %');
    text+=note('漂移在预留压力右端上检查当前节点速度逆的影响，界面项保持冻结。它用于决定是否刷新，与完整 Schur 方向误差和物理末场误差的口径不同。');
  }
  if(fits.length){
    const rms=key=>pct(Math.sqrt(avg(fits.map(q=>q[key]**2))));
    text+=table(['复核配对数','接受增量','回退至压力重建','拟合前 RMS','复核 RMS'],[
      [fits.length,fits.filter(q=>q.kind==='delta').length,fits.filter(q=>q.fallback===1).length,rms('drift'),rms('after_fit')]]);
    text+=note('仅统计同一修正中拟合前后都有测量值的样本。复核超限时使用压力重建，复核值记录的是回退前的漂移。');
  }
  html('eventBody',text);
}
function showCoarse(){
  if($('coarse').disabled){html('coarseBody',noRecords('无粗空间或增量秩记录'));return}
  const [idx,type]=$('coarse').value.split('-'),r=runs[+idx],delta=type==='delta';
  const set=delta?r.probes.selective_refresh.filter(e=>['pressure','parent','delta','retain'].includes(e.kind)):
    r.probes[type==='solid'?'solid_coarse':'trace_adapt'];
  const at=q=>delta?q.correction:q.generation,rank=q=>q.rank??0;
  let text='<h3>保留维数</h3>'+plot([['有效秩',B,set.map(q=>[at(q),rank(q)])]],delta?'线性修正序号':'数值代','向量数');
  text+=table([delta?'修正':'代','秩','覆盖率','建立记录'],set.map(q=>[at(q),rank(q),pct(q.coverage??q.captured),
    esc(q.reason||kinds[q.kind]?.[0]||(q.rebuilt?'更新':'保留'))]));
  text+=note('冻结期间的覆盖率沿用最近一次训练值。没有覆盖率定义的记录标为缺失。');
  html('coarseBody',text);
}

function loadLevels(){
  activeLevels=data.levels.filter(t=>t.size===$('mesh').value);
  select('hierarchy',activeLevels.map((t,i)=>[i,(t.functions===1?'压力':'ALE')+' · '+num(t.rows,0)+' 自由度 · '+t.ranks+' 秩 · '+t.generations+' 代']),0);
  showLevels();
}
function showLevels(){
  if($('hierarchy').disabled){html('levelBody',noRecords('未收录逐层诊断'));return}
  const t=activeLevels[+$('hierarchy').value],ls=t.levels;
  const phases=['pre','post','residual','restrict','interpolate','coarse'];
  const span=pair=>pair[0]===pair[1]?num(pair[0],0):pair.map(x=>num(x,0)).join('–');
  let text='<div class="tiles">'+card('每次 V 循环 · 微秒',num(t.cycle,1),t.cycles+' 次循环')+
    card('层次建立总时间 · 秒',num(t.setup,4),t.generations+' 次建立')+
    card('累计 Waitall 占比',pct(sum(ls.map(x=>x.waitall))/t.cycle),'事件内的等待时间')+
    card('层次深度',ls.length,'L0 为最细层')+'</div>';
  text+=stacks([['前平滑','#486898'],['后平滑','#96b2d7'],['残差','#15786c'],['限制','#74b9aa'],['插值','#c58c47'],['粗解','#945f91']],
    ls.map(l=>['L'+l.level,phases.map(key=>l[key])]),'µs');
  text+=table(['层','自由度','A 非零元','CSR MiB','前平滑','后平滑','残差','限制','插值','粗解','Waitall'],
    ls.map(l=>['L'+l.level,span(l.rows),span(l.nnz),num(l.mib,3),...phases.map(k=>num(l[k],1)),num(l.waitall,1)]));
  text+=note('时间列为各秩均值，按实际循环次数加权，单位微秒。Waitall 已计入各层事件。循环总耗时还含调度开销。CSR 取各代同层的最大有效载荷，含插值及不共享存储的限制矩阵。');
  html('levelBody',text);
}
function loadScale(){
  const map=new Map();
  for(const g of groups.filter(x=>x.scale&&x.size===$('mesh').value)){
    const key=JSON.stringify([g.profile,g.reuse,g.steps,g.source,g.placement,g.sha,g.profile_sha]);
    if(!map.has(key))map.set(key,[]);
    map.get(key).push(g);
  }
  scaleSets=[...map.values()].map(list=>list.sort((a,b)=>a.ranks-b.ranks)).sort((a,b)=>b.length-a.length);
  select('scale',scaleSets.map((list,i)=>[i,label(list[0])+' / '+windowLabel(list[0])]),0);
  showScale();
}
function showScale(){
  if($('scale').disabled){html('scaleBody',noRecords('没有专门的强扩展测试'));return}
  const rs=scaleSets[+$('scale').value],start=rs[0];
  const dof=start.size==='34'?299930:2371026;
  const speed=r=>start.m.wall_s/r.m.wall_s;
  const ideal=r=>r.ranks/start.ranks;
  let text=rs.length<2?note('相同配置和窗口仅有一个进程规模。'):plot([
    ['实际加速比',B,rs.map(r=>[r.ranks,speed(r)])],['理想加速比',A,rs.map(r=>[r.ranks,ideal(r)])]],'MPI 进程数','相对 '+start.ranks+' 秩的加速比');
  text+=table(['MPI 秩','每秩平均自由度','轮数','总时间 s','加速比','并行效率','装配 s','线性 s','PC 建立 s','RSS GiB'],
    rs.map(r=>[r.ranks,num(dof/r.ranks,0),r.n,num(r.m.wall_s),num(speed(r)),pct(speed(r)/ideal(r)),num(r.m.assembly_s),num(r.m.linear_s),num(r.m.pc_setup_s),num(r.m.peak_rss_gib)]));
  text+=note('仅统计标有 scale 的独立试验。加速比按最少秩的平均用时除以当前平均用时，效率再除以秩数比。样本少于三轮仅供筛选。');
  html('scaleBody',text);
}
for(const [id,fn] of Object.entries({mesh:meshChanged,window:windowChanged,ranks:ranksChanged,
  baseline:compare,candidate:compare,order:ranking,blockWindow:blockChanged,blockA:showBlocks,blockB:showBlocks,
  audit:auditChanged,probe:probeChanged,error:showAudit,events:showEvents,coarse:showCoarse,hierarchy:showLevels,scale:showScale})){
  $(id).onchange=fn;
}
$('rankBody').onclick=ev=>{
  const target=ev.target.closest('[data-id]');
  if(target){$('candidate').value=target.getAttribute('data-id');compare()}
};
setup();"""

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=BUILD/'ps-data/results')
    parser.add_argument('--aux',type=Path,default=BUILD/'ps-aux')
    parser.add_argument('--out',type=Path,default=BUILD/'ps-report/index.html')
    args = parser.parse_args()
    build(args.results,args.aux,args.out)
