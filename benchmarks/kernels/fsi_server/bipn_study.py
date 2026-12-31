"""Frozen FSI BIPN study. Each invocation runs one stage, never a scheduler."""
from concurrent.futures import ThreadPoolExecutor
import math
import os
import subprocess
import sys

from matrix_batch import ROOT, label, load, run_one, save, sha
from matrix_plan import GRID, require
from p0_study import split_profile
from summarize import rows

# history, outer method, split product fusion, batched orthogonalization.
# Keep the original accuracy reference and the previous winners in the same build.
CONFIG = {
    'Opt':           (0, 0, False, False),
    'PackSolo':      (0, 0, False, False),
    'PackSoloVec':   (0, 0, False, False),
    'HistP1':        (1, 0, False, False),
    'HistP2':        (2, 0, False, False),
    'HistP4':        (3, 0, False, False),
    'HistS2':        (4, 0, False, False),
    'Inner':         (0, 1, True,  True),
    'Bi':            (0, 2, True,  True),
    'Tri':           (0, 3, True,  True),
    'Adaptive':      (0, 4, True,  True),
    'Joint':         (2, 4, True,  True),
    'Nest':          (0, 0, False, False),
    'NestBiPlain':   (0, 2, False, False),
    'NestBiBatch':   (0, 2, False, True),
    'NestBi':        (0, 2, True,  True),
    'NestTriJoint':  (2, 3, True,  True),
}
ARMS = list(CONFIG)
REFERENCE = 'M0N4Opt'
BASE = 'M0N4PackSolo'


def placement(name):
    return 'P64' if name == 'Opt' else 'P64T2'


def code_for(name):
    return ('M5N4' if name.startswith('Nest') else 'M0N4') + name


def profile(g, code, n, stage):
    name = code[4:]
    require(name in CONFIG and code_for(name) == code and stage in ('smoke', 'formal'), 'unknown BIPN arm')
    src = name if name in ('Opt', 'PackSoloVec') else 'PackSolo'
    opts = split_profile(g, 'M0N4'+src, n, stage, placement(name))
    if code.startswith('M5'):
        # M5 owns a persistent halo (bit 8), not the compressed AIJ halo.
        # Keep the same time integration, factor reuse and field solver policies.
        opts.pop('-eon_outer_fixed_halo')
        opts.update({'-fsi_matnest': '5', '-eon_refresh_report': 'true',
                     '-eon_outer_stream': 'false',
                     '-eon_fsi_accel': str((int(opts['-eon_fsi_accel']) & ~8192) | 4 | 8 | 16)})
    history, mode, fuse, batch = CONFIG[name]
    if history:
        opts['-eon_bipn_history'] = str(history)
    if mode:
        opts.update({'-eon_bipn_mode': str(mode), '-eon_bipn_fuse': str(fuse).lower(),
                     '-eon_bipn_batch': str(batch).lower()})
        if stage == 'smoke' and fuse:
            opts['-eon_bipn_check'] = 'true'
    return opts


def tasks(g, rep):
    require(g in GRID and rep in range(4), 'expected grid 34/257 and round 0/1/2/3')
    # Independent starts. Reverse and rotate order after establishing the Opt reference.
    order = ARMS[:]
    if rep == 2:
        order.reverse()
    elif rep == 3:
        half = len(order)//2
        order = order[half:] + order[:half]
    for name in order:
        yield (g, 'formal' if rep else 'smoke', code_for(name), 200 if rep else 5, placement(name), rep)


def plan():
    items = [dict(trial=label(w), task=list(w), options=profile(g, w[2], w[3], w[1]))
             for g in GRID for rep in range(4) for w in tasks(g, rep)]
    require(len({item['trial'] for item in items}) == len(items) == len(ARMS)*8, 'plan cardinality')
    return items


def evidence(lines, name, formal):
    """Check actual dispatch separately from the unmodified physical and EW gates."""
    history, mode, fuse, batch = CONFIG[name]
    gates = list(rows(lines, 'linear_residual'))
    reports = list(rows(lines, 'solver_report'))
    receipts = list(rows(lines, 'bipn'))
    require(gates and reports, 'missing linear trace')
    extensions = sum(int(r.get('bipn_extensions', 0)) for r in reports)
    columns = sum(int(r.get('bipn_columns', 0)) for r in reports)
    require(all(int(r.get('bipn_history', 0)) == history for r in reports), 'wrong prediction mode')
    require((0 < extensions <= columns) if history else extensions == columns == 0,
            'history expansion missing or unexpected')
    if history:
        width = {1: 5, 2: 6, 3: 8, 4: 6}[history]
        # The five-step screen can have a shorter usable history after an ordinal change.
        if formal:
            require(any(int(r.get('fused_h%d'%width, 0)) for r in reports), 'full prediction width not used')
    require(len(receipts) == (len(gates) if mode else 0), 'missing or unexpected BIPN solve')
    for r, d in zip(receipts, gates):
        require((int(r['mode']), int(r['fuse']), int(r['batch'])) == (mode, int(fuse), int(batch)),
                'different BIPN method')
        require(int(r['steps']) == int(d['ksp_iterations']), 'different BIPN step count')
        require(all(int(r[k]) >= 0 for k in ('steps', 'triples', 'fused', 'retained', 'dropped',
                                              'reductions', 'fallback')), 'invalid BIPN counts')
    counts = {'bipn_'+k: sum(int(r[k]) for r in receipts) for k in
              ('steps', 'triples', 'fused', 'retained', 'dropped', 'reductions', 'fallback')}
    if mode:
        require(counts['bipn_steps'] > 0, 'inactive BIPN iteration')
        if mode == 1:
            require(counts['bipn_fallback'] < counts['bipn_steps'], 'no inner correction accepted')
        else:
            require(counts['bipn_retained'] > 0, 'inactive multi-direction iteration')
        require(bool(counts['bipn_fused']) == fuse, 'split product selection')
        if mode == 3:
            require(counts['bipn_triples'] > 0, 'inactive third direction')
    ratios = [float(d['predicted_norm'])/float(d['rhs_norm']) for d in gates
              if int(d['basis_used']) > 0 and float(d['rhs_norm']) > 0.]
    require(all(math.isfinite(r) and 0 <= r <= 1.000001 for r in ratios), 'bad predictor residual')
    return dict(counts, bipn_extensions=extensions, bipn_columns=columns, projected_count=len(ratios),
                prediction_ratio=sum(ratios)/len(ratios) if ratios else 0.,
                strict_count=sum(float(d['requested_rtol']) <= 1.e-9 for d in gates),
                strict_its=sum(int(d['ksp_iterations']) for d in gates if float(d['requested_rtol']) <= 1.e-9))


def compress_trace(path):
    if path.is_file() and not path.is_symlink():
        subprocess.run(['gzip', '-1', '--', str(path)], check=True)


def run_trial(w, ready, records, checked, profile=profile, evidence=evidence, reference_pair=(REFERENCE, 'P64')):
    g, stage, code, n, place, rep = w
    folder = ROOT/'trials'/label(w)
    require(not folder.exists(), 'refuse to overwrite '+label(w))
    rec = dict(trial=label(w), grid=g, code=code, stage=stage, placement=place, repeat=rep, steps=n)
    try:
        if rep:
            smoke = label((g, 'smoke', code, 5, place, 0))
            passed = ROOT/'trials'/smoke/'status.json'
            if not passed.is_file() or load(passed)['status'] != 'passed':
                rec.update(status='skipped', reason='screen not passed')
        if ((code, place) != reference_pair or rep > 1) and not (ROOT/'refs'/('%s-%d.json'%(g, n))).is_file():
            rec.update(status='skipped', reason='missing matched reference')
        if rec.get('status') != 'skipped':
            run_one(w, ready, records, checked, profile, n4=True, reference_pair=reference_pair)
            rec = load(folder/'status.json')
            if rec['status'] == 'passed':
                lines = (folder/'output'/'run.log').read_text(errors='replace').splitlines()
                rec.update(evidence(lines, code[4:], rep > 0))
                rec['linear_per_it_ms'] = 1000*rec['linear_s']/max(1, rec['ksp'])
            if rep:
                # Compress only the rank traces produced by this invocation.
                with ThreadPoolExecutor(max_workers=12) as pool:
                    list(pool.map(compress_trace, (folder/'output').glob('rank.*.log')))
    except Exception as exc:
        rec.update(status='failed', reason=repr(exc)[:600])
    folder.mkdir(exist_ok=True)
    save(folder/'status.json', rec)
    print(label(w), rec['status'], rec.get('reason', ''), flush=True)
    return rec


def execute(g, rep, plan=plan, tasks=tasks, profile=profile, evidence=evidence,
            reference_pair=(REFERENCE, 'P64')):
    require(os.environ.get('SLURM_JOB_ID') and os.environ['SLURM_NTASKS'] == '128' and
            os.environ['EON_VERIFY_WORKERS'] == '15', 'allocation')
    require(load(ROOT/'p0-plan.json') == plan(), 'changed plan')
    ready = load(ROOT/'ready.json')
    require(ready['sha256'] == sha(ROOT/'solver') and ready['partitions'] == sha(ROOT/'partitions.json'),
            'changed build')
    records, checked = [], set()
    for w in tasks(g, rep):
        records.append(run_trial(w, ready, records, checked, profile, evidence, reference_pair))
        save(ROOT/('stage-%s-%d.json'%(g, rep)), records)
    require(all(r['status'] == 'passed' for r in records), 'inspect failed cases')


if __name__ == '__main__':
    if sys.argv[1:] == ['plan']:
        save(ROOT/'p0-plan.json', plan())
    else:
        require(len(sys.argv) == 3, 'expected plan or <grid> <round>')
        execute(sys.argv[1], int(sys.argv[2]))
