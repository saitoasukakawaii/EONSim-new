"""Run one isolated trial of retained or selectively updated FSI blocks.

Use a fresh output name. Long runs need either --save-reference or a field
reference produced from the same mesh and time window with --reference.
The supplied profile is a complete PETSc profile, not an overlay.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import math
from blocks import parse
from summarize import read, rows

HERE = Path(__file__).resolve().parent
EXTRA = ('trace_', 'outer_cycle ', 'solid_coarse', 'solid_bddc', 'selective_', 'pressure_audit ', 'full_schur_audit ',
         'fsi_assembly_plan ', 'linear_residual ', 'phase_step ', 'phase_total ')


def copy_data(path, target):
    with path.open('rb') as src, gzip.open(str(target), 'wb', compresslevel=2) as dst:
        shutil.copyfileobj(src, dst)


def _partition_boundaries(file):
    # partition.cpp stores node.global_id in node_ids. The boundary lists
    # are local CSR by this same ordering, including each ghost's full tags.
    data = subprocess.check_output(['h5dump', '-y', '-w', '0', '-d', '/node_ids', '-d',
                                    '/boundary_offsets', '-d', '/boundary_tags', str(file)],
                                   stderr=subprocess.PIPE, timeout=120).decode('ascii', 'replace')
    arrays = {}
    for name, body in re.findall(r'DATASET\s+"/?(\w+)"\s*\{.*?\bDATA\s*\{([^}]*)\}', data, re.S):
        arrays[name] = [int(item) for item in body.split(',')] if body.strip() else []
    ids, offsets, tags = (arrays[name] for name in ('node_ids', 'boundary_offsets', 'boundary_tags'))
    if (len(offsets) != len(ids)+1 or offsets[0] != 0 or offsets[-1] != len(tags)
            or any(a > b for a, b in zip(offsets, offsets[1:])) or len(ids) != len(set(ids))):
        raise ValueError('invalid node boundary CSR')
    return ids, offsets, tags


def _split_loads(path, ranks, partition, vectors):
    if partition is None:
        return dict(constraint_status='partition_not_supplied')
    try:
        domains = json.loads((path/'case.json').read_text())['fsi']['domains']
        constraints = {}
        for bc in domains['solid_constraints']:
            tag, components = int(bc['tag']), set(bc['components'])
            if tag <= 0 or tag in constraints or not components or not components <= {0, 1, 2}:
                raise ValueError('invalid solid constraint')
            constraints[tag] = components
        # Conforming meshes omit the two joined faces from the exterior
        # tags. reduced_layout.cpp still applies solid_interface constraints
        # to every trace row, and uses the solid component as the master.
        shared = constraints.get(domains.get('solid_interface'), set())
    except (OSError, KeyError, ValueError, TypeError, AttributeError):
        return dict(constraint_status='invalid_or_missing_case_constraints')
    partition = Path(partition)
    if (partition/'partition.h5').exists():
        return dict(constraint_status='unsupported_packed_partition')
    nodes = {node for node, _ in vectors}
    masks = {}
    for rank in range(ranks):
        file = partition/('rank_%d.h5' % rank)
        if not file.is_file():
            return dict(constraint_status='missing_partition', constraint_rank=rank)
        try:
            ids, offsets, tags = _partition_boundaries(file)
        except FileNotFoundError:
            return dict(constraint_status='missing_h5dump')
        except (OSError, subprocess.SubprocessError):
            return dict(constraint_status='h5dump_failed', constraint_rank=rank)
        except (ValueError, KeyError):
            return dict(constraint_status='invalid_boundary_data', constraint_rank=rank)
        for i, node in enumerate(ids):
            if node not in nodes:
                continue
            mask = shared.copy()
            for tag in tags[offsets[i]:offsets[i+1]]:
                mask.update(constraints.get(tag, ()))
            if masks.setdefault(node, mask) != mask:
                return dict(constraint_status='inconsistent_ghost_constraints', constraint_rank=rank)
    if len(masks) != len(nodes):
        return dict(constraint_status='missing_interface_nodes', missing_nodes=len(nodes)-len(masks))
    free, fixed = {}, {}
    for key, values in vectors.items():
        node, component = key
        (fixed if component in masks[node] else free)[key] = values
    f, c = _force_metrics(free), _force_metrics(fixed)
    denominator = f['fluid_l2']+f['solid_l2']
    # R_f+R_s on constrained components is the reaction exerted by the
    # support on the system. Its signed resultant can hide cancellation.
    return dict(constraint_status='ok', free_rows=f['rows'], free_fluid_l2=f['fluid_l2'],
                free_solid_l2=f['solid_l2'], free_net=f['net'], free_net_l2=f['net_l2'],
                free_resultant_l2=math.sqrt(math.fsum(x*x for x in f['net'])),
                free_denominator=denominator, free_normalized=f['net_l2']/denominator if denominator else None,
                free_status='ok' if denominator else ('zero_denominator' if free else 'no_free_rows'),
                constrained_rows=c['rows'], reaction=c['net'], reaction_l2=c['net_l2'],
                reaction_resultant_l2=math.sqrt(math.fsum(x*x for x in c['net'])))


def _force_metrics(vectors):
    components = [[] for _ in range(3)]
    for (_, component), pair in vectors.items():
        components[component].append(sum(pair))
    norms = [math.sqrt(math.fsum(item[i]**2 for item in vectors.values())) for i in range(2)]
    net = [math.fsum(c) for c in components]
    imbalance = math.sqrt(math.fsum(v*v for c in components for v in c))
    return dict(rows=len(vectors), fluid_l2=norms[0], solid_l2=norms[1],
                net=net, net_l2=imbalance, normalized=imbalance/max(sum(norms), 1.e-30))


def interface_load(path, step, ranks, partition=None):
    """Replay all trace forces, then optionally separate constrained components."""
    files = [path/('sol_power_step%d_rank%d_terms.csv' % (step, r)) for r in range(ranks)]
    if set(files) != set(path.glob('sol_power_step'+str(step)+'_rank*_terms.csv')):
        raise ValueError('incomplete interface force replay')
    vectors = {}
    for file in files:
        with file.open() as src:
            for row in csv.DictReader(src):
                key = (int(row['node']), int(row['component']))
                if key[1] not in (0, 1, 2):
                    raise ValueError('invalid interface component')
                entry = vectors.setdefault(key, [0., 0.])
                entry[0] += float(row['fluid_residual'])
                entry[1] += float(row['solid_residual'] or 0.)
    report = _force_metrics(vectors)
    report.update(step=step, **_split_loads(path, ranks, partition, vectors))
    return report


def run(a):
    key = a.size + '-' + a.name
    out = a.results
    out.mkdir(exist_ok=True, parents=True)
    folder = out.parent / a.size
    folder.mkdir(exist_ok=True)
    if any(out.glob(key + '-*.json')) or (folder/(a.name+'.log')).exists():
        raise ValueError('Use a new trial name for ' + key)
    if not a.name.isalnum() or not a.profile.stem:
        raise ValueError('Use an alphanumeric trial name')
    opts = dict(line.split() for line in a.profile.read_text().splitlines() if line.strip())
    if not a.diagnostic:
        for k in ('-pc_outer_trace', '-eon_outer_report', '-eon_refresh_report', '-eon_coarse_report',
                  '-pc_trace_audit_interval', '-pc_trace_adapt_report', '-pc_trace_response_report',
                  '-eon_pressure_error_report', '-eon_solid_bddc_report'):
            opts.pop(k, None)
        opts = {k:v for k,v in opts.items() if not k.startswith(('-eon_full_schur_', '-full_schur_'))}
    elif a.steps >= 200 and a.profile.stem.split('-', 1)[-1].startswith('detail'):
        opts['-fsi_power_audit_step'] = str(a.steps)
    ranks = a.ranks or (64 if a.size == '34' else 128)
    with tempfile.TemporaryDirectory(dir=str(folder)) as tmp:
        root = Path(tmp)
        path = root/a.name
        profile = root/'options'
        profile.write_text(''.join(k+' '+v+'\n' for k, v in opts.items()))
        cmd = [sys.executable, str(HERE/'run.py'), a.size, str(a.exe), str(a.case),
               str(a.partition), str(path), '--ranks', str(ranks), '--steps', str(a.steps),
               '--history', str(a.history), '--reuse', str(a.reuse), '--profile', str(profile),
               '--placement', a.placement]
        if a.history:
            cmd.append('--retain')
        if a.diagnostic:
            cmd += ['--block-trace', '--sample-pss']
        if not (a.reference or a.save_reference):
            cmd.append('--screen-only')
        print('BEGIN', key, a.profile.name, ranks, a.steps, flush=True)
        with (folder/(a.name+'.log')).open('x') as fp:
            rc = subprocess.call(cmd, stdout=fp, stderr=subprocess.STDOUT)
        for fn in ('run.log', 'petsc.log'):
            if (path/fn).is_file():
                copy_data(path/fn, folder/(a.name+'-'+fn+'.gz'))
        if rc:
            for p in sorted(path.glob('rank.*.log'))[:2]:
                shutil.copyfile(p, folder/(a.name+'-'+p.name))
            raise RuntimeError('Trial failed, see '+key)
        if '-fsi_power_audit_step' in opts:
            load = interface_load(path, int(opts['-fsi_power_audit_step']), ranks, a.partition)
            (out/(key+'-force.json')).write_text(json.dumps(load, allow_nan=False))
        lines = (path/'run.log').read_text(errors='replace').splitlines()
        unused = [s for s in lines if s.startswith('Option left:') and 'source: code' not in s]
        if unused:
            print('UNUSED', key, unused[:6], flush=True)
        info = json.loads((path/'run.json').read_text())
        args = info['command']
        used = args[args.index('-skip_petscrc'):args.index('-log_view') if a.diagnostic else None]
        (out/(key+'-opts.json')).write_text(json.dumps(used))
        for name in ('sol.csv', 'sol_pressure_faces.csv'):
            shutil.copyfile(path/name, out/(key+'-'+name))
        with (out/(key+'-probes.log')).open('w') as fp:
            for line in lines:
                if line.startswith(EXTRA):
                    fp.write(line+'\n')
        if a.save_reference:
            a.save_reference.mkdir()
            for file in path.glob('sol*'):
                if file.is_file():
                    if file.suffix == '.vtu':
                        copy_data(file, a.save_reference/file.name)
                    else:
                        shutil.copyfile(file, a.save_reference/file.name)
        if a.reference:
            output = subprocess.check_output([sys.executable, str(HERE/'compare_fields.py'),
                str(a.reference), str(path), '--ranks', str(a.reference_ranks or ranks),
                '--candidate-ranks', str(ranks), '--steps', str(a.steps), '--interval', str(a.steps), '--interface'])
            comparison = json.loads(output)
            comparison.update(reference=a.reference.name, candidate=a.name)
            (out/(key+'.json')).write_text(json.dumps(comparison))
        if a.diagnostic:
            try:
                meta, trace = parse(path, a.protocol)
            except ValueError as error:
                # Some nested third-party solvers do not expose a complete
                # trace. Keep the independently validated total separately.
                meta = read(path, a.protocol)
                meta.update(trace_error=str(error), profile=a.profile.stem)
                (out/(key+'-partial.json')).write_text(json.dumps(meta))
                raise
        else:
            meta = read(path, a.protocol)
        meta.update(profile=a.profile.stem, placement=a.placement, unused=len(unused),
                    profile_sha256=hashlib.sha256(profile.read_bytes()).hexdigest(),
                    rank_peak_kib=info['rank_peak_kib'], sampled_pss_kib=info['sampled_pss_kib'])
        if a.diagnostic:
            obj = dict(meta=meta, steps=trace, cycles=list(rows(lines, 'outer_cycle')))
            (out/(key+'-data.json')).write_text(json.dumps(obj))
        else:
            (out/(key+'-prod.json')).write_text(json.dumps(meta))
        print('DONE', key, meta['ksp'], *(round(meta[k], 4) for k in
              ('wall_s', 'linear_s', 'peak_rss_gib')), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('size', choices=['34', '257'])
    p.add_argument('name')
    for arg in ('exe', 'case', 'partition', 'profile', 'results'):
        p.add_argument(arg, type=Path)
    p.add_argument('--steps', type=int, required=True)
    p.add_argument('--reuse', type=int, required=True)
    p.add_argument('--ranks', type=int, choices=(16, 32, 64, 128))
    p.add_argument('--placement', choices=('default', 'local', 'compact', 'spread'), default='default')
    p.add_argument('--history', type=int, choices=(0, 4), default=4)
    p.add_argument('--protocol', choices=('fixed', 'ew2'), default='fixed')
    p.add_argument('--diagnostic', action='store_true')
    ref = p.add_mutually_exclusive_group()
    ref.add_argument('--save-reference', type=Path)
    ref.add_argument('--reference', type=Path)
    p.add_argument('--reference-ranks', type=int)
    trial = p.parse_args()
    if trial.steps >= 200 and not (trial.reference or trial.save_reference):
        p.error('Long trials require an explicit field comparison or a reference output')
    run(trial)
