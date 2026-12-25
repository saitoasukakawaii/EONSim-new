"""Single-node strong scaling with real EONSim partitions and field checks.

Run from a Linux Open MPI allocation with the same software stack as series.py.
For example, after generating complete profiles with selective_profiles.py:

  python3 scale_series.py 34 ./eonsim --inputs inputs --partitions parts \
    --profile controls/34-base.opts --results results
  python3 scale_series.py 257 ./eonsim --inputs inputs --partitions parts \
    --profile controls/257-base.opts --results results

Each mesh uses inputs/SIZE/metric.json and an existing inputs/SIZE/partsN or
parts/SIZE/partsN. Missing partitions are built once by the serial executable.
Use --reference DIR --reference-ranks N for an existing series.py reference.
Otherwise the selected reference runs first and saves SIZE/refSTEPS beside
the results directory. A new --name distinguishes additional campaigns.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
DEFAULTS = {'34': ((64, 16, 32, 128), 20, 12, 336428),
            '257': ((128, 32, 64), 6, 480, 2575978)}


def arguments(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('size', choices=DEFAULTS)
    parser.add_argument('exe', type=Path, help='EONSim executable')
    for key in ('inputs', 'partitions', 'profile', 'results'):
        parser.add_argument('--'+key, type=Path, required=True)
    parser.add_argument('--launcher', default='mpirun', help='Open MPI compatible executable, e.g. mpiexec')
    parser.add_argument('--ranks', nargs='+', type=int, choices=(16, 32, 64, 128))
    parser.add_argument('--placement', choices=('default', 'local', 'compact', 'spread'), default='default')
    parser.add_argument('--name', default='scale', help='alphanumeric trial name prefix')
    parser.add_argument('--steps', type=int)
    parser.add_argument('--reuse', type=int)
    parser.add_argument('--reference', type=Path)
    parser.add_argument('--reference-ranks', type=int)
    parser.add_argument('--production', action='store_true', help='turn off block tracing and PSS diagnostics')
    a = parser.parse_args(argv)
    ranks, steps, reuse, _ = DEFAULTS[a.size]
    a.steps = steps if a.steps is None else a.steps
    a.reuse = reuse if a.reuse is None else a.reuse
    a.ranks = list(a.ranks or ranks)
    if len(a.ranks) != len(set(a.ranks)) or min(a.steps, a.reuse) < 1 or not a.name.isalnum():
        parser.error('use unique ranks, positive steps/reuse and an alphanumeric name')
    if a.reference_ranks is None:
        a.reference_ranks = ranks[0] if a.reference or ranks[0] in a.ranks else a.ranks[0]
    if a.reference_ranks < 1 or (not a.reference and a.reference_ranks not in a.ranks):
        parser.error('select a positive reference rank count and include it unless using --reference')
    if not a.reference:
        a.ranks.remove(a.reference_ranks)
        a.ranks.insert(0, a.reference_ranks)
    return a


def validate_parts(directory, ranks, cells):
    # EONSim writes the completion marker last. Never rebuild over a partial,
    # mismatched or mixed-format partition directory.
    entries = dict(line.split(':', 1) for line in (directory/'manifest.yaml').read_text().splitlines()
                   if line.strip())
    if any(int(entries.get(k, -1)) != v for k, v in
           [('version', 1), ('ranks', ranks), ('global_cells', cells)]):
        raise ValueError('partition manifest does not match mesh and rank count')
    packed = directory/'partition.h5'
    pieces = set(directory.glob('rank_*.h5'))
    expected = {directory/('rank_%d.h5' % i) for i in range(ranks)}
    if packed.exists():
        if pieces:
            raise ValueError('mixed partition layouts')
        pieces = {packed}
    elif pieces != expected:
        raise ValueError('incomplete partition')
    if not all(f.is_file() and f.stat().st_size for f in pieces):
        raise ValueError('empty partition file')


def partition(a, case, ranks, env):
    name = 'parts%d' % ranks
    cached = a.partitions/a.size/name
    cells = DEFAULTS[a.size][3]
    for existing in (case.parent/name, cached):
        if existing.exists():
            validate_parts(existing, ranks, cells)
            return existing
    cached.parent.mkdir(parents=True, exist_ok=True)
    log = a.results/('%s-%s%d-prepare.log' % (a.size, a.name, ranks))
    with tempfile.TemporaryDirectory(dir=str(cached.parent)) as temp:
        stage = Path(temp)/name
        with log.open('x') as output:
            subprocess.run([str(a.exe.resolve()), '-case', str(case.resolve()), '-prepare',
                            str(stage.resolve()), '-parts', str(ranks), '-skip_petscrc'],
                           check=True, env=env, stdout=output, stderr=subprocess.STDOUT)
        validate_parts(stage, ranks, cells)
        if cached.exists():
            raise FileExistsError('partition appeared during preparation')
        stage.rename(cached)
    return cached


def check_reference(path, ranks, steps):
    with (path/'sol.csv').open(newline='') as f:
        if [int(row['step']) for row in csv.DictReader(f)] != list(range(1, steps+1)):
            raise ValueError('different reference time window')
    if not (path/'sol_pressure_faces.csv').is_file():
        raise ValueError('missing reference face histories')
    for region in ('sol', 'sol_solid'):
        names = {region+('_rank%d' % i if ranks > 1 else '')+'.vtu' for i in range(ranks)}
        if any(not (path/name).is_file() for name in names) or (
                ranks > 1 and (path/(region+'_rank%d.vtu' % ranks)).exists()):
            raise ValueError('incomplete reference or wrong --reference-ranks')


def trial(a, case, ranks, ref, save, env):
    part = partition(a, case, ranks, env)
    name = a.name + str(ranks)
    cmd = [sys.executable, '-B', str(HERE/'series.py'), a.size, name, str(a.exe), str(case),
           str(part), str(a.profile), str(a.results), '--steps', str(a.steps), '--reuse', str(a.reuse),
           '--ranks', str(ranks), '--placement', a.placement]
    if not a.production:
        cmd.append('--diagnostic')
    if save:
        cmd.extend(['--save-reference', str(ref)])
    else:
        cmd.extend(['--reference', str(ref), '--reference-ranks', str(a.reference_ranks)])
    subprocess.run(cmd, check=True, env=env)
    key = a.size+'-'+name
    suffix = '-prod.json' if a.production else '-data.json'
    raw = json.loads((a.results/(key+suffix)).read_text())
    meta = raw if a.production else raw['meta']
    if (meta['ranks'] != ranks or meta['steps'] != a.steps or meta['size'] != a.size or
            meta['unused'] or not math.isfinite(meta['wall_s']) or meta['wall_s'] <= 0):
        raise ValueError('invalid run metadata or unused solver options')
    if save:
        check_reference(ref, ranks, a.steps)
    else:
        fields = json.loads((a.results/(key+'.json')).read_text())
        if (fields['candidate_ranks'], fields['ranks'], fields['steps']) != (ranks, a.reference_ranks, a.steps):
            raise ValueError('comparison does not match trial')
    return {key: meta[key] for key in ('ranks', 'steps', 'placement', 'wall_s', 'linear_s',
                                       'assembly_s', 'ksp', 'peak_rss_gib')}


def run(a):
    case = a.inputs/a.size/'metric.json'
    launcher = shutil.which(a.launcher)
    if not launcher or not os.access(str(a.exe), os.X_OK) or not a.exe.is_file():
        raise ValueError('missing executable or Open MPI launcher')
    if not case.is_file() or not a.profile.is_file():
        raise ValueError('missing metric.json or complete PETSc profile')
    ref = a.reference or a.results.parent/a.size/('ref%d' % a.steps)
    if a.reference:
        check_reference(ref, a.reference_ranks, a.steps)
    elif ref.exists():
        raise FileExistsError('reference exists, pass it explicitly with --reference')
    a.results.mkdir(parents=True, exist_ok=True)
    summary = a.results/(a.size+'-'+a.name+'-scaling.csv')
    if summary.exists():
        raise FileExistsError('use a new trial prefix for this campaign')
    records = []
    # run.py expects the Open MPI CLI under the name mpirun. Scope the
    # executable choice to child processes, preserving every argument verbatim.
    with tempfile.TemporaryDirectory() as folder:
        shim = Path(folder)/'mpirun'
        shim.write_text('#!/bin/sh\nexec "$EONSIM_MPI_LAUNCHER" "$@"\n')
        shim.chmod(0o700)
        env = dict(os.environ, PATH=folder+os.pathsep+os.environ.get('PATH', ''),
                   EONSIM_MPI_LAUNCHER=os.path.abspath(launcher), OMP_NUM_THREADS='1',
                   MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
        for i, n in enumerate(a.ranks):
            save = i == 0 and not a.reference
            try:
                records.append(trial(a, case, n, ref, save, env))
            except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
                print('FAILED', a.size, n, type(error).__name__, file=sys.stderr)
                if save:
                    break
    if records:
        base = min(records, key=lambda row: row['ranks'])
        with summary.open('x', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=list(base)+['base_ranks', 'speedup', 'efficiency'])
            writer.writeheader()
            for row in sorted(records, key=lambda row: row['ranks']):
                speedup = base['wall_s']/row['wall_s']
                writer.writerow(dict(row, base_ranks=base['ranks'], speedup=speedup,
                                     efficiency=speedup*base['ranks']/row['ranks']))
    return int(len(records) != len(a.ranks))


if __name__ == '__main__':
    try:
        sys.exit(run(arguments()))
    except (OSError, ValueError) as error:
        sys.exit(str(error))
