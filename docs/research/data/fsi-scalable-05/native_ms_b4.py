"""Test the MS4 replay's first 1e-9 crossing on a native, cold B4 trajectory."""
import argparse
import json
import math
import os
from pathlib import Path
import shutil

import numpy as np

from native_mesh import digest, history, run, save
from paired_tube import compare, physical, read_mesh
from tube_protocol import output_manifest


def fourth_crossing(replay):
    receipt = replay / 'replay.json'
    if digest(receipt) != '65f5edac74676e174c3d43279657e0ea7ba77548e16327ae0fdd61e06e13b4f4':
        raise ValueError('Expected the validated 564 native replay')
    recorded = json.loads(receipt.read_text())
    data = []
    for rank in (21, 24):
        path = replay / f'trace-{rank:03}.dat'
        if digest(path) != recorded['files'][path.name]:
            raise ValueError('Changed native CG trace')
        scales = np.loadtxt(path, max_rows=1)
        rows = np.loadtxt(path, skiprows=1)
        data.append((scales, rows))
    (sc, copy), (so, owner) = data
    ratios = np.sqrt(owner[:, 4] / owner[0, 4])
    i = int(np.flatnonzero(ratios <= 1e-9)[0])
    return dict(replay=digest(receipt), iteration=i, previous=float(ratios[i-1]), ratio=float(ratios[i]),
                residual_norm=float(np.sqrt(owner[i, 4])), x_gap=float(abs(copy[i,1]*sc[0]-owner[i,1]*so[0])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    if not os.getenv('SLURM_JOB_ID') or len(os.sched_getaffinity(0)) != 32:
        parser.error('requires the original 32-rank layout')
    campaign = Path.home() / 'workspace/fsi-scalable-05-runs'
    prior = campaign / 'native-MS-467'
    control = prior / 'native-mesh.json'
    reference = campaign / 'B4-lu'
    reviewed = campaign / 'supplement-504/B4-lu/review.json'
    if (digest(control) != '939adde84bfadb9e7bc513287f38ae689cb7e33a1c3a251797b24871b8ee265c'
            or digest(reviewed) != 'da0abc1c4f94965636775466b394d1dae7e867b73e0596625946c68800a3cb3f'):
        raise ValueError('Unknown frozen native inputs or qualified B4 reference')
    base = json.loads(control.read_text())
    ref = json.loads(reviewed.read_text())
    if (ref['status'] != 'independent_pair_passed' or ref['window_sha256'] != digest(reference/'window.json')
            or ref['outputs'] != output_manifest(reference, 4, 32)):
        raise ValueError('LU qualification or saved fields changed')
    output = args.output.resolve()
    output.mkdir(parents=True)
    row = dict(job=os.environ['SLURM_JOB_ID'], scope='native B4 against independently qualified B4 LU',
               reference_receipt=ref['window_sha256'], reference_review=digest(reviewed), control=digest(control),
               replay=fourth_crossing(Path.home()/'workspace/fsi-scalable-05-native-ms/replay-564'),
               ms=dict(ksp='CG', pc='RCS', rtol=1e-9, atol=1e-23, max_it=2000),
               limits=dict(seconds=780, rss_bytes=8*2**30), ranks=32,
               affinity=sorted(os.sched_getaffinity(0)))
    try:
        for name, expect in base['inputs'].items():
            if digest(prior/name) != expect:
                raise ValueError('Changed cold-start control input ' + name)
            shutil.copyfile(prior/name, output/name)
        deck = output/'svFSI.inp'
        text = deck.read_text()
        block = 'LS type: CG {\n      Preconditioner: row-column-scaling\n      Tolerance: 1e-10\n'
        if text.count(block) != 1 or text.count('Number of time steps: 1\n') != 1:
            raise ValueError('Unrecognized native MS control')
        deck.write_text(text.replace(block, block.replace('1e-10','1e-9')).replace(
            'Number of time steps: 1\n','Number of time steps: 4\n'))
        row['inputs'] = {name:digest(output/name) for name in base['inputs']}
        cmd = base['command']
        row['binary'] = digest(Path(cmd[-2]))
        if row['binary'] != base['source_binary_sha256']:
            raise ValueError('Native solver binary changed')
        run(output, cmd, row, 780, 8*2**30)
        row['native'] = history(output)
        hist = (output/'32-procs/histor.dat').read_text()
        if ('Using preconditioner: RCS' not in hist or 'Using linear solver: GMRES' not in hist
                or row['native']['completed_rcr_steps'] != 4):
            raise ValueError('Missing native configuration or incomplete B4')
        meshes = [read_mesh(reference/(n+'.msh')) for n in ('fluid','solid')]
        native = physical(output, 'svfsi', meshes, 4, 32, write=False)
        lu = physical(reference, 'eon', meshes, 4, 32, write=False)
        row['native_physical'] = native
        row['gates'] = compare(native, lu)
        if any(not math.isfinite(v) or not 0 <= v <= 1 for v in row['gates'].values()):
            raise ValueError('Native external physical gate exceeded')
        row['qualification'] = 'independent_B4_physical_passed'
    except Exception as exc:
        row.update(qualification='failed', diagnosis=str(exc))
        raise
    finally:
        hist = output/'32-procs/histor.dat'
        if hist.is_file():
            row['history_sha256'] = digest(hist)
            try:
                row['native'] = history(output)
            except ValueError as exc:
                row['history_error'] = str(exc)
        paths = [output/'32-procs/RCR.dat', *sorted((output/'32-procs').glob('result_*.vtu'))]
        row['outputs'] = {str(p.relative_to(output)):digest(p) for p in paths if p.is_file()}
        save(output/'native-b4.json', row)


if __name__ == '__main__':
    main()
