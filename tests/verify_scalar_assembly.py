"""Shared scalar assembly: explicit boundary data and rank-local rejection.

A single exterior edge is given its own input tag. Its unique adjacent cell
in the successful emitted mesh identifies the rank that evaluates that edge;
the fixture does not rely on a particular METIS partition or edit HDF5 files.
The affine tensor patch is checked by the existing independent five-point
quadrature oracle. Failure cases must report the collective local-stage error
and publish neither an accepted field nor a checkpoint.
"""
import argparse
import copy
import json
from pathlib import Path
import shutil
import traceback

from verify_scalar_materials import (Runner, SPACES, explicit_patch, generate,
                                     norms, polynomial, prepare_fixture_mesh,
                                     read_piece, require, snapshot)


EDGE_TAG = 77


def tag_single_edge(path):
    """Retag one right exterior edge in the generated Gmsh 2.2 fixture."""
    lines = path.read_text().splitlines()
    start = lines.index('$Elements')
    count = int(lines[start + 1])
    edge = None
    for i in range(start + 2, start + 2 + count):
        row = list(map(int, lines[i].split()))
        if row[1] == 1 and row[3] == 2:
            offset = 3 + row[2]
            edge = tuple(sorted(row[offset:]))
            require(len(edge) == 2, 'Fixture edge arity')
            row[3] = row[4] = EDGE_TAG
            lines[i] = ' '.join(map(str, row))
            break
    require(edge is not None, 'Fixture has no right boundary edge')
    start = lines.index('$PhysicalNames')
    lines[start + 1] = str(int(lines[start + 1]) + 1)
    lines.insert(lines.index('$EndPhysicalNames'), f'1 {EDGE_TAG} "single_edge"')
    path.write_text('\n'.join(lines) + '\n')
    return edge


def problem(runner, space):
    name, topology, degree = space
    folder = runner.work / name
    if folder.exists():
        shutil.rmtree(folder)
    n = 4
    path = generate(folder, n, topology, '2.2', True, True)
    mesh = folder / 'mesh.msh'
    imported_ids, _ = prepare_fixture_mesh(mesh, layered=False)
    edge = tag_single_edge(mesh)
    cfg = json.loads(path.read_text())
    cfg['mesh'] = str(mesh.resolve())
    cfg['scalar2d'] = explicit_patch(degree)
    right = next(b for b in cfg['scalar2d']['boundaries'] if b['region'] == 'right')
    special = copy.deepcopy(right)
    special['region'] = str(EDGE_TAG)
    cfg['scalar2d']['boundaries'].append(special)
    path.write_text(json.dumps(cfg, indent=2) + '\n')
    partition = folder / 'part'
    runner.command([runner.args.executable, '-case', path, '-prepare', partition,
                    '-parts', 2], folder / 'prepare.log')
    return dict(label=name, space=name, degree=degree, folder=folder, cfg=cfg,
                ranks=2, partition=partition, ids=imported_ids,
                dofs=(2 * n + 1)**2 if degree == 2 else (n + 1)**2,
                cells=(2 if topology == 'tri' else 1) * n * n, edge=edge)


def local_owners(p, solved):
    adjacent = [c for c in solved['dataset']['cells']
                if set(p['edge']).issubset({key[0] for key in c['identity']})]
    require(len(adjacent) == 1, 'Special exterior edge must have one adjacent cell')
    edge_owner = adjacent[0]['rank']
    corners = set()
    for rank in range(p['ranks']):
        records, _ = read_piece(solved['folder'] / f'solution_rank{rank}.vtu',
                                rank, p['degree'])
        for _, _, owner, position in records:
            if abs(position[0]) < 1e-14 and abs(position[1]) < 1e-14:
                corners.add(owner)
    require(len(corners) == 1, 'Lower-left corner must have one owner')
    return edge_owner, corners.pop()


def rejection(runner, p, label, cfg, phase, owner, reason):
    # Even a rejected first time step receives a checkpoint destination, so an
    # accidental partial publication is observable independently of field I/O.
    folder = p['folder'] / label
    checkpoint = folder / 'checkpoint'
    before = snapshot(p['partition'])
    prefix = 'P2' if p['degree'] == 2 else 'Scalar'
    expected = f'{prefix} {phase} failed on rank {owner}'
    runner.solve(p, label, cfg=cfg, error=expected,
                 extra=('-checkpoint', checkpoint))
    text = (folder / 'run.log').read_text()
    require(reason in text, f'Missing rejection reason {reason!r}: {text[-5000:]}')
    require(not list(folder.glob('solution*')), 'Failed assembly published a field or series')
    require(not checkpoint.exists() or not snapshot(checkpoint),
            'Failed assembly published checkpoint data')
    require(snapshot(p['partition']) == before, 'Rejected solve modified its partition input')
    require('scalar_step=' not in text and 'scalar_p2 ' not in text,
            'Rejected first step was reported as accepted')
    runner.record(p['space'] + '-' + label, ranks=2, rejected=True,
                  failing_rank=owner, expected_error=expected, reason=reason,
                  fields_published=0, checkpoint_files=0, partition_unchanged=True)


def run(runner):
    for space in SPACES:
        p = problem(runner, space)
        solved = runner.solve(p, 'explicit-boundaries')
        errors = norms(solved['dataset'], lambda x, y: (1 + x + 2*y, 1., 2.))
        require(errors['l2_error'] < 2e-10 and errors['h1_error'] < 2e-9,
                f'Explicit affine tensor patch failed: {errors}')
        edge_owner, corner_owner = local_owners(p, solved)
        runner.record(p['space'] + '-explicit-boundaries', ranks=2,
                      edge_owner=edge_owner, corner_owner=corner_owner, **errors)

        cfg = copy.deepcopy(p['cfg'])
        cfg['scalar2d'].update(mode='diffusion', steps=1, initial=0)
        special = next(b for b in cfg['scalar2d']['boundaries']
                       if b['region'] == str(EDGE_TAG))
        special.update(type='neumann', value=polynomial([1, 0, 0, 0, 0, 0], rate=1e6))
        special.pop('coefficient')
        reason = ('Non-finite P2 input function' if p['degree'] == 2
                  else 'Non-finite scalar function')
        rejection(runner, p, 'edge-overflow', cfg, 'assembly data', edge_owner, reason)

        cfg = copy.deepcopy(p['cfg'])
        cfg['scalar2d'].update(mode='diffusion', steps=1, initial=0)
        for boundary in cfg['scalar2d']['boundaries']:
            if boundary['region'] in ('left', 'bottom'):
                boundary['value'] = 0 if boundary['region'] == 'left' else 1
        reason = ('Conflicting P2 Dirichlet data' if p['degree'] == 2
                  else 'Conflicting Dirichlet corner values')
        rejection(runner, p, 'corner-conflict', cfg, 'assembly data', corner_owner, reason)

        cfg = copy.deepcopy(p['cfg'])
        cfg['scalar2d'].update(mode='diffusion', steps=1, initial=0)
        cfg['scalar2d']['boundaries'] = [b for b in cfg['scalar2d']['boundaries']
                                        if b['region'] != str(EDGE_TAG)]
        reason = ('Missing P2 boundary condition' if p['degree'] == 2
                  else 'Every scalar exterior edge requires a boundary condition')
        rejection(runner, p, 'missing-edge', cfg, 'geometry', edge_owner, reason)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    args = parser.parse_args()
    args.checks = 'assembly'
    runner = Runner(args)
    try:
        run(runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc())
        raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks,
                          cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']),
                          evidence=str(runner.work / 'evidence.json'))))


if __name__ == '__main__':
    main()
