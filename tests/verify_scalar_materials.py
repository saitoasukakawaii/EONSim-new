"""Independent scalar material oracles using real PETSc/MPI CLI solutions.

The reference fields, their derivatives and interface fluxes are analytical.
Five-point Gauss integration of the emitted FE field is independent of the
production four-point quadrature and manufactured-solution diagnostics.
"""
import argparse
import copy
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import traceback
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'cases/scalar2d'))
from generate import generate

SPACES = (('tri_p1', 'tri', 1), ('quad_q1', 'quad', 1), ('tri_p2', 'tri', 2))
TENSOR = [[3., 1.], [1., 2.]]
LEFT = [[1., 0.], [0., 4.]]
RIGHT = [[2., 0.], [0., 3.]]
GAUSS = tuple(((1+x)/2, w/2) for x, w in (
    (-.9061798459386640, .2369268850561891),
    (-.5384693101056831, .4786286704993665),
    (0., .5688888888888889),
    (.5384693101056831, .4786286704993665),
    (.9061798459386640, .2369268850561891)))


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def snapshot(folder):
    return {str(p.relative_to(folder)): digest(p)
            for p in sorted(folder.rglob('*')) if p.is_file()}


def polynomial(values, rate=0):
    return dict(polynomial=values, rate=rate)


def explicit_patch(degree, quadratic=False, transient=False):
    # K=[[3,1],[1,2]]. Affine: grad(u)=(1,2), K grad(u)=(5,5).
    # Quadratic: u=1+x+2y+x^2+xy+2y^2, -div(K grad(u))=-16.
    # On y=1, n.K.grad(u)=14+4x. On x=1, adding 2u gives
    # 18+13y+4y^2. These constants are independent analytical data.
    u = [1, 1, 2, 1, 1, 2] if quadratic else [1, 1, 2, 0, 0, 0]
    rate = -1 if transient else 0
    source = polynomial([-17, -1, -2, -1, -1, -2], rate) if transient else (-16 if quadratic else 0)
    return dict(degree=degree, mode='diffusion' if transient else 'poisson',
                diffusivity=copy.deepcopy(TENSOR), capacity=1, dt=.035, steps=4,
                source=source, initial=polynomial(u), boundaries=[
                    dict(region='left', type='dirichlet', value=polynomial(u, rate)),
                    dict(region='bottom', type='dirichlet', value=polynomial(u, rate)),
                    dict(region='right', type='robin', coefficient=2,
                         value=polynomial([18, 0, 13, 0, 0, 4] if quadratic else [9, 0, 4, 0, 0, 0], rate)),
                    dict(region='top', type='neumann',
                         value=polynomial([14, 4, 0, 0, 0, 0] if quadratic else [5, 0, 0, 0, 0, 0], rate))])


def layered_material(degree, transient=False):
    # The default differs from both regions, so ignored overrides cannot pass.
    return dict(degree=degree, mode='diffusion' if transient else 'poisson',
                diffusivity=9, regions={'domain': copy.deepcopy(LEFT), '20': copy.deepcopy(RIGHT)},
                capacity=1, dt=.035, steps=4, initial=0, source=1 if transient else 0,
                boundaries=[dict(region='left', type='dirichlet', value=0),
                            dict(region='right', type='dirichlet', value=0 if transient else .75),
                            dict(region='bottom', type='neumann', value=0),
                            dict(region='top', type='neumann', value=0)])


def prepare_fixture_mesh(path, layered, singleton=False):
    """Only edit the test's generated Gmsh 2.2 file, never production readers."""
    lines = path.read_text().splitlines()
    start = lines.index('$Nodes'); count = int(lines[start+1])
    coordinates = {}; remap = {}; singleton_nodes = None
    for i in range(start+2, start+2+count):
        row = lines[i].split(); original = int(row[0])
        coordinates[original] = tuple(map(float, row[1:]))
        remap[original] = original + 2**53
        lines[i] = ' '.join([str(remap[original])] + row[1:])
    start = lines.index('$Elements'); count = int(lines[start+1])
    for i in range(start+2, start+2+count):
        row = list(map(int, lines[i].split())); offset = 3+row[2]
        if layered and row[1] in (2, 3):
            xs = [coordinates[n][0] for n in row[offset:]]
            require(max(xs) <= .5 or min(xs) >= .5, 'Layer fixture cell crosses the interface')
            if sum(xs)/len(xs) > .5:
                row[3] = row[4] = 20
        elif singleton and singleton_nodes is None and row[1] == 2:
            singleton_nodes = tuple(sorted(remap[n] for n in row[offset:]))
            row[3] = row[4] = 20
        row[offset:] = [remap[n] for n in row[offset:]]
        lines[i] = ' '.join(map(str, row))
    if layered or singleton:
        index = lines.index('$PhysicalNames')
        lines[index+1] = str(int(lines[index+1])+1)
        lines.insert(lines.index('$EndPhysicalNames'), '2 20 "right_material"')
    path.write_text('\n'.join(lines)+'\n')
    require(not singleton or singleton_nodes is not None, 'Missing singleton material cell')
    return set(remap.values()), singleton_nodes


def read_piece(path, rank, degree):
    tree = ET.parse(path); piece = tree.find('.//Piece')
    count = int(piece.attrib['NumberOfPoints']); cell_count = int(piece.attrib['NumberOfCells'])
    arrays = {a.attrib['Name']: a for a in piece.findall('./PointData/DataArray')}
    fields = {name: (a.text or '').split() for name, a in arrays.items()}
    require(all(len(v) == count for v in fields.values()), f'{path}: point array length')
    names = ('entity_first', 'entity_second') if degree == 2 else ('mesh_node_id',)
    require(all(arrays[k].attrib['type'] == 'Int64' for k in names), 'Entity IDs must remain Int64')
    # Stable identities never pass through float, including IDs beyond 2^53.
    keys = [tuple(int(fields[k][i]) for k in names) for i in range(count)]
    require(len(set(keys)) == count and all(min(k) > 2**53 for k in keys), 'Invalid/rounded entity IDs')
    raw = list(map(float, piece.find('./Points/DataArray').text.split()))
    require(len(raw) == 3*count and all(math.isfinite(x) for x in raw), 'Invalid point coordinates')
    points = [tuple(raw[3*i:3*i+3]) for i in range(count)]
    values = [float(v) for v in fields['u']]
    rates = [float(v) for v in fields['algorithmic_rate']] if 'algorithmic_rate' in fields else None
    require(all(math.isfinite(v) for v in values+(rates or [])), 'Non-finite emitted field')
    records = [(keys[i], tuple([values[i]]+([rates[i]] if rates is not None else [])),
                int(fields['owner'][i]), points[i]) for i in range(count)]
    cell_arrays = {a.attrib['Name']: list(map(int, (a.text or '').split()))
                   for a in piece.findall('./Cells/DataArray')}
    require(len(cell_arrays['types']) == len(cell_arrays['offsets']) == cell_count, 'Cell array length')
    cells = []; previous = 0
    for end, kind in zip(cell_arrays['offsets'], cell_arrays['types']):
        indices = cell_arrays['connectivity'][previous:end]; previous = end
        require(kind in (5, 9, 22) and len(indices) == {5: 3, 9: 4, 22: 6}[kind], 'VTK topology or arity')
        require((degree == 2) == (kind == 22), 'Output degree does not match case')
        require(all(0 <= i < count for i in indices), 'Invalid connectivity')
        corners = 4 if kind == 9 else 3
        cells.append(dict(kind=kind, points=[points[i] for i in indices], values=[values[i] for i in indices],
                          identity=tuple(sorted(keys[i] for i in indices[:corners]))))
    require(previous == len(cell_arrays['connectivity']), 'Unused cell connectivity')
    return records, cells


def read_dataset(path, degree, expected_dofs, expected_cells, imported_ids):
    if path.suffix == '.pvtu':
        sources = ET.parse(path).findall('.//Piece')
        require(sources, 'Empty PVTU')
        pieces = [path.parent/p.attrib['Source'] for p in sources]
    else:
        pieces = [path]
    owned = {}; points = {}; copies = []; cells = []; cell_ids = set()
    for rank, piece in enumerate(pieces):
        records, local_cells = read_piece(piece, rank, degree)
        for key, field, owner, point in records:
            require(0 <= owner < len(pieces), 'Invalid point owner')
            copies.append((key, field))
            if owner == rank:
                require(key not in owned, 'Duplicate owned field identity')
                owned[key] = field; points[key] = point
        for cell in local_cells:
            require(cell['identity'] not in cell_ids, 'Cell integrated by more than one rank')
            cell['rank'] = rank
            cell_ids.add(cell['identity']); cells.append(cell)
    require(len(owned) == expected_dofs and len(cells) == expected_cells, 'Incomplete global field/cell coverage')
    for key, field in copies:
        require(key in owned and max(abs(a-b) for a, b in zip(field, owned[key])) < 2e-9, 'Ghost field differs from owner')
    emitted_vertices = {k[0] for k in owned if degree == 1 or k[0] == k[1]}
    require(emitted_vertices == imported_ids, 'Output imported IDs differ from exact source integer tags')
    return dict(fields=owned, points=points, cells=cells)


def field_difference(left, right, tolerance):
    require(left and left.keys() == right.keys(), 'Field identity mismatch or empty comparison')
    require(all(len(left[k]) == len(right[k]) for k in left), 'Field component mismatch')
    gap = max(abs(a-b) for k in left for a, b in zip(left[k], right[k]))
    require(math.isfinite(gap) and gap < tolerance, f'Field difference {gap} >= {tolerance}')
    return dict(max_abs=gap, scalar_pairs=sum(map(len, left.values())), tolerance=tolerance)


def evaluate_cell(cell, r, s):
    """Reconstruct the emitted nodal polynomial and physical derivative."""
    if cell['kind'] == 9:
        shape = [(1-r)*(1-s), r*(1-s), r*s, (1-r)*s]
        derivatives = [(-(1-s), -(1-r)), (1-s, -r), (s, r), (-s, 1-r)]
    else:
        shape = [1-r-s, r, s]; derivatives = [(-1., -1.), (1., 0.), (0., 1.)]
    xy = [sum(n*p[d] for n, p in zip(shape, cell['points'])) for d in range(2)]
    origin = cell['points'][0]
    a = sum((p[0]-origin[0])*g[0] for p, g in zip(cell['points'], derivatives))
    b = sum((p[0]-origin[0])*g[1] for p, g in zip(cell['points'], derivatives))
    c = sum((p[1]-origin[1])*g[0] for p, g in zip(cell['points'], derivatives))
    d = sum((p[1]-origin[1])*g[1] for p, g in zip(cell['points'], derivatives))
    determinant = a*d-b*c
    require(determinant > 0 and math.isfinite(determinant), 'Invalid emitted cell geometry')
    if cell['kind'] == 22:
        l = 1-r-s
        shape = [l*(2*l-1), r*(2*r-1), s*(2*s-1), 4*l*r, 4*r*s, 4*s*l]
        derivatives = [(-(4*l-1), -(4*l-1)), (4*r-1, 0.), (0., 4*s-1),
                       (4*(l-r), -4*r), (4*s, 4*r), (-4*s, 4*(l-s))]
    value = sum(n*u for n, u in zip(shape, cell['values']))
    dr = sum(g[0]*u for g, u in zip(derivatives, cell['values']))
    ds = sum(g[1]*u for g, u in zip(derivatives, cell['values']))
    return xy[0], xy[1], value, (d*dr-c*ds)/determinant, (-b*dr+a*ds)/determinant, determinant


def norms(dataset, exact):
    l2 = h1 = area = integral = 0.
    for cell in dataset['cells']:
        for r, wr in GAUSS:
            for t, wt in GAUSS:
                s = t if cell['kind'] == 9 else (1-r)*t
                weight = wr*wt*(1 if cell['kind'] == 9 else 1-r)
                x, y, value, gx, gy, determinant = evaluate_cell(cell, r, s)
                expected, dx, dy = exact(x, y)
                weight *= determinant
                area += weight; integral += weight*value
                l2 += weight*(value-expected)**2
                h1 += weight*((gx-dx)**2+(gy-dy)**2)
    require(abs(area-1) < 2e-12, f'Unexpected integrated area {area}')
    return dict(l2_error=math.sqrt(l2), h1_error=math.sqrt(h1), area=area, integral=integral)


def edge_fluxes(dataset, layered=False):
    totals = dict(left=0., right=0., outer=0.)
    lengths = dict(left=0., right=0.)
    maximum = 0.
    for cell in dataset['cells']:
        refs = [(0., 0.), (1., 0.), (1., 1.), (0., 1.)] if cell['kind'] == 9 else [(0., 0.), (1., 0.), (0., 1.)]
        vertices = cell['points'][:len(refs)]
        side = 'left' if sum(p[0] for p in vertices)/len(vertices) < .5 else 'right'
        material = (LEFT if side == 'left' else RIGHT) if layered else TENSOR
        for i, first in enumerate(vertices):
            j = (i+1) % len(vertices); second = vertices[j]
            interface = layered and abs(first[0]-.5) < 1e-13 and abs(second[0]-.5) < 1e-13
            boundary = next(((axis, limit) for axis in (0, 1) for limit in (0, 1)
                             if abs(first[axis]-limit) < 1e-13 and abs(second[axis]-limit) < 1e-13), None)
            if not interface and boundary is None:
                continue
            length = math.hypot(second[0]-first[0], second[1]-first[1])
            if interface:
                lengths[side] += length
            for t, weight in GAUSS:
                r, s = ((1-t)*refs[i][d]+t*refs[j][d] for d in range(2))
                _, _, _, gx, gy, _ = evaluate_cell(cell, r, s)
                flux = [material[0][0]*gx+material[0][1]*gy,
                        material[1][0]*gx+material[1][1]*gy]
                if interface:
                    # Both traces use the same +x normal for continuity.
                    totals[side] += weight*length*flux[0]
                    maximum = max(maximum, abs(flux[0]-1))
                if boundary is not None:
                    axis, limit = boundary
                    totals['outer'] += weight*length*flux[axis]*(1 if limit else -1)
    if layered:
        require(all(abs(v-1) < 1e-12 for v in lengths.values()), 'Incomplete/duplicated interface trace coverage')
        require(maximum < 2e-9 and all(abs(totals[k]-1) < 2e-9 for k in ('left', 'right')), 'Recovered interface flux is not one')
        totals.update(interface_max_abs=maximum, interface_lengths=lengths,
                      outward_flux_sum=totals['left']-totals['right'])
    return totals


class Runner:
    def __init__(self, args):
        self.args = args; self.work = args.work.resolve(); self.work.mkdir(parents=True, exist_ok=True)
        self.evidence = dict(checks=args.checks, status='running', binary=str(Path(args.executable).resolve()),
                             binary_sha256=digest(args.executable), commands=[], results=[])
        self.store()

    def store(self):
        (self.work/'evidence.json').write_text(json.dumps(self.evidence, indent=2, allow_nan=False)+'\n')

    def command(self, argv, log, error=None):
        argv = list(map(str, argv)); record = dict(argv=argv, log=str(log), expected_error=error)
        self.evidence['commands'].append(record); self.store()
        result = subprocess.run(argv, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, timeout=90)
        log.parent.mkdir(parents=True, exist_ok=True); log.write_text(result.stdout)
        record.update(returncode=result.returncode, status='failed'); self.store()
        if error:
            require(result.returncode != 0 and error in result.stdout, f'Expected {error!r}: {result.stdout[-6000:]}')
            require('status=success' not in result.stdout, 'Rejected input reported success')
        else:
            require(result.returncode == 0, f'{argv}: {result.stdout[-6000:]}')
        record['status'] = 'passed'; self.store()
        return result.stdout

    def problem(self, label, space, scalar, n=4, ranks=1, distorted=False, layered=False, scheme=None,
                singleton=False):
        name, topology, degree = space; folder = self.work/label
        if folder.exists():
            shutil.rmtree(folder)
        path = generate(folder, n, topology, '2.2', distorted, ranks == 2)
        ids, singleton_nodes = prepare_fixture_mesh(folder/'mesh.msh', layered, singleton)
        cfg = json.loads(path.read_text()); cfg['mesh'] = str((folder/'mesh.msh').resolve())
        cfg['scalar2d'] = copy.deepcopy(scalar)
        require(scalar['degree'] == degree, 'Fixture degree mismatch')
        if scheme:
            cfg['time'] = dict(scheme=scheme, rho_infinity=.5) if scheme == 'generalized_alpha' else dict(scheme=scheme)
            cfg['time_control'] = dict(step_sizes=[.03, .05, .02, .04])
        path.write_text(json.dumps(cfg, indent=2)+'\n')
        partition = folder/'part'
        self.command([self.args.executable, '-case', path, '-prepare', partition, '-parts', ranks], folder/'prepare.log')
        return dict(label=label, space=name, degree=degree, folder=folder, cfg=cfg, ranks=ranks,
                    partition=partition, ids=ids, dofs=(2*n+1)**2 if degree == 2 else (n+1)**2,
                    cells=(2 if topology == 'tri' else 1)*n*n, singleton_cell=singleton_nodes)

    def solve(self, problem, label='solve', extra=(), error=None, cfg=None):
        folder = problem['folder']/label; folder.mkdir(parents=True, exist_ok=True)
        config = copy.deepcopy(problem['cfg'] if cfg is None else cfg)
        config['output'] = str(folder/'solution.vtu'); case = folder/'case.json'
        case.write_text(json.dumps(config, indent=2)+'\n')
        text = self.command([self.args.mpiexec, '-n', problem['ranks'], self.args.executable,
                             '-case', case, '-partition', problem['partition'], *extra], folder/'run.log', error)
        if error:
            require(not list(folder.glob('solution*')), 'Rejected solve published a field or sequence')
            return None
        require('status=success' in text and 'step_retry=' not in text, 'Expected an accepted trajectory without retries')
        history = []
        for line in text.splitlines():
            if line.startswith('scalar_p2 '):
                line = line.split(' ', 1)[1]
            elif not line.startswith('scalar_step='):
                continue
            row = {k: float(v) for k, v in (item.split('=', 1) for item in line.split())}
            require(all(math.isfinite(v) for v in row.values()), 'Non-finite history column')
            history.append(row)
        require(history, 'Missing scalar history')
        output = folder/('solution.pvtu' if problem['ranks'] > 1 else 'solution.vtu')
        dataset = read_dataset(output, problem['degree'], problem['dofs'], problem['cells'], problem['ids'])
        return dict(dataset=dataset, history=history, folder=folder)

    def record(self, label, **values):
        self.evidence['results'].append(dict(case=label, **values)); self.store()


def run_space(runner):
    for space in SPACES:
        reference = None
        for ranks in (1, 2):
            problem = runner.problem(f'tensor-patch-{space[0]}-mpi{ranks}', space, explicit_patch(space[2]),
                                     ranks=ranks, distorted=True)
            result = runner.solve(problem); data = result['dataset']
            error = norms(data, lambda x, y: (1+x+2*y, 1., 2.)); flux = edge_fluxes(data)
            require(error['l2_error'] < 2e-10 and error['h1_error'] < 2e-9, f'Anisotropic affine patch: {error}')
            require(abs(flux['outer']) < 2e-9, 'Affine boundary flux does not balance')
            comparison = field_difference(reference, data['fields'], 2e-9) if reference else None
            runner.record(problem['label'], ranks=ranks, independent_norms=error, recovered_flux=flux, mpi=comparison)
            reference = data['fields']
    problem = runner.problem('tensor-quadratic-p2', SPACES[2], explicit_patch(2, quadratic=True), ranks=2, distorted=True)
    result = runner.solve(problem); data = result['dataset']
    error = norms(data, lambda x, y: (1+x+2*y+x*x+x*y+2*y*y, 1+2*x+y, 2+x+4*y))
    flux = edge_fluxes(data)
    require(error['l2_error'] < 2e-10 and error['h1_error'] < 2e-9, f'P2 quadratic tensor patch: {error}')
    require(abs(flux['outer']-16) < 2e-9, 'Independent quadratic volume source/boundary flux balance')
    runner.record(problem['label'], independent_norms=error, recovered_flux=flux)
    for space in SPACES:
        reference = None
        for ranks in (1, 2):
            scalar = layered_material(space[2])
            fallback = space[2] == 2 and ranks == 2
            if fallback:
                # Same effective two-material field as MPI1, but the left
                # material comes from the default and only the right is listed.
                scalar['diffusivity'] = copy.deepcopy(LEFT)
                scalar['regions'].pop('domain')
            problem = runner.problem(f'layered-{space[0]}-mpi{ranks}', space, scalar, ranks=ranks, layered=True)
            data = runner.solve(problem)['dataset']
            error = norms(data, lambda x, y: (x if x <= .5 else .5*x+.25, 1. if x < .5 else .5, 0.))
            flux = edge_fluxes(data, layered=True)
            counts = [{10: 0, 20: 0} for _ in range(ranks)]
            for cell in data['cells']:
                corners = cell['points'][:4 if cell['kind'] == 9 else 3]
                region = 10 if sum(p[0] for p in corners)/len(corners) < .5 else 20
                counts[cell['rank']][region] += 1
            empty_regions = [dict(rank=rank, region=region) for rank, values in enumerate(counts)
                             for region, count in values.items() if count == 0]
            require(error['l2_error'] < 2e-10 and error['h1_error'] < 2e-9, f'Layered patch: {error}')
            require(abs(error['integral']-7/16) < 2e-10 and abs(flux['outer']) < 2e-9, 'Layered exact integral/outer flux')
            comparison = field_difference(reference, data['fields'], 2e-9) if reference else None
            runner.record(problem['label'], ranks=ranks, partial_region_fallback=fallback,
                          region_cells_by_rank=counts, empty_local_regions=empty_regions,
                          independent_norms=error, recovered_flux=flux, mpi=comparison)
            reference = data['fields']
    # A symmetric two-region grid can be cut across both regions by METIS.
    # Mark exactly one triangle instead: its unique cell owner guarantees that
    # the other MPI rank has no region-20 cell, independently of the partition.
    scalar = layered_material(2)
    scalar['boundaries'] = [dict(region=name, type='dirichlet', value=1)
                            for name in ('left', 'right', 'bottom', 'top')]
    problem = runner.problem('singleton-region-p2-mpi2', SPACES[2], scalar, n=2, ranks=2, singleton=True)
    data = runner.solve(problem)['dataset']
    error = norms(data, lambda x, y: (1., 0., 0.))
    require(error['l2_error'] < 2e-10 and error['h1_error'] < 2e-9, f'Empty-local-region constant patch: {error}')
    counts = [{10: 0, 20: 0} for _ in range(2)]
    for cell in data['cells']:
        # P2 vertex identities are exact (source_id, source_id) pairs.
        source_vertices = tuple(key[0] for key in cell['identity'])
        region = 20 if source_vertices == problem['singleton_cell'] else 10
        counts[cell['rank']][region] += 1
    require(sorted(values[20] for values in counts) == [0, 1], 'Singleton material cell ownership is incomplete or duplicated')
    require(all(values[10] > 0 for values in counts), 'Singleton fixture did not retain both active ranks')
    runner.record(problem['label'], ranks=2, independent_norms=error, region_cells_by_rank=counts,
                  singleton_source_vertices=problem['singleton_cell'],
                  empty_local_regions=[dict(rank=rank, region=20) for rank, values in enumerate(counts) if values[20] == 0])
    # The quartic bubble is zero on all exterior edges. With K=[[3,1],[1,2]],
    # -div(K grad(u))=-2+8x+10y-4x^2-8xy-6y^2, a supported user source.
    for space in SPACES:
        previous = None
        for n in (4, 8, 16):
            scalar = dict(degree=space[2], mode='poisson', diffusivity=copy.deepcopy(TENSOR),
                          source=polynomial([-2, 8, 10, -4, -8, -6]),
                          boundaries=[dict(region=name, type='dirichlet', value=0)
                                      for name in ('left', 'right', 'bottom', 'top')])
            problem = runner.problem(f'quartic-{space[0]}-n{n}', space, scalar, n=n, distorted=True)
            data = runner.solve(problem)['dataset']
            error = norms(data, lambda x, y: (x*(1-x)*y*(1-y), (1-2*x)*y*(1-y), x*(1-x)*(1-2*y)))
            require(error['l2_error'] > 0 and error['h1_error'] > 0, 'Non-polynomial-exact case has empty/zero error')
            if previous:
                error['l2_order'] = math.log(previous['l2_error']/error['l2_error'], 2)
                error['h1_order'] = math.log(previous['h1_error']/error['h1_error'], 2)
                if n == 16:
                    target = (2.8, 1.8) if space[2] == 2 else (1.8, .9)
                    require(error['l2_order'] >= target[0] and error['h1_order'] >= target[1], f'{space[0]} spatial order: {error}')
            runner.record(problem['label'], n=n, independent_norms=error)
            previous = error

    # Exercise the production manufactured forcing/normal-flux branch as well
    # as the explicit-user cases above. sin(pi*x)sin(pi*y) has nonzero Hxy;
    # an omitted tensor cross derivative changes the PDE and cannot converge
    # to these independent analytical values/gradients under mesh refinement.
    for space in (SPACES[1], SPACES[2]):
        previous = None
        for n in (4, 8):
            scalar = dict(degree=space[2], mode='poisson', diffusivity=copy.deepcopy(TENSOR),
                          manufactured='sine', boundaries=[
                              dict(region='left', type='dirichlet'),
                              dict(region='bottom', type='dirichlet'),
                              dict(region='right', type='robin', coefficient=2),
                              dict(region='top', type='neumann')])
            problem = runner.problem(f'manufactured-sine-{space[0]}-n{n}', space, scalar, n=n,
                                     distorted=space[1] == 'quad')
            data = runner.solve(problem)['dataset']
            pi = math.pi
            error = norms(data, lambda x, y: (math.sin(pi*x)*math.sin(pi*y),
                          pi*math.cos(pi*x)*math.sin(pi*y), pi*math.sin(pi*x)*math.cos(pi*y)))
            require(error['l2_error'] > 0 and error['h1_error'] > 0, 'Empty sine error comparison')
            if previous:
                error['l2_order'] = math.log(previous['l2_error']/error['l2_error'], 2)
                error['h1_order'] = math.log(previous['h1_error']/error['h1_error'], 2)
                target = (2.8, 1.8) if space[2] == 2 else (1.8, .9)
                require(error['l2_order'] >= target[0] and error['h1_order'] >= target[1],
                        f'{space[0]} tensor sine manufactured convergence: {error}')
            runner.record(problem['label'], n=n, independent_norms=error)
            previous = error


def accepted_snapshots(problem, result, restarted=False):
    folder = result['folder']; pvd = folder/('solution_restart2.pvd' if restarted else 'solution.pvd')
    entries = ET.parse(pvd).findall('.//DataSet'); history = result['history']
    require(len(entries) == len(history) and entries, 'Accepted snapshot count differs from actual steps')
    datasets = []
    for entry, row in zip(entries, history):
        require(abs(float(entry.attrib['timestep'])-row['time']) < 1e-14, 'PVD time mismatch')
        datasets.append(read_dataset(folder/entry.attrib['file'], problem['degree'], problem['dofs'], problem['cells'], problem['ids']))
    require(datasets[-1]['fields'] == result['dataset']['fields'], 'Final output differs from final accepted snapshot')
    return datasets


def run_restart(runner):
    scenarios = [('tensor-alpha-q1', SPACES[1], explicit_patch(1, True, True), 'generalized_alpha', False),
                 ('layered-bdf2-p2', SPACES[2], layered_material(2, True), 'bdf2', True)]
    for label, space, scalar, scheme, layered in scenarios:
        problem = runner.problem(label, space, scalar, ranks=2, layered=layered, scheme=scheme)
        full = runner.solve(problem, 'full'); full_steps = accepted_snapshots(problem, full)
        require([int(r['scalar_step']) for r in full['history']] == [1, 2, 3, 4], 'Full trajectory is not four steps')
        for row, time in zip(full['history'], (.03, .08, .10, .14)):
            require(abs(row['time']-time) < 1e-14, 'Variable step schedule changed')
        checkpoint = problem['folder']/'checkpoint'
        partial = runner.solve(problem, 'partial', ['-stop_after', 2, '-checkpoint', checkpoint])
        require([int(r['scalar_step']) for r in partial['history']] == [1, 2], 'Partial trajectory is not two steps')
        partial_steps = accepted_snapshots(problem, partial)
        tolerance = 2e-8 if space[2] == 2 else 2e-9
        for left, right in zip(full_steps[:2], partial_steps):
            field_difference(left['fields'], right['fields'], tolerance)
        current = (checkpoint/'current').read_text().split(); require(current[0] == 'EONSim_checkpoint_v3', 'Checkpoint format changed')
        manifest = (checkpoint/current[1]/'manifest').read_text().split()
        require(manifest[:3] == ['EONSim_checkpoint_v3', '2', '2'] and abs(float(manifest[3])-.08) < 1e-14, 'Checkpoint generation is not MPI2 step2')
        before = snapshot(checkpoint); published = snapshot(partial['folder'])
        restored = runner.solve(problem, 'restored', ['-restart', checkpoint])
        require([int(r['scalar_step']) for r in restored['history']] == [3, 4], 'Restart did not resume steps three/four')
        restored_steps = accepted_snapshots(problem, restored, restarted=True)
        comparisons = [field_difference(a['fields'], b['fields'], tolerance)
                       for a, b in zip(full_steps[2:], restored_steps)]
        for left, right in zip(full['history'][2:], restored['history']):
            require(left.keys() == right.keys() and max(abs(left[k]-right[k]) for k in left) < 2e-9, 'Restart history mismatch')
        if scheme == 'generalized_alpha':
            require(all(len(v) == 2 for v in restored['dataset']['fields'].values()), 'Missing algorithmic rate')
            require(max(abs(v[1]) for v in restored['dataset']['fields'].values()) > 1e-3, 'Trivial algorithmic rate')
        require(snapshot(checkpoint) == before and snapshot(partial['folder']) == published, 'Restart modified source checkpoint/output')
        changed = copy.deepcopy(problem['cfg'])
        if layered:
            changed['scalar2d']['regions']['20'][0][0] = 2.25
        else:
            changed['scalar2d']['diffusivity'][0][1] = changed['scalar2d']['diffusivity'][1][0] = .75
        runner.solve(problem, 'changed-material', ['-restart', checkpoint, '-checkpoint', checkpoint],
                     error='Checkpoint mesh/partition/physics mismatch', cfg=changed)
        require(snapshot(checkpoint) == before and snapshot(partial['folder']) == published, 'Rejected material restart polluted accepted state')
        runner.record(label, ranks=2, scheme=scheme, accepted_steps=[1, 2, 3, 4],
                      restart_comparisons=comparisons, checkpoint_unchanged=True,
                      changed_material_rejected=True, original_output_unchanged=True)


def run_failure(runner):
    problem = runner.problem('invalid-material-inputs', SPACES[0], explicit_patch(1), ranks=1)
    invalid = [('shape', [1, 2, 3], '2x2'),
               ('asymmetric', [[2, .5], [.25, 1]], 'symmetric'),
               ('singular', [[1, 1], [1, 1]], 'positive definite'),
               ('indefinite', [[1, 2], [2, 1]], 'positive definite'),
               ('nonfinite-scalar', '.nan', 'finite'),
               ('nonfinite-tensor', [[1, '.inf'], ['.inf', 1]], 'finite'),
               ('nonpositive-scalar', 0, 'positive')]
    for label, material, error in invalid:
        cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['diffusivity'] = material
        runner.solve(problem, label, error=error, cfg=cfg)
        runner.record(label, expected_error=error, rejected=True)
    cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['regions'] = {'domain': [[1, 2], [2, 1]]}
    runner.solve(problem, 'non-spd-region', error='positive definite', cfg=cfg)
    runner.record('non-spd-region', rejected=True)
    for space in (SPACES[0], SPACES[2]):
        problem = runner.problem('region-validation-'+space[0], space, explicit_patch(space[2]), ranks=2)
        for label, regions, error in (
                ('unknown-name', {'missing_region': 2}, 'Unknown physical region'),
                ('absent-tag', {'999': 2}, 'Scalar material tag absent from mesh'),
                ('duplicate-alias', {'domain': 1, '10': 2}, 'Duplicate scalar material tag/name')):
            cfg = copy.deepcopy(problem['cfg']); cfg['scalar2d']['regions'] = regions
            runner.solve(problem, label, error=error, cfg=cfg)
            runner.record(space[0]+'-'+label, ranks=2, expected_error=error, rejected=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--checks', choices=('space', 'restart', 'failure'), required=True)
    args = parser.parse_args(); runner = Runner(args)
    try:
        {'space': run_space, 'restart': run_restart, 'failure': run_failure}[args.checks](runner)
        runner.evidence['status'] = 'passed'
    except Exception as error:
        runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc())
        raise
    finally:
        runner.store()
    print(json.dumps(dict(status='passed', checks=args.checks, cases=len(runner.evidence['results']),
                          commands=len(runner.evidence['commands']), evidence=str(runner.work/'evidence.json'))))


if __name__ == '__main__':
    main()
