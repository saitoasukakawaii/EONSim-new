"""Execute the unchanged regional_source YAML and inspect its real mixed output."""
import argparse
import json
import os
from pathlib import Path
import shutil
import sys
import traceback
import xml.etree.ElementTree as ET

repo = Path.cwd()
sys.path.insert(0, str(repo/'tests'))
from verify_scalar_materials import Runner, digest, field_difference, norms, require
from verify_scalar_source_regions import dense_system, exact_layered, steady_scalar
from verify_scalar_capacity import solve_dense

folder = (repo/'build/fem-gen-11/regional-source-example').resolve()
folder.mkdir(parents=True, exist_ok=True)
args = argparse.Namespace(executable=str(repo/'build/release/eonsim'),
                          mpiexec=str(Path(os.environ['EONSIM_ARCH_DEPS'])/'bin/mpiexec'),
                          work=folder, checks='regional-source-real-mixed-example')
runner = Runner(args)
try:
    for name in ('regional_source.yaml', 'layered_capacity.msh'):
        shutil.copyfile(repo/'cases/scalar2d'/name, folder/name)
    case = folder/'regional_source.yaml'; part = folder/'part'
    runner.command([args.executable, '-case', case, '-prepare', part, '-parts', 2], folder/'prepare.log')
    log = runner.command([args.mpiexec, '-n', 2, args.executable, '-case', case, '-partition', part], folder/'run.log')
    pieces = ET.parse(folder/'regional_source.pvtu').findall('.//Piece')
    data = dict(fields={}, points={}, cells=[]); copies = []
    require(len(pieces) == 2, 'Expected two output pieces')
    for rank, source in enumerate(pieces):
        piece = ET.parse(folder/source.attrib['Source']).find('.//Piece')
        n = int(piece.attrib['NumberOfPoints'])
        raw_arrays = {a.attrib['Name']: a for a in piece.findall('./PointData/DataArray')}
        require(raw_arrays['mesh_node_id'].attrib['type'] == 'Int64', 'Mesh identities lost integer encoding')
        arrays = {name: (a.text or '').split() for name, a in raw_arrays.items()}
        ids = list(map(int, arrays['mesh_node_id'])); owners = list(map(int, arrays['owner']))
        values = list(map(float, arrays['u']))
        raw = list(map(float, piece.find('./Points/DataArray').text.split()))
        points = [tuple(raw[3*i:3*i+3]) for i in range(n)]
        for i in range(n):
            key = (ids[i],); copies.append((key, values[i]))
            if owners[i] == rank:
                require(key not in data['fields'], 'Repeated owned vertex')
                data['fields'][key] = (values[i],); data['points'][key] = points[i]
        ca = {a.attrib['Name']: list(map(int, (a.text or '').split())) for a in piece.findall('./Cells/DataArray')}
        start = 0
        for end, kind in zip(ca['offsets'], ca['types']):
            indices = ca['connectivity'][start:end]; start = end
            data['cells'].append(dict(kind=kind, points=[points[i] for i in indices],
                                      values=[values[i] for i in indices],
                                      identity=tuple(sorted((ids[i],) for i in indices)), rank=rank))
    require(len(data['fields']) == 25 and len(data['cells']) == 24, 'Example mesh size changed')
    require(len({c['identity'] for c in data['cells']}) == 24, 'Repeated owned cell')
    require(sorted({c['kind'] for c in data['cells']}) == [5, 9], 'Example needs Tri3 and Quad4')
    require(all(abs(v-data['fields'][k][0]) < 2e-9 for k, v in copies), 'Ghost copies disagree')
    problem = dict(offset=(0., 0.), cfg=dict(scalar2d=steady_scalar(1)))
    system = dense_system(problem, data); rhs, source = system['load'](0.)
    expected = solve_dense(system['operator'], rhs, system['essential'](0.))
    comparison = field_difference({k: (v,) for k, v in zip(system['keys'], expected)}, data['fields'], 2e-9)
    actual = [data['fields'][k][0] for k in system['keys']]
    integral = sum(w*u for w, u in zip(system['unit'], actual))
    history = next(line for line in log.splitlines() if line.startswith('scalar_step='))
    history = {k: float(v) for k, v in (x.split('=', 1) for x in history.split())}
    require(abs(history['integral']-integral) < 2e-9, 'Reported integral differs from emitted output')
    require(abs(source-4.) < 2e-12 and abs(history['stage_source_integral']-4.) < 2e-12,
            'Example source integral differs from four')
    runner.record('real-regional-source-yaml', ranks=2, cells=24,
                  triangles=sum(c['kind'] == 5 for c in data['cells']),
                  quadrilaterals=sum(c['kind'] == 9 for c in data['cells']), vertices=25,
                  input_sha256=digest(case), mesh_sha256=digest(folder/'layered_capacity.msh'),
                  independent_dense_comparison=comparison, source_integral=source,
                  integral=integral, continuum_integral=7/32,
                  integral_discretization_difference=abs(integral-7/32),
                  continuous_norms=norms(data, exact_layered),
                  output_hashes={p.name: digest(p) for p in folder.glob('regional_source*.vt*')})
    runner.evidence['status'] = 'passed'
except Exception as error:
    runner.evidence.update(status='failed', error=str(error), traceback=traceback.format_exc())
    raise
finally:
    runner.store()
print(json.dumps(runner.evidence['results'][-1], indent=2))
