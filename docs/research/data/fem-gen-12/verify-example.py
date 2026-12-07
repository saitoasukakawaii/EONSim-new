"""Read the unchanged real-ID example outputs and verify their uniform storage."""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET
import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT/'tests'))
from verify_scalar_capacity import quadrature
from verify_scalar_time_series import series_factor, step_schedule, uniform_reference


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_dataset(path):
    pieces = [path.parent/p.attrib['Source'] for p in ET.parse(path).findall('.//Piece')]
    assert len(pieces) == 2
    owned = {}; copies = []; cells = []; cell_ids = set()
    for rank, piece_path in enumerate(pieces):
        piece = ET.parse(piece_path).find('.//Piece')
        arrays = {a.attrib['Name']: a for a in piece.findall('./PointData/DataArray')}
        assert arrays['mesh_node_id'].attrib['type'] == 'Int64'
        ids = list(map(int, arrays['mesh_node_id'].text.split()))
        owners = list(map(int, arrays['owner'].text.split()))
        values = list(map(float, arrays['u'].text.split()))
        raw = list(map(float, piece.find('./Points/DataArray').text.split()))
        points = [tuple(raw[3*i:3*i+3]) for i in range(len(ids))]
        assert len(ids) == int(piece.attrib['NumberOfPoints']) == len(owners) == len(values)
        for key, owner, value in zip(ids, owners, values):
            assert math.isfinite(value)
            copies.append((key, value))
            if owner == rank:
                assert key not in owned
                owned[key] = value
        connectivity = {a.attrib['Name']: list(map(int, a.text.split()))
                        for a in piece.findall('./Cells/DataArray')}
        first = 0
        for end, kind in zip(connectivity['offsets'], connectivity['types']):
            local = connectivity['connectivity'][first:end]; first = end
            assert kind in (5, 9) and len(local) == (3 if kind == 5 else 4)
            identity = tuple(sorted(ids[i] for i in local))
            assert identity not in cell_ids
            cell_ids.add(identity)
            cells.append(dict(kind=kind, points=[points[i] for i in local], values=[values[i] for i in local]))
    assert len(owned) == 25 and len(cells) == 24
    assert {kind: sum(cell['kind'] == kind for cell in cells) for kind in (5, 9)} == {5: 16, 9: 8}
    ghost_error = max(abs(value-owned[key]) for key, value in copies)
    assert ghost_error < 2e-9
    area = integral = 0.
    for cell in cells:
        for _, _, shape, _, weight in quadrature(cell):
            area += weight
            integral += weight*sum(n*u for n, u in zip(shape, cell['values']))
    assert abs(area-1.) < 2e-12
    return owned, integral, ghost_error


config = yaml.safe_load((HERE/'time_series.yaml').read_text())
target = uniform_reference(config)
schedule = step_schedule(config)
history = []
for line in (HERE/'solve.log').read_text().splitlines():
    if line.startswith('scalar_step='):
        history.append({key: float(value) for key, value in (entry.split('=') for entry in line.split())})
entries = ET.parse(HERE/'time_series.pvd').findall('.//DataSet')
assert len(entries) == len(history) == len(target) == 9
records = []
for index, (entry, row, expected, interval) in enumerate(zip(entries, history, target, schedule)):
    endpoint = expected['time']; dt = interval['h']
    expected_order = 1 if index == 0 or schedule[index-1]['event'] else 2
    assert abs(float(entry.attrib['timestep'])-endpoint) < 2e-14
    assert abs(row['time']-endpoint) < 2e-14 and abs(row['evaluation_time']-endpoint) < 2e-14
    assert abs(row['accepted_dt']-dt) < 2e-14 and row['time_order'] == expected_order
    field, integral, ghost_error = read_dataset(HERE/entry.attrib['file'])
    field_error = max(abs(value-expected['value']) for value in field.values())
    integral_error = abs(integral-expected['value'])
    assert field_error < 2e-9 and integral_error < 2e-9
    assert abs(row['integral']-integral) < 2e-9
    source = series_factor(config['scalar2d']['source']['time_series'], endpoint)
    assert abs(row['stage_source_integral']-source) < 2e-12
    balance = abs(row['stage_rate_integral']-source)
    assert balance < 2e-9
    records.append(dict(time=endpoint, order=expected_order, discrete_reference=expected['value'],
                        continuous_storage=expected['exact_continuous'],
                        emitted_integral=row['integral'], independent_fe_integral=integral,
                        field_max_abs=field_error, integral_abs=integral_error,
                        ghost_max_abs=ghost_error, storage_balance_abs=balance))
assert abs(records[-1]['continuous_storage']-2.165) < 1e-14
assert abs(records[-1]['emitted_integral']-records[-1]['continuous_storage']) > .02
exe = ROOT/'build/gen12-release/eonsim'
result = dict(status='passed', ranks=2, nodes=25, cells={'Tri3': 16, 'Quad4': 8},
              source_head=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=ROOT, text=True).strip(),
              binary_sha256=digest(exe),
              commands=[dict(cwd=str(HERE), argv=[str(exe), '-case', 'time_series.yaml', '-prepare', 'part', '-parts', '2']),
                        dict(cwd=str(HERE), argv=['<LOCKED_PREFIX>/bin/mpiexec',
                                                  '-n', '2', str(exe), '-case', 'time_series.yaml', '-partition', 'part'])],
              inputs={name: digest(HERE/name) for name in ('time_series.yaml', 'layered_capacity.msh')},
              logs={name: digest(HERE/name) for name in ('prepare.log', 'solve.log')},
              max_field_error=max(row['field_max_abs'] for row in records),
              max_integral_error=max(row['integral_abs'] for row in records),
              max_storage_balance=max(row['storage_balance_abs'] for row in records),
              final_discrete_integral=records[-1]['emitted_integral'],
              final_continuous_integral=records[-1]['continuous_storage'],
              temporal_discretization_difference=records[-1]['emitted_integral']-records[-1]['continuous_storage'],
              records=records)
(HERE/'validation.json').write_text(json.dumps(result, indent=2)+'\n')
print(json.dumps({key: value for key, value in result.items() if key not in ('records', 'commands', 'inputs', 'logs')}, indent=2))
