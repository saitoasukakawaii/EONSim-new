"""Compare two EONSim elastic FSI runs (Python 3.6+, NumPy).

python3 compare_fields.py before after --ranks 32 --steps 200 --interval 10

The first directory is the reference. All L2 norms are unweighted Euclidean
norms. A nonzero difference from an all-zero reference has relative_l2=null.
Numerical differences are reported, not thresholded. Structural failures exit 1.
"""
import argparse
import csv
import gzip
import json
import re
import struct
import sys
import warnings
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


def require(ok, message):
    if not ok:
        raise ValueError(message)


def metrics(a, b):
    def norm(x):
        scale = float(np.max(np.abs(x)))
        return scale * float(np.sqrt(np.sum(np.square(x / scale)))) if scale else 0.

    diff = b - a
    ref, delta = norm(a), norm(diff)
    relative = delta / ref if ref else (None if delta else 0.)
    require(np.isfinite(ref) and np.isfinite(delta) and (relative is None or np.isfinite(relative)),
            'Nonfinite comparison norm')
    # Pointwise percentages are meaningless at a zero crossing. Publish
    # the field-dependent floor and the absolute error there separately.
    floor = max(1.e-30, 1.e-12 * float(np.max(np.abs(a))))
    valid = np.abs(a) > floor
    peak = float(np.max(np.abs(a)))
    worst = float(np.max(np.abs(diff)))
    return dict(count=int(a.size), relative_linf=worst/peak if peak else (None if worst else 0.),
                reference_linf=peak, relative_l2=relative, max_abs=float(np.max(np.abs(diff))),
                relative_floor=floor, near_zero_count=int(np.sum(~valid)),
                near_zero_max_abs=float(np.max(np.abs(diff[~valid]))) if np.any(~valid) else 0.,
                max_relative=float(np.max(np.abs(diff[valid]/a[valid]))) if np.any(valid) else None,
                reference_l2=ref, difference_l2=delta)


def read_csv(path):
    with path.open(newline='') as stream:
        rows = csv.reader(stream, strict=True)
        header = next(rows, [])
        require('step' in header and 'time' in header and len(set(header)) == len(header),
                'Invalid CSV header in {}'.format(path))
        values = np.asarray(list(rows), dtype=np.float64)
    require(values.ndim == 2 and values.shape[1] == len(header) and values.size and np.isfinite(values).all(),
            'Invalid or empty CSV in {}'.format(path))
    return dict(zip(header, values.T))


def histories(roots, stem, last):
    result, timeline = {}, {}
    for suffix in ('.csv', '_pressure_faces.csv'):
        name = stem + suffix
        a, b = [read_csv(root / name) for root in roots]
        require(a.keys() == b.keys(), 'Different column names in ' + name)
        keys = {'step', 'time', 'tag', 'accepted_dt', 'evaluation_time', 'time_order'}
        for key in a:
            if key in keys or key.startswith('rcr_tag'):
                require(np.array_equal(a[key], b[key]), 'Different {} in {}'.format(key, name))
        step = a['step']
        if suffix == '.csv':
            require(step[0] == 1 and np.all(np.diff(step) == 1) and np.all(np.diff(a['time']) > 0)
                    and (last is None or step[-1] == last), 'Missing or unordered steps in ' + name)
            timeline = a
        else:
            require('tag' in a and np.all(a['tag'] == np.floor(a['tag'])), 'Invalid tags in ' + name)
            tags = np.unique(a['tag'])
            require(len(step) == len(tags) * len(timeline['step']) and
                    np.all(np.sort(a['tag'].reshape(-1, len(tags)), axis=1) == tags),
                    'Missing or repeated pressure face rows in ' + name)
            for key in ('step', 'time', 'accepted_dt', 'evaluation_time'):
                if key in timeline:
                    require(key in a and np.array_equal(a[key], np.repeat(timeline[key], len(tags))),
                            'Inconsistent {} in {}'.format(key, name))
        result[name] = dict(rows=len(step), columns={key: metrics(a[key], b[key]) for key in a})
        if suffix != '.csv':
            result[name]['by_tag'] = {
                str(int(t)): {key: metrics(a[key][a['tag'] == t], b[key][b['tag'] == t]) for key in a}
                for t in tags}
    return result, timeline['time']


TYPES = {'Int32': '<i4', 'Int64': '<i8', 'UInt8': 'u1', 'Float64': '<f8'}


def read_piece(path, ranks, solid, boundary):
    # ArrayWriter emits either ASCII or consecutive raw UInt64-length blocks.
    raw = path.read_bytes()
    if raw[:2] == b'\x1f\x8b':
        raw = gzip.decompress(raw)
    pos = raw.find(b'<AppendedData')
    if pos >= 0:
        start = re.match(br'<AppendedData encoding="raw">\s*_', raw[pos:pos+80])
        require(start, 'Unsupported appended encoding in {}'.format(path))
        base = pos + start.end()
        root = ET.fromstring(raw[:pos] + b'</VTKFile>')
        require(root.get('header_type') == 'UInt64' and root.get('byte_order') == 'LittleEndian',
                'Invalid raw header in {}'.format(path))
    else:
        root = ET.fromstring(raw)
    pieces = root.findall('./UnstructuredGrid/Piece')
    require(len(pieces) == 1, 'Expected one VTU piece in {}'.format(path))
    piece = pieces[0]
    n, m = int(piece.attrib['NumberOfPoints']), int(piece.attrib['NumberOfCells'])
    arity = 3 if boundary else 4
    require(n >= 0 and m >= 0, 'Invalid dimensions in {}'.format(path))
    arrays, offset = {}, 0
    for group in piece:
        require(group.tag in ('Points', 'PointData', 'Cells', 'CellData'), 'Unknown VTU group')
        for item in group:
            name = group.tag + '/' + item.get('Name', 'coordinates')
            label = '{} {}'.format(path, name)
            width = int(item.get('NumberOfComponents', 1))
            dtype = np.dtype(TYPES[item.attrib['type']])
            rows = n if group.tag in ('PointData', 'Points') else m
            if name == 'Cells/connectivity':
                rows *= arity
            require(item.tag == 'DataArray' and width > 0 and name not in arrays, 'Invalid array ' + label)
            if pos >= 0:
                length = struct.unpack_from('<Q', raw, base + offset)[0]
                require(item.get('format') == 'appended' and int(item.attrib['offset']) == offset
                        and length == rows * width * dtype.itemsize, 'Invalid binary block ' + label)
                data = np.frombuffer(raw, dtype=dtype, count=rows*width, offset=base+offset+8)
                offset += 8 + length
            else:
                require(item.get('format') == 'ascii', 'Unsupported format ' + label)
                text = (item.text or '').strip()
                with warnings.catch_warnings():
                    warnings.simplefilter('error')
                    data = np.fromstring(text, sep=' ', dtype=dtype) if text else np.empty(0, dtype=dtype)
            require(data.size == rows * width and np.isfinite(data).all(), 'Truncated/nonfinite ' + label)
            arrays[name] = data.reshape(rows, width)
    if pos >= 0:
        require(re.fullmatch(br'\s*</AppendedData>\s*</VTKFile>\s*', raw[base+offset:]),
                'Invalid VTU trailer in {}'.format(path))
    for key in ('Cells/connectivity', 'Cells/offsets', 'Cells/types', 'CellData/physical_tag',
                'CellData/mesh_element_id', 'PointData/mesh_node_id', 'PointData/algebra_node_id',
                'PointData/owner'):
        require(key in arrays and arrays[key].shape[1] == 1 and arrays[key].dtype.kind in 'iu',
                'Missing or invalid {} in {}'.format(key, path))
    fields = {'Points/coordinates': 3, 'PointData/velocity': 3}
    if solid:
        fields['PointData/displacement'] = 3
    else:
        fields.update({'PointData/mesh_displacement': 3, 'PointData/pressure': 1})
    for key, width in fields.items():
        require(key in arrays and arrays[key].dtype.kind == 'f' and arrays[key].shape[1] == width,
                'Missing or invalid {} in {}'.format(key, path))
    cells = arrays['Cells/connectivity'].reshape(m, arity)
    owners = arrays['PointData/owner']
    ids = arrays['PointData/algebra_node_id']
    require(np.all((cells >= 0) & (cells < n)) and np.all(np.diff(np.sort(cells, axis=1)) > 0)
            and np.array_equal(arrays['Cells/offsets'][:, 0], arity*np.arange(1, m+1))
            and np.all(arrays['Cells/types'] == (5 if boundary else 10))
            and np.all((owners >= 0) & (owners < ranks)) and np.all(ids >= 0) and np.unique(ids).size == n,
            'Invalid topology or point identities in {}'.format(path))
    return arrays


def canonical(paths, solid, boundary):
    """Map a repartitioned mesh back to immutable mesh node and element IDs."""
    schema, elements, nodes, ghosts, fields = None, [], [], [], {}
    for rank, path in enumerate(paths):
        a = read_piece(path, len(paths), solid, boundary)
        spec = {k: (v.dtype, v.shape[1]) for k, v in a.items()}
        if schema is None:
            schema = spec
        require(spec == schema, 'Inconsistent piece schema')
        ids = a['PointData/mesh_node_id'][:, 0]
        local = a['Cells/connectivity'].reshape(-1, 3 if boundary else 4)
        elements.append(np.column_stack((a['CellData/mesh_element_id'], a['CellData/physical_tag'],
                                         ids[local])))
        active = np.unique(local)
        nodes.append(ids[active])
        ghosts.append(a['PointData/owner'][active, 0] != rank)
        for key, data in a.items():
            if data.dtype.kind == 'f':
                fields.setdefault(key, []).append(data if key.startswith('CellData/') else data[active])
    elements = np.concatenate(elements)
    order = np.argsort(elements[:, 0])
    require(order.size and np.unique(elements[:, 0]).size == order.size, 'Invalid mesh element IDs')
    active = np.concatenate(nodes)
    priority = np.argsort(np.concatenate(ghosts), kind='mergesort')
    unique, first = np.unique(active[priority], return_index=True)
    arrays = {k: np.concatenate(data)[order if k.startswith('CellData/') else priority[first]]
              for k, data in fields.items()}
    return schema, elements[order], unique, arrays


def compare_pieces(left, right, solid, boundary):
    if len(left) != len(right):
        schema, cells, ids, x = canonical(left, solid, boundary)
        spec, elements, nodes, y = canonical(right, solid, boundary)
        require(schema == spec and np.array_equal(cells, elements) and np.array_equal(ids, nodes),
                'Different physical mesh or field schema')
        return dict(points=len(ids), cells=len(cells), fields={k: metrics(v, y[k]) for k, v in x.items()})
    # Both dual-region files can contain all the nodes of the joined mesh.
    # Limit each norm to referenced points, then count each algebraic ID once.
    schema, fields, cells, ids, owners, ghosts = None, {}, [], [], [], []
    for rank, (old, new) in enumerate(zip(left, right)):
        a, b = [read_piece(p, len(left), solid, boundary) for p in (old, new)]
        current = {k: (v.dtype, v.shape[1]) for k, v in a.items()}
        if schema is None:
            schema = current
        require(current == schema and a.keys() == b.keys(), 'Different VTU schema in {}'.format(new))
        active = np.unique(a['Cells/connectivity'])
        cells.append(a['CellData/mesh_element_id'][:, 0].copy())
        ids.append(a['PointData/algebra_node_id'][active, 0])
        owners.append(a['PointData/owner'][active, 0])
        ghosts.append(owners[-1] != rank)
        for key, x in a.items():
            y = b[key]
            require(x.shape == y.shape and x.dtype == y.dtype, 'Different layout {} {}'.format(new, key))
            if x.dtype.kind != 'f':
                require(np.array_equal(x, y), 'Different partition/topology {} {}'.format(new, key))
            else:
                idx = slice(None) if key.startswith('CellData/') else active
                fields.setdefault(key, []).append((x[idx], y[idx]))
    cells = np.concatenate(cells)
    require(cells.size and np.unique(cells).size == cells.size, 'Empty region or repeated cell IDs')
    # A point's owner need not own a cell of this region (or boundary).
    # Prefer it if present, otherwise take the first active copy.
    ids, owners = np.concatenate(ids), np.concatenate(owners)
    order = np.argsort(np.concatenate(ghosts), kind='mergesort')
    unique, first, inverse = np.unique(ids[order], return_index=True, return_inverse=True)
    keep = order[first]
    require(np.array_equal(owners[order], owners[keep][inverse]), 'Inconsistent shared node ownership')
    result = {}
    for key, chunks in fields.items():
        idx = slice(None) if key.startswith('CellData/') else keep
        x, y = [np.concatenate(parts)[idx] for parts in zip(*chunks)]
        result[key] = metrics(x, y)
    return dict(points=len(unique), cells=len(cells), duplicate_points=len(ids)-len(unique), fields=result)


def inventory(root, stem, ranks, times, interval):
    # Normal output uses <stem>_solid_rankN_boundary.vtu. Projected meshes
    # publish rankN.vtu in a generation directory via a stable PVTU index.
    files = {p.name for p in root.glob(stem + '*.vtu')} | {p.name for p in root.glob(stem + '*.pvtu')}
    steps = sorted({int(m.group(1)) for m in
                    (re.match(re.escape(stem) + r'_step(\d+)', name) for name in files) if m})
    require(steps and steps[0] > 0 and steps[-1] == len(times), 'Missing last snapshot in {}'.format(root))
    if interval is not None:
        require(steps == list(range(interval, len(times), interval)) + [len(times)],
                'Incomplete output interval in {}'.format(root))
    for part in ('', '_solid'):
        series = root / (stem + part + '.pvd')
        if series.exists():
            ext = '.pvtu' if ranks > 1 else '.vtu'
            expected = [(times[s-1], stem + '_step' + str(s) + part + ext) for s in steps]
            actual = [(float(v.attrib['timestep']), v.attrib['file']) for v in ET.parse(str(series)).iter('DataSet')]
            require(expected == actual, 'Inconsistent time series in {}'.format(series))
    boundary = any('_boundary.' in name for name in files)
    result, used = {}, set()
    for step in steps + [None]:
        for solid in (False, True):
            base = stem + ('_step' + str(step) if step else '') + ('_solid' if solid else '')
            for side in ([False, True] if boundary else [False]):
                suffix = '_boundary' if side else ''
                refs = [base + ('_rank' + str(r) if ranks > 1 else '') + suffix + '.vtu' for r in range(ranks)]
                index = base + suffix + '.pvtu'
                if index in files:
                    used.add(index)
                    actual = [p.attrib['Source'] for p in ET.parse(str(root / index)).iter('Piece')]
                    if actual != refs:
                        require(not side and len(actual) == ranks and
                                re.fullmatch(re.escape(base) + r'_pieces/g\d+/rank0\.vtu', actual[0]),
                                'Invalid partition index ' + index)
                        generation = actual[0].rsplit('/', 1)[0]
                        refs = [generation + '/rank' + str(r) + '.vtu' for r in range(ranks)]
                        require(actual == refs, 'Incomplete sampled partition index ' + index)
                paths = [root / name for name in refs]
                for path in paths:
                    require(path.is_file(), 'Missing partition {}'.format(path))
                    if path.parent == root:
                        used.add(path.name)
                result[step, solid, side] = paths
    require(files == used, 'Unexpected snapshots or MPI ranks in {}: {}'.format(root, sorted(files - used)))
    return result


def interface_gaps(inventory):
    """Use only points of active cells, not the extra joined-mesh VTU points."""
    _, _, fluid_ids, fluid = canonical(inventory[None, False, False], False, False)
    _, _, solid_ids, solid = canonical(inventory[None, True, False], True, False)
    ids, i, j = np.intersect1d(fluid_ids, solid_ids, assume_unique=True, return_indices=True)
    require(len(ids) > 0, 'No common active interface nodes')
    result = dict(nodes=int(len(ids)))
    for label, field, quantity in [('displacement', 'mesh_displacement', 'displacement'),
                                   ('velocity', 'velocity', 'velocity'),
                                   ('mesh_velocity', 'mesh_velocity', 'velocity')]:
        if 'PointData/'+field in fluid:
            result[label] = metrics(solid['PointData/'+quantity][j], fluid['PointData/'+field][i])
    return result


def compare(args):
    roots = (args.reference, args.candidate)
    history, times = histories(roots, args.stem, args.steps)
    ranks = (args.ranks, args.candidate_ranks or args.ranks)
    left, right = [inventory(root, args.stem, n, times, args.interval) for root, n in zip(roots, ranks)]
    require(left.keys() == right.keys(), 'Different VTU snapshots or boundary output')
    snapshots = {}
    for (step, solid, boundary), paths in left.items():
        name = 'step' + str(step) if step else 'final'
        region = ('solid' if solid else 'fluid') + ('_boundary' if boundary else '')
        snapshots.setdefault(name, {})[region] = compare_pieces(
            paths, right[step, solid, boundary], solid, boundary)
    gaps = {'interface': interface_gaps(right)} if getattr(args, 'interface', False) else {}
    return dict(reference=str(args.reference), candidate=str(args.candidate), ranks=args.ranks, **gaps,
                candidate_ranks=ranks[1], steps=len(times), snapshots=snapshots, csv=history)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('reference', type=Path)
    parser.add_argument('candidate', type=Path)
    parser.add_argument('--ranks', type=int, required=True)
    parser.add_argument('--candidate-ranks', type=int, help='compare after matching original mesh IDs')
    parser.add_argument('--interface', action='store_true', help='compare fields on common active joined mesh nodes')
    parser.add_argument('--steps', type=int, help='expected number of accepted steps, starting at 1')
    parser.add_argument('--interval', type=int, help='expected fsi.output_interval')
    parser.add_argument('--stem', default='sol', help='output basename without .vtu')
    args = parser.parse_args()
    if any(n is not None and n < 1 for n in (args.ranks, args.candidate_ranks, args.steps, args.interval)):
        parser.error('ranks, steps and interval must be positive')
    if not re.fullmatch(r'[\w.-]+', args.stem):
        parser.error('invalid output basename')
    try:
        with np.errstate(over='raise', invalid='raise', divide='raise'):
            print(json.dumps(compare(args), sort_keys=True, allow_nan=False))
    except (OSError, ValueError, KeyError, ArithmeticError, Warning, struct.error, csv.Error, ET.ParseError) as exc:
        print('Comparison failed: {}'.format(exc), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
