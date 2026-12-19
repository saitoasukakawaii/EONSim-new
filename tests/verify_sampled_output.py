#!/usr/bin/env python3
"""Decode actual ASCII/appended payloads after the native failure/recovery gate."""
import argparse
import pathlib
import struct
import subprocess
import xml.etree.ElementTree as ET


def decode(path):
    raw = path.read_bytes()
    payload = b''
    if b'<AppendedData' in raw:
        xml, rest = raw.split(b'<AppendedData', 1)
        payload = rest.split(b'_', 1)[1]
        root = ET.fromstring(xml + b'</VTKFile>')
    else:
        root = ET.fromstring(raw)
    piece = root.find('./UnstructuredGrid/Piece')
    arrays = {}
    for node in piece.findall('.//DataArray'):
        kind = node.attrib['type']
        if node.attrib['format'] == 'ascii':
            values = [float(x) if kind == 'Float64' else int(x)
                      for x in (node.text or '').split()]
        else:
            offset = int(node.attrib['offset'])
            length, = struct.unpack_from('<Q', payload, offset)
            code = {'Float64': 'd', 'Int64': 'q', 'Int32': 'i', 'UInt8': 'B'}[kind]
            size = struct.calcsize(code)
            assert length % size == 0
            values = list(struct.unpack_from('<' + code * (length // size), payload, offset + 8))
        arrays[node.attrib.get('Name', 'coordinates')] = values
    return int(piece.attrib['NumberOfPoints']), int(piece.attrib['NumberOfCells']), arrays


def verify(directory, ranks):
    entry = directory / ('mixed & quoted "result".' + ('pvtu' if ranks > 1 else 'vtu'))
    if ranks > 1:
        root = ET.parse(entry)
        paths = [directory / p.attrib['Source'] for p in root.findall('./PUnstructuredGrid/Piece')]
        assert len(paths) == ranks
    else:
        paths = [entry]
    types = []
    for rank, path in enumerate(paths):
        points, cells, a = decode(path)
        assert points == (8 if rank < 2 else 0)
        assert len(a['coordinates']) == 3 * points
        assert len(a['velocity & sample']) == 3 * points
        assert len(a['pressure "P1"']) == points
        assert len(a['entity endpoints']) == 2 * points
        assert len(a['types']) == len(a['offsets']) == len(a['mesh_element_id']) == cells
        assert not cells or a['offsets'][-1] == len(a['connectivity'])
        assert all(0 <= node < points for node in a['connectivity'])
        if points:
            assert a['sample_id'][0] == 9007199254740993 + 8 * rank
            assert a['entity endpoints'][:2] == [9007199254740993, 9007199254741993]
            assert a['velocity & sample'][:3] == [11 + rank] * 3
            assert a['pressure "P1"'][0] == 8.5
        types.extend(a['types'])
    assert sorted(types) == [12, 13]
    print('Decoded exact integer IDs, mixed connectivity, schemas and physical values from all published pieces')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--executable', required=True)
    parser.add_argument('--mpiexec', required=True)
    parser.add_argument('--ranks', type=int, required=True)
    parser.add_argument('--format', choices=['ascii', 'binary'], required=True)
    parser.add_argument('--work', type=pathlib.Path, required=True)
    args = parser.parse_args()
    subprocess.run([args.mpiexec, '-n', str(args.ranks), args.executable,
                    str(args.work), args.format], check=True, timeout=25)
    verify(args.work, args.ranks)
