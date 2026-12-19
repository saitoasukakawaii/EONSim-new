import json
from pathlib import Path
import struct
import numpy as np

runs = [Path('runs/freeze-796'), Path('runs/freeze-schema2')]
report = {}
for name in ('operators.petsc', 'rhs-stream.petsc', 'direct-stream.petsc'):
    streams = [np.memmap(run/name, dtype='u1', mode='r') for run in runs]
    offset = 0
    records = []
    for ordinal in range(1, 4):
        matrix = name == 'operators.petsc'
        header_size = 16 if matrix else 8
        a, b = [stream[offset:offset+header_size].tobytes() for stream in streams]
        assert a == b
        header = struct.unpack('>4i' if matrix else '>2i', a)
        offset += header_size
        if matrix:
            _, rows, _, nnz = header
            size = 4*(rows+nnz)
            assert np.array_equal(streams[0][offset:offset+size], streams[1][offset:offset+size])
            offset += size
        else:
            nnz = header[1]
        size = 8*nnz
        a, b = [stream[offset:offset+size].view('>f8') for stream in streams]
        diff = a-b
        norm = np.linalg.norm(a)
        records.append(dict(ordinal=ordinal, relative_l2=float(np.linalg.norm(diff)/norm),
                            max_abs=float(np.max(np.abs(diff)))))
        offset += size
    assert all(offset == len(stream) for stream in streams)
    report[name] = records
for run in runs:
    lines = (run/'solver.stdout').read_text().splitlines()
    report[str(run)] = [line for line in lines if line.startswith(('linear_residual ', 'fsi_step='))]
Path('artifacts/compact/capture-vs-807.json').write_text(json.dumps(report, indent=2)+'\n')
