"""Tet4 face orientation and vertex links, including unstamped MPI partitions."""

from collections import Counter
from itertools import combinations


def check_fluid_tet_topology(a, run, case_file):
    xyz = {1: (0, 0, 0), 2: (1, 0, 0), 3: (0, 1, 0), 4: (0, 0, 1),
           5: (-1, 0, 0), 6: (0, -1, 0), 7: (0, 0, -1), 8: (0, 0, .5)}
    wall = dict(tag=1, type='velocity', value=[0, 0, 0])
    fluid = dict(mode='stokes', pressure_normalization='mean', boundaries=[wall])
    contact = 'Disjoint volume domains must not share vertices'
    overlap = 'Overlapping or inconsistently oriented Tet4 cells'
    # Every cell has positive Jacobian. In the overlap case the second cell
    # is inside the first, on the same side of their common triangle.
    for name, other, error in [('point', (1, 6, 5, 7), contact),
                               ('edge', (1, 2, 6, 7), contact),
                               ('overlap', (1, 2, 3, 8), overlap),
                               ('opposite', (3, 2, 1, 7), None)]:
        cells = [(1, 2, 3, 4), other]
        incident = Counter(f for c in cells for f in combinations(sorted(c), 3))
        elements = [(2, 1, f) for f, count in incident.items() if count == 1]
        elements.extend((4, 10, c) for c in cells)
        nodes = sorted(set().union(*cells))
        mesh = a.work / f'tet_{name}.msh'
        mesh.write_text('\n'.join([
            '$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes', str(len(nodes)),
            *(' '.join(map(str, (i, *xyz[i]))) for i in nodes),
            '$EndNodes', '$Elements', str(len(elements)),
            *(' '.join(map(str, (i, kind, 2, tag, tag, *conn)))
              for i, (kind, tag, conn) in enumerate(elements, 1)), '$EndElements', '']))
        base = dict(mesh=str(mesh.resolve()), output='tet_topology.vtu')
        case = case_file(f'tet_{name}', dict(base, fluid=fluid))
        run([a.executable, '-case', case, '-inspect'], error)
        parts = a.work / f'tet_parts_{name}'
        if name == 'point':
            channel = case_file('tet_channel', dict(base, fluid=dict(mode='stokes')))
            for path in (case, channel):
                run([a.executable, '-case', path, '-prepare', parts, '-parts', 2], error)
        if name == 'edge':
            continue
        # Poisson retains its original import rules. A nonconforming mesh
        # gets no validation stamp and exercises the old partition path.
        poisson = dict(diffusivity=1, exact_solution='affine', dirichlet_tags=[1])
        source = case_file(f'prepare_{name}', dict(base, poisson=poisson))
        run([a.executable, '-case', source, '-prepare', parts, '-parts', 2])
        run([a.mpiexec, '-n', 2, a.executable, '-case', case, '-partition', parts, '-inspect'], error)
