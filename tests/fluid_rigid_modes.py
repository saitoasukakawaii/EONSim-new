"""Velocity uniqueness and restart identity in two translated Hex8 domains."""
import json


def check_fluid_rigid_modes(a, run, case_file):
    mesh = a.work / 'rigid_modes.msh'
    # The first box is clamped. The second has separate z-min and y-min tags.
    # The large common translation must not change the rank of the six modes.
    offset = 2**40
    nodes, cells = [], []
    for box in (0, 1):
        for x, y, z in ((0,0,0), (1,0,0), (1,1,0), (0,1,0), (0,0,1), (1,0,1), (1,1,1), (0,1,1)):
            nodes.append(f'{len(nodes)+1} {offset+2*box+x} {offset+y} {offset+z}')
        for t, face in enumerate(((1,4,3,2), (1,2,6,5), (5,6,7,8), (2,3,7,6), (3,4,8,7), (4,1,5,8))):
            tag = min(2+t, 4) if box else 1
            cells.append(f'3 2 {tag} {tag} ' + ' '.join(str(i+8*box) for i in face))
        cells.append('5 2 10 10 ' + ' '.join(str(i+8*box) for i in range(1, 9)))
    mesh.write_text('\n'.join(['$MeshFormat', '2.2 0 8', '$EndMeshFormat', '$Nodes', str(len(nodes)), *nodes,
                               '$EndNodes', '$Elements', str(len(cells)),
                               *(f'{i} {c}' for i, c in enumerate(cells, 1)), '$EndElements', '']))

    def case(name, mode, boundaries):
        wall = dict(tag=1, type='velocity', value=[0, 0, 0])
        return case_file(name, dict(mesh=str(mesh.resolve()), output='rigid_modes.vtu',
                                    fluid=dict(mode=mode, pressure_normalization='mean', boundaries=[wall, *boundaries])))

    free = [dict(tag=t, type='pressure', value=1) for t in (2, 3, 4)]
    # All translations are fixed but (0, -z, y) in local coordinates is still free.
    partial = [dict(tag=t, type='velocity', components=c, value=[0, 0, 0])
               for t, c in ((2, [0, 1]), (3, [0, 2]), (4, [0]))]
    natural = case('free_stokes', 'stokes', free)
    rotation = case('free_rotation', 'steady', partial)
    anchored = case('fixed_rotation', 'stokes', [dict(partial[0], components=[0, 1, 2]), *partial[1:]])
    inertial = case('free_transient', 'transient', free)
    parts = a.work / 'rigid_parts'
    run([a.executable, '-case', anchored, '-prepare', parts, '-parts', 2])
    for prefix in ([a.executable], [a.mpiexec, '-n', 2, a.executable, '-partition', parts]):
        for path, rank in ((natural, 0), (rotation, 5)):
            run(prefix + ['-case', path, '-inspect'], f'domain_min_node=9 rigid_mode_rank={rank}/6')
        for path in (anchored, inertial):
            run(prefix + ['-case', path, '-inspect'])

    # Only one partition sees the changed face IDs. The transient plan
    # must distinguish both partitions, including the non-root one.
    def signature(parts):
        log = run([a.mpiexec,'-n',2,a.executable,'-partition',parts,'-case',inertial,'-inspect'])
        plan = json.loads(next(line.split('=',1)[1] for line in log.splitlines() if line.startswith('problem_plan=')))
        values = plan['restart_signature'].split(',')
        assert len(values) == 2 and all(v.isdecimal() for v in values)
        return values
    original = signature(parts)
    changed = a.work/'renumbered.msh'
    lines = mesh.read_text().splitlines()
    for i in range(lines.index('$Elements')+2,lines.index('$EndElements')):
        row = lines[i].split()
        if row[1]=='3' and row[3]!='1':
            row[0] = str(int(row[0])+500)
            lines[i] = ' '.join(row)
    changed.write_text('\n'.join(lines)+'\n')
    alternate = a.work/'renumbered_parts'
    run([a.executable,'-case',inertial,'-mesh',changed,'-prepare',alternate,'-parts',2])
    assert sum(x!=y for x,y in zip(original,signature(alternate))) == 1
