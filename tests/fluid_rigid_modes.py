"""Velocity uniqueness in two disconnected, translated Hex8 domains."""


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
