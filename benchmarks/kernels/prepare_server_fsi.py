"""Stage the original two-domain FSI benchmark inputs outside the source tree.

  python3 benchmarks/kernels/prepare_server_fsi.py --case 34 --source /data/34 --out build/34
  python3 benchmarks/kernels/prepare_server_fsi.py --case 257 --source /data/257W.tar \
      --config /data/257/metric.json --out build/257 --steps 32

Use a prepared directory containing fluid.msh, solid.msh and start34.dat,
or a directory/tar with fluid/ and solid/ svFSI volume and surface files.
The latter path requires NumPy and, for 34W, result_42000.vtu. --rebuild
forces it if both sets of files exist. Supply the original metric.json to
preserve all waveform samples, constitutive laws and outlet conditions.
No patient meshes, partition files or solution data are distributed here.
"""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tarfile
import tempfile


# SHA-256 from each case's provenance in the fourth server experiment.
FILES = ('metric.json', 'fluid.msh', 'solid.msh', 'start34.dat')
HASHES = {
    '34': (
        '139033555bd11750006b8cf18d00cb717c03ebe3eb596046ea5ae3545e134a22',
        '335e233e574bd8037f0370c036c1b6d6e15c563e69b004279179e0975f8594cb',
        '549853f9efa2222f36c8dfa3d6c40365de7980d108cc394ddb8a36aefb45e959',
        'ef474297e3fa14299739478d0b1ab64531d2744d02849e7219c6d7b2b7665cfd',
    ),
    '257': (
        '7a13c78fe073d3353e3d93655620fbb0d276debfc143b39c67a32fbe5f97fd91',
        '6b5c50e9f4bf87a6b1db95d11cc4301744c9c9c485c564973fb2b928bddab094',
        'addf477947daed86f2f3e37e8ebfaeee743dbe2d1d8588b91aea41d52bbf6a73',
        '12fb3ae2bad5bf34a7a1404fe308f1ce65d420e562bfe6b6072e1d87c158d51f',
    ),
}
SIZES = {'34': (185445, 150983, 299930), '257': (1421406, 1154572, 2371026)}
FLUID = {1: 'inlet', 2: 'outlet1', 3: 'outlet2', 4: 'outlet3', 5: 'outlet4', 6: 'fluid_interface'}
SOLID = {7: 'solid_interface', 8: 'outwall', **{10 + i: f'wall{i}' for i in range(1, 6)}}


def digest(path):
    sha = hashlib.sha256()
    with path.open('rb') as f:
        for data in iter(lambda: f.read(1024 * 1024), b''):
            sha.update(data)
    return sha.hexdigest()


def check_hash(path, case):
    value = digest(path)
    if value != HASHES[case][FILES.index(path.name)]:
        raise ValueError(f'{case}W: {path.name} differs from the server input (sha256={value})')
    return value


def topology(path, tags):
    """Read the surface-first Gmsh 2.2 files after verifying their exact digest."""
    boundary = {tag: set() for tag in tags}
    with path.open('rb') as f:
        for _ in range(4):
            next(f)
        nodes = int(next(f))
        for _ in range(nodes + 2):
            next(f)
        elements = int(next(f))
        for faces, line in enumerate(f):
            row = line.split()
            if row[1] == b'4':
                return nodes, elements - faces, boundary
            boundary[int(row[3])].update(map(int, row[5:]))
    raise ValueError(f'{path}: missing Tet4 elements')


def validate(out, case):
    hashes = {name: check_hash(out / name, case) for name in FILES}
    nf, tf, fluid = topology(out / 'fluid.msh', FLUID)
    ns, ts, solid = topology(out / 'solid.msh', SOLID)
    # The conforming trace ties both velocity and ALE to structure. Exclude
    # the inlet, end caps and fixed rings once each and add four RCR ports.
    velocity = nf - len(fluid[6] | fluid[1])
    ale = nf - len(set.union(*fluid.values()))
    structure = ns - len(set.union(*(solid[k] for k in range(11, 16))))
    dofs = nf + 3 * (velocity + ale + structure) + 4
    with (out / 'start34.dat').open('rb') as f:
        rows = sum(1 for _ in f)
    if rows != nf or (tf, ts, dofs) != SIZES[case]:
        raise ValueError(f'{case}W: inconsistent mesh or field size {tf=} {ts=} {dofs=} {nf=} {rows=}')
    return dict(case=case, fluid_nodes=nf, solid_nodes=ns, fluid_cells=tf,
                solid_cells=ts, cells=tf + ts, dofs=dofs, original_sha256=hashes)


def rebuild(source, out, case):
    import numpy as np

    # Share the repository's strict single-piece VTK XML reader (raw, zlib).
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'docs/research/data/fsi-benchmark-01'))
    from audit_official_mesh import mesh_arrays, read_vtk

    # Match the platform on which each original input was written.
    newline = '\r\n' if case == '34' else '\n'

    def mesh(domain, region, tags):
        root = source / domain
        points, cells, _ = mesh_arrays(root / 'mesh-complete.mesh.vtu', False)
        x = points.astype(float) * 0.1
        det = np.linalg.det(x[cells[:, 1:]] - x[cells[:, :1]])
        if np.any(det == 0):
            raise ValueError(f'{domain}: degenerate tetrahedron')
        cells[det < 0] = cells[det < 0][:, [1, 0, 2, 3]]
        faces = {}
        for tag, name in tags.items():
            y, triangles, arrays = mesh_arrays(root / 'mesh-surfaces' / f'{name}.vtp', True)
            ids = arrays['PointData', 'GlobalNodeID'] - 1
            if (ids.shape != (len(y),) or ids.min() < 0 or ids.max() >= len(x)
                    or np.max(np.abs(y - points[ids])) >= 1e-5):
                raise ValueError(f'{name}: invalid GlobalNodeID mapping')
            faces[tag] = ids, ids[triangles]
        count = len(cells) + sum(len(triangles) for _, triangles in faces.values())
        with (out / f'{domain}.msh').open('w', encoding='ascii', newline=newline) as f:
            f.write(f'$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n{len(x)}\n')
            np.savetxt(f, np.column_stack((np.arange(1, len(x) + 1), x)), fmt='%d %.17g %.17g %.17g')
            f.write(f'$EndNodes\n$Elements\n{count}\n')
            first = 1
            for tag, (_, tri) in faces.items():
                indices = np.arange(first, first + len(tri))
                np.savetxt(f, np.column_stack((indices, tri + 1)), fmt=f'%d 2 2 {tag} {tag} %d %d %d')
                first += len(tri)
            np.savetxt(f, np.column_stack((np.arange(first, count + 1), cells + 1)),
                       fmt=f'%d 4 2 {region} {region} %d %d %d %d')
            f.write('$EndElements\n')
        return x, faces

    x, fluid = mesh('fluid', 10, FLUID)
    y, solid = mesh('solid', 20, SOLID)
    if set(map(tuple, x[fluid[6][0]])) != set(map(tuple, y[solid[7][0]])):
        raise ValueError('nonconforming fluid and solid interfaces')
    if case == '34':
        _, arrays = read_vtk(source / 'result_42000.vtu', 'UnstructuredGrid')
        if np.max(np.abs(arrays['Points', 'Points'].astype(float) * 0.1 - x)) >= 1e-8:
            raise ValueError('initial field coordinates do not match fluid mesh')
        velocity, pressure = arrays['PointData', 'Velocity'], arrays['PointData', 'Pressure']
    else:
        velocity, pressure = np.zeros_like(x), np.zeros(len(x))

    # Match the original noncircular inlet. For each ray from the area
    # centroid, use the radius of the closest rim node in angular distance.
    ids, tri = fluid[1]
    a, b, c = x[tri].transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b - a, c - a) / 2, axis=1)
    center = np.average(x[tri].mean(1), axis=0, weights=area)
    rim = np.intersect1d(ids, fluid[6][0])
    r, v = x[rim] - center, x[ids] - center
    closest = (v @ (r / np.linalg.norm(r, axis=1)[:, None]).T).argmax(1)
    profile = np.zeros(len(x))
    profile[ids] = 1 - (v * v).sum(1) / (r[closest] ** 2).sum(1)
    profile[rim] = 0
    with (out / 'start34.dat').open('w', encoding='ascii', newline=newline) as f:
        np.savetxt(f, np.column_stack((x, velocity, pressure, profile)), fmt='%.17g')


def extract_mesh(source, root, case):
    """Read only the fixed input files. Skip all restart and result trees."""
    paths = ['result_42000.vtu'] if case == '34' else []
    for domain, tags in (('fluid', FLUID), ('solid', SOLID)):
        paths.append(f'{domain}/mesh-complete.mesh.vtu')
        paths.extend(f'{domain}/mesh-surfaces/{name}.vtp' for name in tags.values())
    with tarfile.open(source) as archive:
        for name in paths:
            member = archive.getmember(name)
            if not member.isfile() or member.size > 64 * 1024 * 1024:
                raise ValueError(f'invalid mesh archive member {name}')
            path = root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(member) as src, path.open('xb') as dest:
                shutil.copyfileobj(src, dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--case', choices=SIZES, required=True)
    parser.add_argument('--source', type=Path, required=True)
    parser.add_argument('--config', type=Path, help='original server metric.json (default SOURCE/metric.json)')
    parser.add_argument('--out', type=Path, required=True, help='new case directory')
    parser.add_argument('--steps', type=int, help='override only the number of time steps')
    parser.add_argument('--rebuild', action='store_true', help='reconstruct from VTK even if .msh files exist')
    args = parser.parse_args()
    if args.steps is not None and args.steps < 1:
        parser.error('--steps must be positive')
    if args.out.exists():
        parser.error('--out must be a new directory')
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as tmp:
        out = Path(tmp) / 'case'
        out.mkdir()
        config = out / 'metric.json'
        shutil.copyfile(args.config or args.source / 'metric.json', config)
        check_hash(config, args.case)
        if not args.rebuild and (args.source / 'fluid.msh').is_file():
            for name in FILES[1:]:
                shutil.copyfile(args.source / name, out / name)
        else:
            source = args.source
            if source.is_file():
                extract_mesh(source, Path(tmp), args.case)
                source = Path(tmp)
            rebuild(source, out, args.case)
        report = validate(out, args.case)
        data = json.loads(config.read_bytes())
        data['fsi']['initial_field_file'] = 'start34.dat'
        if args.steps is not None:
            data['fsi']['steps'] = args.steps
        config.write_bytes(json.dumps(data, indent=1).encode())
        report.update(steps=data['fsi']['steps'], dt=data['fsi']['dt'], config_sha256=digest(config))
        result = json.dumps(report, indent=2)
        (out / 'inputs.json').write_text(result + '\n', encoding='utf-8')
        out.rename(args.out)
    print(result)


if __name__ == '__main__':
    main()
