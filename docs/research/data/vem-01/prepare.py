"""Convert node and elem from six VEMhub meshes. Never executes MATLAB code."""
from collections import Counter
import json
from pathlib import Path
from hashlib import sha256
from io import BytesIO
from zipfile import ZipFile
import argparse
import numpy as np
from scipy.io import loadmat

FILES = {
    "poisson": "VEM_Poisson/meshdata32.mat",
    "cook": "VEM_mechanics2D/cook.mat",
    "nonconvex": "VEM-spcae-time-dynamic/nonconvex.mat",
}


def edges(c):
    return zip(c, c[1:] + c[:1])


def build(name, relpath, source, folder):
    data = loadmat(source / relpath, variable_names=["node", "elem"])
    p = data["node"].tolist()
    cells = [[int(i)-1 for i in r.ravel()] for r in data["elem"].ravel()]
    assert {i for c in cells for i in c} == set(range(len(p)))
    incidence = Counter(tuple(sorted(e)) for c in cells for e in edges(c))
    assert set(incidence.values()) == {1, 2}
    left = [i for i, (x, y) in enumerate(p) if x < .001]
    case = dict(points=p, cells=cells)
    if name == "poisson":
        right = [i for i, (x, y) in enumerate(p) if x > .999]
        case.update(model="poisson", conductivity=1,
                    dirichlet=[[i, 0, 0] for i in left] + [[i, 0, 1] for i in right])
    else:
        case.update(model="plane_stress", young=200000, poisson=.3)
        if name == "cook":
            case["dirichlet"] = [[i, d, 0] for i in left for d in (0, 1)]
            length, load = 48, [0, 100]
        else:
            # Independent static patch on the original concave-cell beam mesh.
            pin = min(left, key=lambda i: p[i][1])
            case["dirichlet"] = [[i, 0, 0] for i in left] + [[pin, 1, 0]]
            length, load = 5, [100, 0]
        case["traction"] = [[i, j, *load] for (i, j), count in incidence.items()
                            if count == 1 and min(p[i][0], p[j][0]) > length-.001]
        assert len(case["traction"]) == (7 if name == "cook" else 5)

    def turn(a, b, c):
        return (b[0]-a[0])*(c[1]-b[1]) - (b[1]-a[1])*(c[0]-b[0])
    concave = sum(any(turn(p[c[k-2]], p[c[k-1]], p[c[k]]) < -1e-12 for k in range(len(c)))
                  for c in cells)
    path = folder / f"hub-{name}.yaml"
    path.write_text(json.dumps(case, allow_nan=False) + "\n")
    assert json.loads(path.read_text()) == case
    print(path, "nodes", len(p), "cells", len(cells), "sides", dict(Counter(map(len, cells))),
          "concave", concave, "constrained", len(case["dirichlet"]), "loaded", len(case.get("traction", [])))


def prepare_rings(archive, folder):
    if sha256(archive.read_bytes()).hexdigest() != "b8e5b89a555927df73f2b06f18702402f820480a701b08a8f0d0d3660f572018":
        raise ValueError('Unexpected thermal archive')
    with ZipFile(archive) as z:
        for k in range(1,4):
            data = loadmat(BytesIO(z.read(f'VEM thermoelastic/mesh{k}.mat')), variable_names=['node','elem'])
            x = data['node']
            cells = [[int(j)-1 for j in c.ravel()] for c in data['elem'].ravel()]
            assert {i for c in cells for i in c} == set(range(len(x)))
            sides = Counter(tuple(sorted((i,j))) for c in cells for i,j in zip(c,c[1:]+c[:1]))
            assert set(sides.values()) == {1,2}
            rim = {i for edge,n in sides.items() if n==1 for i in edge}
            r = np.linalg.norm(x,axis=1)
            outer = np.flatnonzero(r>59.9).tolist()
            inner = np.flatnonzero(r<20.01).tolist()
            sx = np.flatnonzero(x[:,0]<.01).tolist()
            sy = np.flatnonzero(x[:,1]<.01).tolist()
            assert rim == set(outer+inner+sx+sy)
            # main.m:44 passes the first and second node lists only. boundaryConditionT.m:9-10
            # imposes 500 on the outer rim and 0 on the inner rim.
            temp_bc = [[i,0,500] for i in outer]+[[i,0,0] for i in inner]
            disp_bc = [[i,0,0] for i in sx]+[[i,1,0] for i in sy]
            p = dict(model="plane_stress",points=x.tolist(),cells=cells,young=460000,poisson=0.3,
                     dirichlet=disp_bc,thermal=dict(conductivity=20,expansion=7.4e-6,reference=0,dirichlet=temp_bc))
            dest = folder/f"hub-thermal{k}.yaml"
            dest.write_text(json.dumps(p,allow_nan=False)+"\n")
            assert json.loads(dest.read_text()) == p
            print(dest, len(x),len(cells), 'T conditions',len(outer),len(inner), 'u conditions',len(sx),len(sy),
                  'max coordinate on symmetry lines',max(max(x[sx,0]),max(x[sy,1])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="parent of the three upstream Git checkouts")
    parser.add_argument("archive", type=Path, help="VEM-thermoelastic.zip")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for key, value in FILES.items():
        build(key, value, args.source, args.output)
    prepare_rings(args.archive, args.output)
