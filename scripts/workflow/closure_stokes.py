"""Independent static Tet4 residual for the fixed 48-sided Poiseuille deck."""
import json
from pathlib import Path
import sys

import numpy as np


def assemble(x, cells, faces, values):
    # Coordinates and boundary data in the original deck units, mu=1.
    n = len(x)
    visc = np.zeros((n, 3))
    pressure = np.zeros_like(visc)
    load = np.zeros_like(visc)
    continuity = np.zeros(n)
    pspg = np.zeros(n)
    free = np.ones((n, 3), dtype=bool)
    caps = np.zeros(n, dtype=bool)
    for tag, face in faces:
        ids = list(face)
        if tag == 3:
            free[ids] = False
        elif tag in (1, 2):
            caps[ids] = True
            free[ids, 1:] = False
            a, b, c = x[ids]
            if not np.all(x[ids, 0] == (0 if tag == 1 else 2)):
                raise ValueError("invalid cap")
            area = np.linalg.norm(np.cross(b-a, c-a))/2
            if tag == 1:
                load[ids, 0] -= .02*area/3
        else:
            raise ValueError("unexpected face label")
    if not np.any(load) or not np.any(free) or not np.any(~caps):
        raise ValueError("incomplete tube")
    for start in range(0, len(cells), 16384):
        ids = cells[start:start+16384]
        xyz = x[ids]
        edges = xyz[:, 1:]-xyz[:, :1]
        vol = np.abs(np.linalg.det(edges))/6
        # The columns of the inverse edge matrix are P1 basis gradients.
        g = np.linalg.inv(edges).transpose(0, 2, 1)
        g = np.concatenate((-g.sum(axis=1, keepdims=True), g), axis=1)
        field = values[ids]
        deriv = field.transpose(0, 2, 1) @ g
        du, dp = deriv[:, :3], deriv[:, 3]
        strain2 = du+du.transpose(0, 2, 1)
        mean_p = field[:, :, 3].mean(axis=1)
        tau = np.cbrt(6*vol)**2/4
        np.add.at(visc, ids, vol[:, None, None]*(g @ strain2))
        np.add.at(pressure, ids, -(vol*mean_p)[:, None, None]*g)
        np.add.at(continuity, ids, (vol*np.trace(du, axis1=1, axis2=2)/4)[:, None])
        np.add.at(pspg, ids, (vol*tau)[:, None]*np.einsum("nij,nj->ni", g, dp))
    momentum = visc+pressure+load
    constraint = continuity+pspg
    norm = np.linalg.norm
    return dict(momentum=float(norm(momentum[free])),
                reversed_load=float(norm((visc+pressure-load)[free])),
                omitted_load=float(norm((visc+pressure)[free])),
                cap_momentum=float(norm(momentum[free & caps[:, None]])),
                pressure_rows=float(norm(constraint)), cap_pressure_rows=float(norm(constraint[caps])),
                continuity=float(norm(continuity)), pspg=float(norm(pspg)),
                sum_pspg=float(pspg.sum()), sum_continuity=float(continuity.sum()),
                cap_pspg=float(norm(pspg[caps])), interior_pspg=float(norm(pspg[~caps])))


def run(root):
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"research/experiments"))
    import study_rigid_tube as tube
    if json.loads((root/"case.json").read_text())["fluid"] != tube.case_config()["fluid"]:
        raise ValueError("unexpected deck")
    nodes, elements, boundary = tube.read_mesh(root/"fluid.msh")
    fields = tube.fields(root, 16)
    if set(fields) != set(nodes):
        raise ValueError("missing or extra nodes")
    index = {k:i for i,k in enumerate(nodes)}
    xyz = np.asarray(list(nodes.values()))
    cells = np.array([[index[i] for i in e] for e in elements])
    faces = [(tag, tuple(index[i] for i in tri)) for tag, tri in boundary]
    actual = np.asarray([fields[i] for i in nodes])
    analytic = np.zeros_like(actual)
    analytic[:, 0] = .0025*(1-xyz[:, 1]**2-xyz[:, 2]**2)
    analytic[:, 3] = .02-.01*xyz[:, 0]
    return {label: assemble(xyz, cells, faces, values)
            for label, values in (("nodal_analytic", analytic), ("native", actual))}


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), allow_nan=False))
