"""Independent geometric integration of the P1 trace on an internal plane."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from .mesh import require


def integrate(x, tet, u, origin, normal, weights=False, weak=False):
    """Integrate only the connected slice nearest the supplied point."""
    normal = np.asarray(normal, float)
    normal = normal / np.linalg.norm(normal)
    d = (x - origin) @ normal
    # Treat coplanar vertices consistently on both sides of a shared face.
    d[np.abs(d) < 1.0e-14] = 1.0e-14
    positive = (d > 0)[tet].sum(axis=1)
    cells = tet[(positive > 0) & (positive < 4)]
    require(len(cells) > 0, "Section did not intersect mesh")
    edge = cells[:, np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])]
    cut = (d[edge[:, :, 0]] * d[edge[:, :, 1]]) < 0
    count = cut.sum(1)
    pairs = np.sort(edge[cut], axis=1)
    endpoints, ids = np.unique(pairs, axis=0, return_inverse=True)
    ids = ids.ravel()
    a, b = endpoints.T
    t = d[a] / (d[a] - d[b])
    coord = (1 - t[:, None]) * x[a] + t[:, None] * x[b]
    speed = ((1 - t[:, None]) * u[a] + t[:, None] * u[b]) @ normal
    first = np.cumsum(count) - count
    adj = coo_matrix(
        (np.ones(len(ids)), (np.repeat(ids[first], count), ids)), shape=(len(coord), len(coord))
    )
    _, cc = connected_components(adj, directed=False)
    closest = np.linalg.norm(coord - origin, axis=1).argmin()
    use = cc[ids[first]] == cc[closest]
    if weak:
        # Integrate u.grad(H_h), with H_h a nodal step across just this
        # connected cut. Moving this sheet within a branch changes the
        # row only by weak divergence tests and zero wall fluxes.
        sheet = cells[use]
        dx = x[sheet[:, 1:]] - x[sheet[:, :1]]
        phase = (d[sheet] > 0).astype(float)
        dh = phase[:, 1:] - phase[:, :1]
        grad = np.linalg.solve(dx, dh[:, :, None])[:, :, 0]
        row = np.zeros_like(x)
        coeff = np.abs(np.linalg.det(dx))[:, None] * grad / 24.0
        np.add.at(row, sheet.ravel(), np.repeat(coeff, 4, axis=0))
        return row
    e = np.cross(normal, np.eye(3)[np.argmin(abs(normal))])
    e /= np.linalg.norm(e)
    axes = np.stack((e, np.cross(normal, e)), axis=1)
    area = flow = 0.0
    trace = np.zeros(len(coord))
    for width in (3, 4):
        corners = ids[first[use & (count == width), None] + np.arange(width)]
        if len(corners) == 0:
            continue
        uv = (coord[corners] - origin) @ axes
        rel = uv - uv.mean(axis=1, keepdims=True)
        sort = np.argsort(np.arctan2(rel[:, :, 1], rel[:, :, 0]), axis=1)
        corners = np.take_along_axis(corners, sort, axis=1)
        uv = np.take_along_axis(uv, sort[:, :, None], axis=1)
        for j in range(1, width - 1):
            v, w = uv[:, j] - uv[:, 0], uv[:, j + 1] - uv[:, 0]
            part = 0.5 * np.abs(v[:, 0] * w[:, 1] - v[:, 1] * w[:, 0])
            area += part.sum()
            flow += part @ speed[corners[:, [0, j, j + 1]]].mean(axis=1)
            for k in [0, j, j + 1]:
                np.add.at(trace, corners[:, k], part / 3)
    require(area > 0, "Empty section")
    if weights:
        w = np.bincount(a, trace * (1 - t), minlength=len(x)) + np.bincount(
            b, trace * t, minlength=len(x)
        )
        return w[:, None] * normal
    return {
        "area_mm2": float(area * 1.0e6),
        "flow_ml_s": float(flow * 1.0e6),
        "origin_mm": (np.asarray(origin) * 1.0e3).tolist(),
        "normal": normal.tolist(),
    }


def sections(spec, raw, mesh, u, targets=None):
    values = {}
    constraints = []
    for item in spec.get("sections", []):
        if "vessel" in item:
            rows = raw[item["vessel"]]
            mid = rows[item.get("sample", len(rows) // 2)]
            origin, normal = mid[4:7], mid[7:10]
        else:
            origin, normal = np.array(item["origin_mm"]) * 1.0e-3, item["normal"]
        if targets is not None:
            if "balance" not in item:
                continue
            goal = 0.0
            for key, factor in item["balance"].items():
                if key in targets:
                    q = targets[key]["target_outward_ml_s"] * 1.0e-6
                else:
                    q = raw[key][len(raw[key]) // 2, 2]
                goal += factor * q
            constraints.append((integrate(mesh.x, mesh.tet, u, origin, normal, True), goal))
            if item.get("loop", False):
                constraints.append((integrate(mesh.x, mesh.tet, u, origin, normal, weak=True), goal))
            values[item["name"]] = float(goal * 1.0e6)
        else:
            values[item["name"]] = integrate(mesh.x, mesh.tet, u, origin, normal)
            if item.get("weak_check", False) or item.get("loop", False):
                w = integrate(mesh.x, mesh.tet, u, origin, normal, weak=True)
                values[item["name"]]["weak_flow_ml_s"] = float(np.sum(w * u) * 1.0e6)
    return values if targets is None else (values, constraints)
