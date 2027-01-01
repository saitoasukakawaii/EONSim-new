"""Material Tet4 cross sections for offline 1D restriction (SI)."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

from .periodic import check


def lines(tree, spec):
    grid = []
    for i, (g, v) in enumerate(zip(tree, spec["network"], strict=True)):
        n = v["M"]
        p = np.array(g["xyz"])
        check(g["label"] == v["label"] and len(p) == n+1 and
              abs(v["L"]-g["length"]) < 1e-9 and
              np.allclose(v["xLists"], np.linspace(0, v["L"], n+1)), "Grid mismatch")
        t = gaussian_filter1d(np.diff(p, axis=0), 1.6, axis=0)
        t /= np.linalg.norm(t, axis=1)[:, None]
        r = np.array(g["radius"])
        grid.append(np.column_stack([np.full(n, i), (np.arange(n)+.5)*v["L"]/n,
                                     .5*(p[1:]+p[:-1]), t, .5*(r[1:]+r[:-1])]))
    return np.vstack(grid)


def section(x, cells, wall, point, normal, radius):
    """Cut reference tetrahedra. Keep only the nearest closed lumen component."""
    dist = (x[cells]-point)@normal
    cells = cells[(dist.min(1) <= 0) & (dist.max(1) > 0)]
    if len(cells) == 0:
        return
    i, j = np.triu_indices(4, 1)
    a, b = cells[:, i], cells[:, j]
    h = (x[cells]-point)@normal > 0
    crossed = h[:, i] != h[:, j]
    a, b = a[crossed], b[crossed]
    ids, inv = np.unique(np.minimum(a, b).astype(np.int64)*len(x)+np.maximum(a, b).astype(np.int64),
                         return_inverse=True)
    a, b = ids//len(x), ids % len(x)
    scale = ((point-x[a])@normal)/((x[b]-x[a])@normal)
    y = x[a]+scale[:, None]*(x[b]-x[a])
    axis = np.cross(normal, np.eye(3)[np.argmin(abs(normal))])
    axis /= np.linalg.norm(axis)
    xy = (y-point)@np.stack([axis, np.cross(normal, axis)], axis=1)
    count = crossed.sum(1)
    first = np.cumsum(count)-count
    tris = []
    for size in (3, 4):
        corners = inv[first[count == size, None]+np.arange(size)]
        if not len(corners):
            continue
        d = xy[corners]-xy[corners].mean(1, keepdims=True)
        corners = np.take_along_axis(corners, np.argsort(np.arctan2(d[..., 1], d[..., 0])), 1)
        for k in range(1, size-1):
            tris.append(corners[:, [0, k, k+1]])
    tri = np.vstack(tris)
    edges = np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    graph = coo_matrix((np.ones(len(edges)), edges.T), shape=(len(a), len(a)))
    _, comp = connected_components(graph, directed=False)
    keep = comp == comp[np.argmin(np.linalg.norm(xy, axis=1))]
    tri = tri[keep[tri[:, 0]]]
    edges = edges[keep[edges[:, 0]]]
    _, idx, hits = np.unique(np.sort(edges, axis=1), axis=0, return_index=True,
                             return_counts=True)
    rim = edges[idx[hits == 1]]
    if len(rim) < 8 or not (wall[a[rim]] & wall[b[rim]]).all():
        return
    if len(np.unique(rim)) != len(rim):
        return
    rg = coo_matrix((np.ones(len(rim)), rim.T), shape=graph.shape).tocsr()
    rid = np.unique(rim)
    if connected_components(rg[rid][:, rid], directed=False)[0] != 1:
        return
    rr = np.linalg.norm(xy[rid], axis=1)
    if rr.max() > 1.95*radius or rr.min() < .28*radius:
        return
    return a, b, scale[:, None], tri, rim


def measure(cut, normal, x, state):
    a, b, blend, tri, rim = cut
    row = state[a]+blend*(state[b]-state[a])
    y = x[a]+blend*(x[b]-x[a])+row[:, 4:7]
    u = y[tri[:, 1]]-y[tri[:, 0]]
    v = y[tri[:, 2]]-y[tri[:, 0]]
    area = np.cross(u, v)*.5
    proj = area@normal
    check(proj.min() >= -1e-17 and proj.sum() > 0, "Folded section")
    mid = row[tri, :4].mean(1)
    da = y[rim[:, 1]]-y[rim[:, 0]]
    # Ring vertices are on the conforming fluid-solid interface (no slip).
    rate = np.sum(np.cross(row[rim, :3].mean(1), da)@normal)
    return np.array([proj.sum(), np.sum(area*mid[:, :3]), proj@mid[:, 3]/proj.sum(), rate])


def sections(x, cells, wall, grid, states):
    mask = np.zeros(len(x), bool)
    mask[wall] = True
    cells = cells.astype(np.int64)
    tree = cKDTree(x[cells].mean(1))
    ids, values = [], []
    for i, line in enumerate(grid):
        point, normal, radius = line[2:5], line[5:8], line[8]
        # End caps and junctions must not cut another branch or truncate the wall.
        if i == 0 or i == len(grid)-1 or grid[i-1, 0] != line[0] or grid[i+1, 0] != line[0]:
            continue
        subset = tree.query_ball_point(point, 2.2*radius+.004)
        cut = section(x, cells[subset], mask, point, normal, radius)
        if cut is None:
            continue
        result = np.array([measure(cut, normal, x, s) for s in states])
        if .5 < result[0, 0]/(np.pi*radius**2) < 1.65:
            ids.append(i)
            values.append(result)
    indices = np.asarray(ids)
    print("Accepted sections", len(ids), "of", len(grid),
          np.bincount(grid[indices, 0].astype(int), minlength=int(grid[-1, 0])+1), flush=True)
    check(len(ids) > 0, "No valid sections")
    return indices, np.stack(values, axis=1)
