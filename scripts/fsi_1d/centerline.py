"""Extract a rooted vessel tree from a conforming, single-lumen Tet4 mesh (SI)."""
from itertools import combinations

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree


def arclength(points):
    return np.r_[0., np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]


def sample(points, n):
    s = arclength(points)
    return np.column_stack([np.interp(np.linspace(0., s[-1], n), s, p) for p in points.T])


def unit(x):
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1.e-18)


def section(x, faces, origin, normal):
    """Area and centroid of the local closed cut; ignore disconnected branches."""
    tri = x[faces]
    z = np.einsum('ijk,k->ij', tri-origin, normal)
    hit = (z.min(1) < 0) & (z.max(1) >= 0)
    t = faces[hit]
    if not len(t):
        return None
    # Connect intersected edges by global IDs, then trace the closest contour.
    links = {}
    for f, sign in zip(t.tolist(), (z[hit] < 0).tolist()):
        i = 0 if sign[1] == sign[2] else (1 if sign[0] == sign[2] else 2)
        p, q = (tuple(sorted((f[i], f[(i+k) % 3]))) for k in (1, 2))
        links.setdefault(p, []).append(q)
        links.setdefault(q, []).append(p)
    edge = np.array(list(links))
    u, v = x[edge].transpose(1, 0, 2)
    p0 = (u-origin) @ normal
    p1 = (v-origin) @ normal
    points = u+(v-u)*(p0/(p0-p1))[:, None]
    lookup = dict(zip(links, points))
    initial = tuple(edge[np.argmin(np.linalg.norm(points-origin, axis=1))])
    cur, prev = initial, None
    loop = []
    while True:
        loop.append(lookup[cur])
        if len(links[cur]) != 2 or len(loop) > len(links):
            return None
        left, right = links[cur]
        cur, prev = (right if left == prev else left), cur
        if cur == initial:
            break
    p = np.array(loop)-origin
    q = np.roll(p, 1, axis=0)
    weights = np.cross(p, q) @ normal
    if abs(weights.sum()) < 1.e-12:
        return None
    center = origin+np.average(p+q, weights=weights, axis=0)/3.
    return center, np.sqrt(abs(weights.sum())/(2*np.pi))


def extract(x, tet, faces, wall, inlet, outlets, spacing=.002):
    """Start with wall-distance weighted edge paths, recenter using planar cuts."""
    surface = faces[wall]
    tree = cKDTree(x[np.unique(surface)])
    clear = tree.query(x)[0]
    centers, radii, ends = {}, {}, {}
    for k in [inlet]+list(outlets):
        f = faces[k]
        a, b, c = x[f].transpose(1, 0, 2)
        w = np.linalg.norm(np.cross(b-a, c-a), axis=1)*.5
        centers[k] = np.average((a+b+c)/3., axis=0, weights=w)
        radii[k] = np.sqrt(w.sum()/np.pi)
        ids = np.unique(f)
        ends[k] = ids[np.argmin(np.linalg.norm(x[ids]-centers[k], axis=1))]
    n = len(x)
    keys = np.unique(np.concatenate([np.minimum(tet[:, i], tet[:, j]).astype(np.int64)*n+
                                    np.maximum(tet[:, i], tet[:, j])
                                    for i, j in combinations(range(4), 2)]))
    a, b = keys//n, keys % n
    cost = np.linalg.norm(x[a]-x[b], axis=1)/(.00025+.5*(clear[a]+clear[b]))**1.8
    graph = coo_matrix((cost, (a, b)), shape=(n,n)).tocsr()
    _, parent = dijkstra(graph, directed=False, indices=ends[inlet], return_predecessors=True)
    links = {}
    for tag in outlets:
        i = ends[tag]
        while i != ends[inlet]:
            j = parent[i]
            if j < 0:
                raise ValueError("Unreachable outlet")
            links.setdefault(j, set()).add(i)
            i = j
    nodes = [ends[inlet]] + [i for i in links if len(links[i]) > 1]
    if any(i in links for i in (ends[tag] for tag in outlets)):
        raise ValueError("A path passes through a terminal")
    cap = {v: k for k, v in ends.items()}
    nodes += [ends[tag] for tag in outlets]
    near = cKDTree(x[surface].mean(1))
    segments = []
    for i in nodes:
        for j in sorted(links.get(i, [])):
            ids = [i,j]
            while j not in nodes:
                j = next(iter(links[j]))
                ids.append(j)
            raw = x[ids].copy()
            if i in cap:
                raw[0] = centers[cap[i]]
            if j in cap:
                raw[-1] = centers[cap[j]]
            length = arclength(raw)[-1]
            if length < .0005:
                raise ValueError("Unresolved bifurcation")
            p = sample(raw, max(5, int(length/.001)+1))
            p[1:-1] = gaussian_filter1d(p, 2, axis=0, mode="nearest")[1:-1]
            for iteration in range(2):
                tangent = unit(np.gradient(p, axis=0))
                r = tree.query(p)[0]
                best = p.copy()
                valid = np.zeros(len(r), bool)
                for k in range(1, len(p)-1):
                    region = near.query_ball_point(p[k], max(.012, 3.5*r[k]))
                    if not region:
                        continue
                    cut = section(x, surface[region], p[k], tangent[k])
                    if cut is None:
                        continue
                    center, radius = cut
                    if radius > 1.75*r[k] or np.linalg.norm(center-p[k]) > .8*r[k]:
                        continue
                    valid[k] = True
                    r[k] = radius
                    best[k] = center
                if not iteration:
                    p[1:-1] = gaussian_filter1d(best, 1.6, axis=0, mode="nearest")[1:-1]
                    p = sample(p, max(5, int(arclength(p)[-1]/.001)+1))
            for k,node in [(0,i),(-1,j)]:
                if node in cap:
                    r[k] = radii[cap[node]]
                    valid[k] = True
                else:
                    # Omit enlarged ostial sections close to the junction.
                    side = slice(0,min(7,len(r)//3)) if k == 0 else slice(-min(7,len(r)//3),None)
                    valid[side] = False
            if np.sum(valid) >= 2:
                r = np.interp(np.arange(len(r)), np.flatnonzero(valid), r[valid])
            r = gaussian_filter1d(r, 1.5, mode="nearest")
            for k,node in [(0,i),(-1,j)]:
                if node in cap:
                    r[k] = radii[cap[node]]
            s = arclength(p)
            m = max(3, round(s[-1]/spacing))
            z = np.linspace(0,s[-1],int(m)+1)
            if not (np.min(r) > .0005 and np.all(np.diff(s) > 0)):
                raise ValueError("Invalid centerline radius or station")
            segments.append(dict(sn=nodes.index(i)+1,tn=nodes.index(j)+1,
                                 tag=cap.get(j),inlet=bool(i==ends[inlet]),length=float(s[-1]),
                                 xyz=sample(p,len(z)).tolist(),radius=np.interp(z,s,r).tolist(),
                                 valid_sections=int(valid.sum())))
    return segments
