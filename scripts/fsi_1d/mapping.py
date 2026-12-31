"""Map signed 1D sections to the connected fluid, with separate shunt paths."""

import csv

import numpy as np
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

from .mesh import area_vectors, require


def table(path):
    with path.open(encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def skeleton(spec, base):
    """Build oriented stations. Curves and segment ranges use mm, all fields SI."""
    points = table(base / spec["curves"])
    samples = table(base / spec["samples"])
    stations, labels, raw = [], [], {}

    def curve(name):
        rec = [p for p in points if p["curve"] == name]
        arr = np.array(
            [[float(p[k]) for k in ("s_mm", "x_mm", "y_mm", "z_mm", "tx", "ty", "tz")] for p in rec]
        )
        require(len(arr) >= 2 and np.all(np.diff(arr[:, 0]) > 0), f"Bad curve {name}")
        arr[:, :4] *= 1.0e-3
        return arr

    def append(name, line, p, q, area):
        require(len(line) > 0 and np.all(area > 0), f"Invalid stations for {name}")
        t = line[:, 4:]
        t = t / np.linalg.norm(t, axis=1)[:, None]
        stations.append(np.column_stack((line[:, 1:4], p, q, area, t)))
        labels.extend([name] * len(line))

    for seg in table(base / spec["vessels"]):
        name = seg["vessel"]
        require(name not in raw, "Duplicate segment name")
        rows = [r for r in samples if r["vessel"] == name]
        data = np.array(
            [
                [
                    float(r[k])
                    for k in (
                        "local_s_m",
                        "P_Pa",
                        "Q_m3_s",
                        "A_m2",
                        "x_m",
                        "y_m",
                        "z_m",
                        "tx",
                        "ty",
                        "tz",
                    )
                ]
                for r in rows
            ]
        )
        require(
            len(data) > 0 and np.isfinite(data).all() and np.all(np.diff(data[:, 0]) > 0),
            f"Missing, nonfinite or unordered samples for {name}",
        )
        raw[name] = data
        s0, s1 = (float(seg[k]) * 0.001 for k in ["start_mm", "end_mm"])
        sign = np.sign(s1 - s0)
        line = curve(seg["curve"])
        s = (line[:, 0] - s0) * sign
        use = (s >= -1e-9) & (s <= abs(s1 - s0) + 1.0e-9)
        line = line[use]
        line[:, 4:] *= sign
        append(name, line, *[np.interp(s[use], data[:, 0], col) for col in data[:, 1:4].T])
    for link in spec.get("links", []):
        line = curve(link["curve"])

        def nearest(name, y):
            r = raw[name]
            return r[np.linalg.norm(r[:, 4:7] - y, axis=1).argmin(), 1]

        p0 = nearest(link["from"], line[0, 1:4])
        p1 = nearest(link["to"], line[-1, 1:4])
        q = np.mean(raw[link["flow"]][:, 2])
        append(
            link["curve"],
            line,
            np.linspace(p0, p1, len(line)),
            np.full(len(line), q),
            np.full(len(line), float(link["area_m2"])),
        )
    return np.vstack(stations), np.array(labels), raw


def map_field(mesh, graph, stations, labels, wall):
    # Seed on the mesh, then propagate only along fluid edges. A Euclidean
    # nearest-centreline lookup alone could jump through a thin solid septum.
    x = mesh.x
    free = np.setdiff1d(np.arange(len(x)), wall)
    gap, nearest = cKDTree(x[free]).query(stations[:, :3])
    require(
        np.max(gap / np.sqrt(stations[:, 5] / np.pi)) < 1.5,
        "Centreline outside lumen or inconsistent coordinates/units",
    )
    best = np.argsort(gap)
    seeds, sel = np.unique(free[nearest[best]], return_index=True)
    values = np.full(len(x), -1, dtype=int)
    values[seeds] = best[sel]
    edges = graph.copy()
    row, col = edges.nonzero()
    edges.data[:] = np.linalg.norm(x[row] - x[col], axis=1)
    dist, _, owner = dijkstra(edges, indices=seeds, min_only=True, return_predecessors=True)
    require(np.all(np.isfinite(dist)), "Fluid component without 1D seeds")
    ids = values[owner]
    require(np.all(ids >= 0), "Unassigned node")
    distance = cKDTree(x[wall]).query(x)[0]
    p, q, a = stations[ids, 3:6].T
    radius = np.sqrt(a / np.pi)
    eta = np.minimum(1.0, distance / radius)
    speed = (q / a) * 2 * eta * (2 - eta)
    field = np.column_stack((p, speed[:, None] * stations[ids, 6:]))
    # Smooth over edges of the fluid domain only, keeping the wall stationary.
    weights = np.asarray(graph.sum(axis=1))
    for _ in range(5):
        field = 0.45 * field + 0.55 * (graph @ field) / weights
        field[wall, 1:] = 0.0
    unique, code = np.unique(labels[ids], return_inverse=True)
    return field[:, 0].copy(), field[:, 1:].copy(), code.astype(np.int32), unique.tolist()


def flux(x, f, u):
    return np.einsum("ij,ij->", area_vectors(x, f), u[f].mean(axis=1))


def boundary(mesh, spec, base, p, u):
    wave = table(base / spec["boundary"])
    rcr = {r["port"]: r for r in table(base / spec["rcr"])}
    ports = spec["ports"]
    tags = [spec["inlet"], *ports.values(), spec["wall"]]
    require(
        len(set(tags)) == len(tags)
        and set(tags) == set(mesh.faces)
        and set(ports) == set(rcr)
        and len(ports) > 0,
        "Invalid outlet mapping",
    )
    times = np.array([[float(r["time_s"]), float(r["Qin_m3_s"])] for r in wave])
    require(
        len(times) >= 2
        and times[0, 0] == 0
        and times[0, 1] == times[-1, 1]
        and np.all(np.diff(times[:, 0]) > 0)
        and np.isfinite(times).all(),
        "Non-periodic inlet",
    )
    qin = times[0, 1]
    target = np.array([float(rcr[port]["Q_out_m3_s"]) for port in ports])
    # Least fractional edit for a common scaling. At mixed signs use an
    # absolute-flow weighted correction to avoid ill-conditioning near zero.
    delta = qin - target.sum()
    require(
        abs(delta) <= spec.get("max_relative_imbalance", 0.01) * np.abs(target).sum(),
        "Stationary wall incompatible with 1D phase: choose a closer flux balance",
    )
    corrected = target + delta * np.abs(target) / max(np.abs(target).sum(), 1.0e-30)
    wall = np.unique(mesh.faces[spec["wall"]])
    # Some rim vertices belong only to tets with four Dirichlet nodes.
    # Where no interior velocity can influence that test function, taper
    # the profile to zero on its boundary star before normalising the cap.
    exterior = np.zeros(len(u), bool)
    for face in mesh.faces.values():
        exterior[face] = True
    isolated = exterior.copy()
    isolated[mesh.tet[~exterior[mesh.tet].all(axis=1)]] = False
    taper = np.unique(mesh.tet[isolated[mesh.tet].any(axis=1)])
    fixed = np.zeros(len(u), bool)
    fixed[wall] = True
    weight = np.zeros(len(u))
    details, models = {}, []
    for i, (name, tag) in enumerate([("inlet", spec["inlet"]), *ports.items()]):
        f = mesh.faces[tag]
        nodes = np.unique(f)
        rim = np.intersect1d(nodes, wall)
        require(
            len(rim) >= 3 and len(rim) < len(nodes) and not fixed[np.setdiff1d(nodes, rim)].any(),
            f"Unusable port {name}",
        )
        fixed[nodes] = True
        x = mesh.x[nodes]
        skirt = np.intersect1d(nodes, taper)
        d = cKDTree(mesh.x[np.union1d(rim, skirt)]).query(x)[0]
        require(d.max() > 0, f"Port has no adjustable interior nodes: {name}")
        shape = 1 - (1 - d / d.max()) ** 2
        normal, error = mesh.normal(tag)
        require(error < 1.0e-4, f"Nonplanar port {name}")
        # All velocities below are in the outward convention, except Qin.
        q = -qin if i == 0 else corrected[i - 1]
        u[nodes] = shape[:, None] * normal
        u[nodes] *= q / flux(mesh.x, f, u)
        details[name] = {
            "tag": tag,
            "extra_zero_nodes": len(np.setdiff1d(skirt, rim)),
            "source_outward_ml_s": float((-qin if i == 0 else target[i - 1]) * 1e6),
            "target_outward_ml_s": float(q * 1e6),
        }
        if i == 0:
            weight[nodes] = shape
            flow = {
                "profile": "circle",
                "direction": (-normal).tolist(),
                "center": x.mean(axis=0).tolist(),
                "radius": float(np.linalg.norm(x - x.mean(axis=0), axis=1).max()),
                "period": float(times[-1, 0]),
                "samples": times.tolist(),
            }
        else:
            r = rcr[name]
            pressure = float(r["P_face_Pa"])
            p[nodes] = pressure
            rp, rd, c = (float(r[k]) for k in ("R1_Pa_s_m3", "R2_Pa_s_m3", "C_m3_Pa"))
            require(min(rp, rd, c) > 0, "Invalid RCR")
            pc = pressure - rp * q
            models.append(
                {
                    "tag": tag,
                    "proximal_resistance": rp,
                    "distal_resistance": rd,
                    "compliance": c,
                    "distal_pressure": float(r["Pout_Pa"]),
                    "initial_capacitor_pressure": float(pc),
                }
            )
            details[name].update(Pc_Pa=float(pc), pressure_Pa=pressure)
    return fixed, weight, details, models, {"tag": spec["inlet"], "ramp_time": 0.0, "flow_rate": flow}
