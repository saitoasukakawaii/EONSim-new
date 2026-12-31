"""Map one periodic EONCardio1D export onto a joined Tet4 pair and audit it."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter1d

from .mesh import require
from .projection import operators, project, metrics
from .pulsatile import (womersley, radial_motion, nodal_normals, wall_motion,
                        extend_motion, write_motion)


def read_fields(raw, seg, period, phase):
    def read(kind):
        return np.loadtxt(raw/(seg["label"]+"_"+kind+".dat"))
    end = read("Qface")
    n = len(end)//2
    time = end[::2, 0]
    require(n >= 50 and np.allclose(np.diff(time), period/n, rtol=1e-7, atol=1e-10),
            "Need uniform 1D cycle endpoints")
    first = int(round(phase*n/period))-1
    require(abs((first+1)*period/n-phase) < 1.e-10, "Phase must coincide with a saved knot")
    data = {}
    for key in ("Q", "P", "A"):
        m = read(key).reshape(n, -1, 3)
        f = read(key+"face").reshape(n, 2, 3)
        rows = np.concatenate([f[:, :1], m, f[:, 1:]], axis=1)
        s = rows[0, :, 1]
        require(np.allclose(rows[:, :, 0], time[:, None], rtol=0, atol=1e-9)
                and np.allclose(rows[:, :, 1], s) and np.all(np.diff(s) > 0)
                and np.isfinite(rows).all(), "Incompatible section history")
        if data:
            require(np.array_equal(s, data["s"]), "Mismatched 1D abscissae")
        data["s"] = s
        data[key] = np.roll(rows[:, :, 2], -first, axis=0).T
    return data


def station_tables(raw, tree, period, phase, rho, viscosity, harmonics):
    from scipy.interpolate import interp1d

    grid = np.linspace(0., 1., 129)
    tables, ends = [], {}
    for seg in tree:
        src = read_fields(raw, seg, period, phase)
        xyz = np.array(seg["xyz"])
        length = seg["length"]
        s0 = np.linspace(0, length, len(xyz))
        require(abs(src["s"][-1]-length) < 1e-9, "Wrong vessel length")
        dst = np.linspace(0, length, max(5, int(length/.001)+1))
        r = np.interp(dst, s0, seg.get("effective_radius", seg["radius"]))
        point = interp1d(s0, xyz, axis=0)(dst)
        tangent = gaussian_filter1d(np.gradient(point, axis=0), 1.5, axis=0)
        tangent /= np.linalg.norm(tangent, axis=1)[:, None]
        def resample(values):
            return interp1d(src["s"], values, axis=0, fill_value="extrapolate")(dst)
        q = resample(src["Q"])
        u = womersley(q, r, grid, period, rho, viscosity, harmonics)
        radial = resample(radial_motion(src["A"], period, min(20, harmonics)))
        pressure = resample(src["P"][:, 0])
        if seg["tag"] is not None:
            ends[seg["tag"]] = (u[-1], q[-1, 0])
        tables.append(np.column_stack([point, tangent, pressure, radial, u]))
    return grid, np.vstack(tables), ends


def read_mesh(path):
    with np.load(path) as m:
        return m["x"], m["t"], {int(k[1:]): m[k] for k in m if k.startswith("f")}


def map_motion(base, raw, harmonics=24, outlet_flux_only=False):
    cfg = json.loads((base/"case.json").read_text())["fsi"]
    seed = json.loads((base/"seed.json").read_text())
    tree = json.loads((base/"network_geometry.json").read_text())
    output = base/"input"
    inlet = cfg["inlet"]["flow_rate"]
    grid, table, ends = station_tables(raw, tree, inlet["period"], seed["phase_s"],
                                       cfg["density"], cfg["viscosity"], harmonics)
    x, tet, faces = read_mesh(base/"fluid.npz")
    y, _, solid = read_mesh(base/"solid.npz")
    dom = cfg["domains"]
    inlet_tag, wall_tag = cfg["inlet"]["tag"], dom["fluid_interface"]
    wall = faces[wall_tag]
    shared = np.unique(wall)
    inner = np.unique(solid[dom["solid_interface"]])
    clamps = np.unique(np.concatenate([solid[c["tag"]] for c in dom["solid_constraints"]]))
    require(len(clamps) and len(shared) == len(inner), "Need matching fixed rings")
    port_tags = [inlet_tag]+seed["tags"]
    caps = np.unique(np.concatenate([faces[t] for t in port_tags]))
    boundary = np.zeros(len(x), bool)
    boundary[shared] = boundary[caps] = True
    # A test function supported on fully prescribed cells cannot be corrected
    # by the interior projection. Taper the affected trace before normalizing.
    isolated = boundary.copy()
    isolated[tet[~boundary[tet].all(axis=1)]] = False
    skirt = np.unique(tet[isolated[tet].any(axis=1)])
    fixed = np.zeros(len(x), bool)
    fixed[caps] = fixed[skirt] = True
    distance, near = cKDTree(table[:, :3]).query(x, k=4)
    weights = 1/(distance**2+1e-7)
    weights /= weights.sum(axis=1)[:, None]
    def interp(values):
        return np.einsum("ij,ijk->ik", weights, values[near])
    tangent = interp(table[:, 3:6])
    perp = x-interp(table[:, :3])
    perp -= np.sum(perp*tangent, axis=1)[:, None]*tangent
    axis = np.linalg.norm(perp, axis=1)
    gap = cKDTree(x[shared]).query(x)[0]
    index = (len(grid)-1)*axis/np.maximum(axis+gap, 1.e-15)
    ix = np.minimum(index.astype(int), len(grid)-2)
    frac = (index-ix)[:, None]
    axial = np.sum(weights*((1-frac)*table[near, 9+ix[:, None]]
                            +frac*table[near, 10+ix[:, None]]), axis=1)
    u = tangent*axial[:, None]
    p = interp(table[:, 6:7]).ravel()
    speed = interp(table[:, 7:9])
    taper = np.minimum(1., cKDTree(x[caps]).query(x)[0]/.007)
    q0 = np.array(seed["Q0_m3_s"])
    targets = np.r_[-inlet["samples"][0][1], q0]
    v, a, correction = wall_motion(x, wall, fixed, speed, -targets.sum(), taper)
    u[shared] = v[shared]
    profile = np.zeros(len(x))
    direction = np.array(inlet["direction"])
    for i, tag in enumerate(port_tags):
        f = faces[tag]
        nodes = np.unique(f)
        blocked = np.union1d(np.intersect1d(nodes, shared), np.intersect1d(nodes, skirt))
        depth = cKDTree(x[blocked]).query(x[nodes])[0]
        require(depth.max() > 0, "No adjustable cap nodes")
        coord = 1-depth/depth.max()
        normal = nodal_normals(x, f)
        out = normal.sum(axis=0)
        out /= np.linalg.norm(out)
        if tag == inlet_tag:
            # Preserve the prescribed inlet boundary for the entire FSI run.
            require(np.linalg.norm(out+direction) < 1.e-8, "Inlet orientation")
            shape = 1-coord**2
            profile[nodes] = shape
        else:
            signal, trace_q = ends[tag]
            require(abs(trace_q-targets[i]) < 1e-12, "Wrong outlet waveform")
            shape = np.interp(coord, grid, signal)
            p[nodes] = seed["P0_Pa"][i-1]
        u[nodes] = shape[:, None]*out
        # A signed secondary component may remain even at zero mean flow.
        residual = targets[i]-np.sum(u[nodes]*normal[nodes])
        basis = (1-coord**2)[:, None]*out
        u[nodes] += residual/np.sum(normal[nodes]*basis)*basis
    require(np.max(abs(u[shared]-v[shared])) < 1e-12, "No-slip mismatch")
    blocks, mass, graph, g, vol = operators(x, tet)
    ale, solid_motion = extend_motion(x, y, inner, clamps, shared, np.c_[v, a], graph, fixed)
    write_motion(output/"motion.dat", x, ale, y, solid_motion, inner)
    np.savez(base/"wall_state.npz", v=solid_motion[:, :3], a=solid_motion[:, 3:])
    print("Starting weak projection", len(x), "wall correction", correction, flush=True)
    if outlet_flux_only:
        # A fixed outlet profile can over-constrain a boundary pressure test.
        # Retain the exact branch integrals and the fixed inlet and wall traces.
        fixed_u = np.zeros(len(x), bool)
        fixed_u[shared] = True
        fixed_u[faces[inlet_tag]] = True
        extra = [(nodal_normals(x, faces[tag]), float(q)) for tag, q in zip(seed["tags"], q0)]
        u, _ = project(blocks, mass, fixed_u, u, extra)
    else:
        u, _ = project(blocks, mass, boundary, u)
    diag, _ = metrics(tet, g, vol, u)
    np.savetxt(output/"initial.dat", np.c_[x, u, p, profile], fmt="%.17g")
    data = np.loadtxt(output/"initial.dat")
    motion = np.loadtxt(output/"motion.dat")
    require(np.array_equal(data[:, :3], x) and np.isfinite(data).all()
            and np.array_equal(motion[:len(x), 3:], ale)
            and np.array_equal(data[shared, 3:6], ale[shared, :3]), "Readback failed")
    flux = np.array([np.sum(nodal_normals(x, faces[k])*data[:, 3:6])
                     for k in port_tags+[wall_tag]])
    require(abs(flux.sum()) < 1e-12 and np.max(abs(flux[:-1]-targets)) < 1e-12
            and diag["max_weak_residual_ml_s"] < 1e-4, "Continuity check failed")
    report = dict(outward_ml_s=flux*1e6, balance_ml_s=flux.sum()*1e6,
                  max_wall_speed_m_s=np.linalg.norm(v, axis=1).max(),
                  max_wall_accel_m_s2=np.linalg.norm(a, axis=1).max(),
                  max_fluid_speed_m_s=np.linalg.norm(u, axis=1).max(),
                  correction_m_s=correction, harmonics=harmonics,
                  outlet_flux_only=outlet_flux_only, **diag)
    (base/"motion.json").write_text(json.dumps(report, indent=2, default=lambda z:z.tolist(),
                                              allow_nan=False))
    print(report, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("waveforms", type=Path)
    parser.add_argument("--outlet-flux-only", action="store_true",
                        help="Let the projection adjust local outlet velocities at fixed net flows")
    args = parser.parse_args()
    map_motion(args.base, args.waveforms, outlet_flux_only=args.outlet_flux_only)
