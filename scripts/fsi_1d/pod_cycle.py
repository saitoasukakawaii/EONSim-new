"""Fit and seal a phase-matched low-rank correction using first-cycle inputs only."""
import argparse
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .lift_cycle import lift, weights
from .periodic import load, check, dump
from .phase_response import digest
from .pod_basis import snapshot_pod, dominant, features, ridge_slopes, coefficient_delta

SCENARIOS = ("full2", "full3", "fixed")


def combine(modes, coefficients):
    return (coefficients@modes.reshape(len(modes), -1)).reshape(-1, 3)


def geometry(mesh, fsi):
    with np.load(mesh/"fluid.npz") as f:
        x = f["x"]
        wf = weights(x, f["t"])
        w = np.unique(f["f"+str(fsi["domains"]["fluid_interface"])])
        tags = [fsi["inlet"]["tag"]]+[a["tag"] for a in fsi["domains"]["rcr_outlets"]]
        caps = np.unique(np.concatenate([f["f"+str(k)].ravel() for k in tags]))
    with np.load(mesh/"solid.npz") as s:
        y = s["x"]
        ws = weights(y, s["t"])
        clamp = np.unique(np.concatenate([s["f"+str(c["tag"])].ravel()
                                          for c in fsi["domains"]["solid_constraints"]]))
    dist, match = cKDTree(y).query(x[w])
    check(dist.max() < 1e-9, "Interface mismatch")
    return x, w, wf, caps, y, ws, clamp, match


def fit(case, mesh, first, response, out, fluid_rank=3, wall_rank=2, penalty=1.):
    fsi = load(case/"case.json")["fsi"]
    x, wall, wf, caps, y, ws, clamp, match = geometry(mesh, fsi)
    s = np.load(first/"series.npz")
    phases = np.load(response/"phases.npz")
    grid, ids, obs = s["grid"], s["ids"], s["stations"]
    m = len(obs)
    check(np.array_equal(grid, phases["grid"]) and np.array_equal(ids, phases["ids"]) and
          m == phases["count"] and np.array_equal(s["steps"], np.arange(1, m+1)*len(s["inlet"])//m),
          "Expected C1 stations")
    out.mkdir()
    labels = [g["label"] for g in load(case/"network_geometry.json")]
    segments = grid[:, 0].astype(int)
    center = cKDTree(grid[:, 2:5])
    xf, ys = (segments[center.query(z)[1]] for z in (x, y))

    def mapping(base):
        return lift(mesh, x, wall, y, clamp, grid, ids, base, fsi)

    zero = s["initial"].copy()
    zero[:, 1:] = 0
    reconstruct = mapping(zero)
    fluid = np.empty((m, len(x), 3))
    disp = np.empty((m, len(y), 3))
    speed = np.empty_like(disp)
    frozen = {}
    for i in range(m):
        source = first/f"field{i}.npz"
        frozen[source.name] = digest(source)
        with np.load(source) as f:
            u, _, d, v = reconstruct(obs[i])
            fluid[i] = f["u"]-u
            disp[i] = f["d"]-d
            speed[i] = f["v"]-v
        # Only wall modes determine the interface, and no mode changes fixed caps.
        fluid[i, caps] = fluid[i, wall] = 0
        disp[i, clamp] = speed[i, clamp] = 0
    frozen["series.npz"] = digest(first/"series.npz")
    result = dict(wf=wf, ws=ws, wall=wall, match=match, caps=caps, clamp=clamp)
    report = dict(labels=labels, c1=frozen, response=digest(response/"phases.npz"),
                  penalty=penalty, factor=float(phases["factor"]))

    for key, fields, weight, vessel, rank in (
            ("U", [fluid], [wf], [xf], fluid_rank),
            ("W", [disp, speed], [ws, ws], [ys, ys], wall_rank)):
        modes, scores, scales, energy = snapshot_pod(fields, weight, rank)
        groups = dominant(modes, weight, scales, vessel)
        ref = features(phases["base_1d"], segments, groups, key == "U")
        slope = ridge_slopes(ref, scores, penalty)
        report[key] = dict(segment=[labels[k] for k in groups], scales=scales, scores=scores,
                           energy=energy, retained=float(energy[:rank].sum()), slope=slope)
        print(key, report[key]["segment"], "C1 retained", report[key]["retained"], flush=True)
        result[key+"_scales"] = scales
        if key == "U":
            result["u"] = modes[0]
        else:
            result["d"], result["v"] = modes
        for name in SCENARIOS:
            new = features(phases[name+"_1d"], segments, groups, key == "U")
            alpha = float(phases["factor"]) if name == "fixed" else 1.
            delta = alpha*coefficient_delta(new, ref, slope)
            check(np.isfinite(delta).all(), "Bad regression")
            result[name+key] = delta
            report[key][name] = delta
    np.savez(out/"basis.npz", **result)
    for i, base in enumerate(obs):
        apply = mapping(base)
        changes = {}
        for name in SCENARIOS:
            stations = phases[name][i]
            if name == "fixed":
                stations = base+float(phases["factor"])*(stations-base)
            u, p, d, v = apply(stations)
            du = combine(result["u"], result[name+"U"][i])
            dd = combine(result["d"], result[name+"W"][i])
            dv = combine(result["v"], result[name+"W"][i])
            du[wall] = dv[match]
            check(np.max(abs(du[caps])) < 1e-12 and
                  np.max(abs((u+du)[wall]-(v+dv)[match])) < 1e-12 and
                  np.max(abs((d+dd)[clamp])) < 1e-12 and np.max(abs((v+dv)[clamp])) < 1e-12,
                  "Boundary mismatch")
            # Only store the 1D lift. The POD increments are factors in basis.npz.
            for suffix, values in zip("updv", (u, p, d, v)):
                changes[name+suffix] = values
        np.savez(out/f"lift{i}.npz", **changes)
    dump(out/"training.json", report)


def correction(basis, name, phase):
    u = combine(basis["u"], basis[name+"U"][phase])
    d = combine(basis["d"], basis[name+"W"][phase])
    v = combine(basis["v"], basis[name+"W"][phase])
    u[basis["wall"]] = v[basis["match"]]
    return {"u": u, "d": d, "v": v}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "mesh", "first", "response", "out"):
        cli.add_argument(name, type=Path)
    cli.add_argument("--fluid-rank", type=int, default=3)
    cli.add_argument("--wall-rank", type=int, default=2)
    cli.add_argument("--penalty", type=float, default=1.)
    fit(**vars(cli.parse_args()))
