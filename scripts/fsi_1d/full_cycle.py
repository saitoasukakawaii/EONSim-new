"""First-cycle defect iteration on Pc and every A,Q cell. SI internally."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import yaml

from .biased_cycle import MM, history, one_d, prepare
from .periodic import Ports, check, diagnose, dump, load


def defect_iteration(response, r, scale, maximum=80):
    """Given L(h) = F(z+h)-F(z), solve d = r+L(d). Never apply r twice."""
    r, scale = np.asarray(r, float), np.asarray(scale, float)
    check(r.shape == scale.shape and np.isfinite([r, scale]).all() and
          np.min(scale) > 0 and maximum > 0, "Invalid defect controls")
    d = r.copy()
    trace = []
    for _ in range(maximum):
        update, extra = response(d)
        check(update.shape == r.shape and np.isfinite(update).all() and
              np.isfinite(extra).all(), "Invalid cycle response")
        error = r+update-d
        trace.append(error.copy())
        if np.max(abs(error)/scale) <= 1:
            return d, update, extra, np.array(trace)
        d = d+error
    raise RuntimeError("Unclosed full-state map")


def interp_grid(grid, ids, obs):
    """Linear by vessel only. Constant extension from the last valid cut."""
    result = np.empty((len(grid), obs.shape[1]))
    for vessel in np.unique(grid[:, 0]):
        rows = np.flatnonzero(grid[:, 0] == vessel)
        used = np.flatnonzero(grid[ids, 0] == vessel)
        check(len(used) > 0, "No valid cut on a segment")
        for j in range(obs.shape[1]):
            result[rows, j] = np.interp(grid[rows, 1], grid[ids[used], 1], obs[used, j])
    return result


def forecast(directory, executable, out, relaxation=.5):
    files = [directory/k for k in ("case.json", "network.yaml", "seed.json", "sections.npz",
                                    "results/field.csv", "after1.json")]
    case, seed, old = load(files[0]), load(files[2]), load(files[5])
    spec = yaml.safe_load(files[1].read_text())
    p = Ports(case)
    n = len(p.tags)
    check(0 < relaxation <= 1 and seed["tags"] == p.tags and
          np.allclose(seed["Pc_Pa"], p.pc, atol=1e-7, rtol=0), "Invalid seed")
    out.mkdir(exist_ok=False)
    inlet = prepare(out, spec, case, p, seed["columns"])
    first = history(files[4])
    diag = diagnose(p, first, p.pc, seed["Q0_m3_s"])
    pc1 = diag["end_Pc_Pa"]
    applied = np.asarray(old["applied_Pa"])
    check(diag["step"] == old["step"] == p.n and old["tags"] == p.tags and
          np.allclose(first["endpoint_inlet_flow"], inlet, rtol=0, atol=1e-12) and
          np.allclose(pc1, old["end_Pc_Pa"], rtol=0, atol=1e-6) and
          np.allclose(pc1+applied, old["next_Pc_Pa"], rtol=0, atol=1e-6),
          "C1 or historical intervention mismatch")
    with np.load(files[3]) as a:
        grid, ids, values = a["grid"], a["ids"], a["values"]
        check(np.allclose(a["pc"], pc1, rtol=0, atol=1e-6) and
              np.array_equal(a["signature"], [p.n, p.dt]) and
              len(grid) == sum(v["M"] for v in spec["network"]), "Invalid cuts")
    s0, s1 = values
    diff = interp_grid(grid, ids, np.c_[s1[:, 0]/s0[:, 0]-1, s1[:, 1]-s0[:, 1]])
    with one_d(executable, out, p, seed["columns"], cells=len(grid)) as (shoot, warm):
        z, _ = shoot()
        end, ref = shoot(z)
        area = z[n::2]
        check(np.max(abs(end[:n]-z[:n])) < .133322 and
              np.max(abs(end[n::2]/area-1)) < 1e-5 and
              np.max(abs(end[n+1::2]-z[n+1::2])) < 1e-9, "Warm state is not periodic")
        r = np.r_[pc1-p.pc, np.c_[area*diff[:, 0], diff[:, 1]].ravel()]
        scale = np.r_[np.full(n, .001*MM), np.c_[area*1e-7, np.full(len(grid), 1e-9)].ravel()]

        def response(d):
            y, meta = shoot(z+d)
            return y-end, meta-ref

        fixed, delta, aux, trace = defect_iteration(response, r, scale)
        norms = np.stack([np.max(abs(trace[:, :n]), axis=1)/MM,
                          np.max(abs(trace[:, n::2])/area, axis=1),
                          np.max(abs(trace[:, n+1::2]), axis=1)*1e6], axis=1)
        print("Fixed point", len(trace), "last Pc(mmHg), relative A, Q(mL/s)", norms[-1])
        # Compare two independent C1-only rollouts with the existing intervention.
        # The fixed-point candidate below uses the unmodified C1 checkpoint.
        output = {}
        for mode in ("full", "pc"):
            d = r.copy()
            d[:n] += applied
            for k in (2, 3):
                if mode == "pc":
                    d[n:] = 0
                y, meta = response(d)
                output[mode+str(k)] = (y, meta)
                d = r+y
        factor = min(relaxation, MM/max(np.max(abs(delta[:n])), 1e-20))
        output["corrected"] = (factor*delta, factor*aux)
        output["fixed"] = (delta, aux)
        repeat, extra = shoot(z)
        check(np.array_equal(end, repeat) and np.array_equal(ref, extra), "State reset failed")
    record = dict(grid=grid, ids=ids, values=values, pc1=pc1, ref=z, defect=r,
                  fixed=fixed, residual=trace, norms=norms, applied=applied)
    for key, (y, meta) in output.items():
        # Transfer fractional area response to the actual area of the C0 station.
        record[key+"_shift"] = y
        record[key+"_cell"] = np.c_[y[n::2]/area, y[n+1::2], meta[:, 0], meta[:, 1]/area]
        change = record[key+"_cell"][ids].copy()
        change[:, [0, 3]] *= s0[:, :1]
        record[key+"_station"] = s1+change
        check(np.all((s1+change)[:, 0] > 0), "Invalid predicted area")
    np.savez(out/"forecast.npz", **record)
    dump(out/"full.json", dict(first=diag, warm=warm, factor=factor, iterations=len(trace),
         input_sha256={str(f.relative_to(directory)): hashlib.sha256(f.read_bytes()).hexdigest()
                       for f in files}, binary=hashlib.sha256(executable.read_bytes()).hexdigest(),
         last=norms[-1], reset_exact=True, grid_cells=len(grid), sections=len(ids),
         suggested_Pc_Pa=pc1+factor*delta[:n]))
    print("Correction scale", factor, "Pc shift mmHg", factor*delta[:n]/MM)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("directory", "executable", "out"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--relaxation", type=float, default=.5)
    forecast(**vars(ap.parse_args()))
