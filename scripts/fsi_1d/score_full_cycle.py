"""Compare a sealed full-cycle prediction with existing C2/C3 checkpoints."""
import argparse
import csv
import hashlib
from pathlib import Path

import numpy as np

from .biased_cycle import MM, history
from .fsi_snapshot import geometry, snapshot
from .fsi_sections import sections
from .lift_cycle import lift, radial, rms, weights
from .periodic import check, diagnose, load, Ports


def quantities(stations, baseline, flow, pressure, displacement, velocity):
    a, q, p, rate = stations.T
    r, vr = radial(a, rate)
    return dict(Q_mLs=q*1e6, A_mm2=a*1e6, P_mmHg=p/MM,
                radius_change_um=(r-np.sqrt(baseline[:, 0]/np.pi))*1e6,
                radial_speed_mm_s=vr*1e3, velocity_mm_s=flow*1e3,
                pressure_mmHg=pressure/MM, displacement_um=displacement*1e6,
                speed_mm_s=velocity*1e3)


def score(case, mesh, forecast, out):
    out.mkdir(exist_ok=False)
    inputs = load(forecast/"full.json")
    for name, expected in inputs["input_sha256"].items():
        if name != "sections.npz":
            check(hashlib.sha256((case/name).read_bytes()).hexdigest() == expected, name)
    src = np.load(forecast/"forecast.npz")
    ids, grid, (s0, s1) = src["ids"], src["grid"], src["values"]
    config = load(case/"case.json")
    p = Ports(config)
    x, cells, wall, initial = geometry(case, mesh)
    with np.load(mesh/"solid.npz") as m:
        solid, tet = m["x"], m["t"]
        fixed = config["fsi"]["domains"]["solid_constraints"]
        clamp = np.unique(np.concatenate([m["f"+str(c["tag"])].ravel() for c in fixed]))
    wf, ws = weights(x, cells), weights(solid, tet)
    wc = np.full(len(ids), 1/len(ids))
    one, dd, dv = snapshot(case, 1, p, x, wall, src["pc1"], solid)
    base = (one[:, :3], one[:, 3], dd, dv)
    apply = lift(mesh, x, wall, solid, clamp, grid, ids, s1, config["fsi"])
    predictions = {}
    for key in ("full2", "full3", "pc2", "pc3", "corrected", "fixed"):
        change = apply(src[key+"_station"])
        predictions[key] = change
        if key == "corrected":
            np.savez(out/"offline_increments.npz", du=change[0], dp=change[1],
                     dd=change[2], dv=change[3], dpc=src[key+"_shift"][:len(p.tags)])
    # Held-out states only enter below this point.
    states = []
    pc = src["pc1"]+src["applied"]
    q = np.asarray(inputs["first"]["end_Q_m3_s"])
    for k in (2, 3):
        h = history(case/"results"/f"field_restart{(k-1)*p.n}.csv")
        obs = diagnose(p, h, pc, q)
        check(obs["step"] == k*p.n, "Unexpected restart")
        pc, q = obs["end_Pc_Pa"], obs["end_Q_m3_s"]
        states.append(snapshot(case, k, p, x, wall, pc, solid))
    index, obs = sections(x, cells, wall, grid, [initial, one, states[0][0], states[1][0]])
    check(np.array_equal(index, ids) and np.allclose(obs[:2], src["values"], atol=1e-13, rtol=0),
          "Changed reference cuts")
    np.savez(out/"observations.npz", sites=ids, stations=obs)
    metrics = []
    hold = quantities(s1, s0, *base)
    for i, (field, disp, vel) in enumerate(states):
        k = i+2
        truth = quantities(obs[k], s0, field[:, :3], field[:, 3], disp, vel)
        for method in ("hold", "pc", "full", "corrected", "fixed"):
            key = method+str(k) if method in ("pc", "full") else method
            if key == "hold":
                estimate = hold
            else:
                estimate = quantities(src[key+"_station"], s0, *(
                    a+b for a, b in zip(base, predictions[key])))
            for name, target in truth.items():
                w = (wf if name in ("velocity_mm_s", "pressure_mmHg")
                     else ws if name in ("displacement_um", "speed_mm_s") else wc)
                error = rms(estimate[name]-target, w)
                change = rms(estimate[name]-hold[name], w)
                jump = rms(target-hold[name], w)
                reference = rms(target, w)
                check(min(reference, jump) > 0 and np.isfinite([error, jump, change]).all(),
                      "Degenerate score "+name)
                metrics.append(dict(cycle=k, method=method, metric=name, rmse=error,
                                    ref_rms=reference, rel_pct=100*error/reference,
                                    update_rms=change, c1_error=jump,
                                    gain_pct=100*(1-error/jump)))
    with (out/"errors.csv").open("x", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=metrics[0].keys())
        writer.writeheader()
        writer.writerows(metrics)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("case", "mesh", "forecast", "out"):
        ap.add_argument(key, type=Path)
    score(**vars(ap.parse_args()))
