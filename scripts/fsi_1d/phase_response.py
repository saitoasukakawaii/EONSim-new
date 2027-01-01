"""Reconstruct phase-resolved full-state 1D responses from a frozen C1 run."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
import yaml

from .biased_cycle import one_d, prepare
from .periodic import Ports, load, check


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            value.update(block)
    return value.hexdigest()


def unpack(table, dt):
    """Endpoint A,Q,P and one-sided derivatives of A and mean speed Q/A."""
    past, now = table[:, 0], table[:, 1]
    area = now[..., 0]
    mean = now[..., 1]/area
    return np.concatenate([now, ((area-past[..., 0])/dt)[..., None],
                           ((mean-past[..., 1]/past[..., 0])/dt)[..., None]], axis=2)


def predict(case, first, previous, executable, out):
    case_file = load(case/"case.json")
    p = Ports(case_file)
    full = load(previous/"full.json")
    for name, expected in full["input_sha256"].items():
        if name != "sections.npz":
            check(digest(case/name) == expected, f"Changed C1 inputs {name}")
    labels = load(case/"seed.json")["columns"]
    f = np.load(previous/"forecast.npz")
    a = np.load(first/"series.npz")
    n, m = len(p.tags), len(a["steps"])
    check(np.array_equal(a["steps"], np.arange(1, m+1)*(p.n//m)) and
          np.array_equal(f["ids"], a["ids"]) and np.array_equal(f["grid"], a["grid"]) and
          np.allclose(f["values"], [a["initial"], a["stations"][-1]], rtol=0, atol=1e-13),
          "Different C1 cuts")
    out.mkdir()
    spec = yaml.safe_load((case/"network.yaml").read_text())
    inlet = prepare(out, spec, case_file, p, labels)
    check(np.allclose(inlet, a["inlet"], atol=1e-12, rtol=0), "Wrong inlet clock")
    r = f["defect"]
    adjusted = r.copy()
    adjusted[:n] += f["applied"]
    starts = {"base": np.zeros_like(r), "full2": adjusted,
              "full3": r+f["full2_shift"], "fixed": f["fixed"]}
    outdata = dict(dt=p.dt, count=m, factor=full["factor"], grid=a["grid"], ids=a["ids"])
    with one_d(executable, out, p, labels, cells=len(a["grid"])) as (shoot, _):
        z, _ = shoot()
        np.testing.assert_allclose(z, f["ref"], rtol=1e-11, atol=1e-17)
        for key, change in starts.items():
            pc, pairs = shoot(z+change, phases=m)
            raw = unpack(pairs, p.dt)
            outdata[key+"_1d"] = raw
            if key == "base":
                reference = raw
                end_pc = pc[-1]
                continue
            shift = np.r_[pc[-1]-end_pc, (raw[-1, :, :2]-reference[-1, :, :2]).ravel()]
            np.testing.assert_allclose(shift, f[key+"_shift"], rtol=1e-8, atol=1e-11)
            # Transport relative area and rate on the same material scale used at T.
            delta = (raw-reference)[:, a["ids"], :4].copy()
            delta[:, :, [0, 3]] *= (a["initial"][:, 0]/z[n::2][a["ids"]])[None, :, None]
            target = a["stations"]+delta
            check(np.all(target[:, :, 0] > 0), "Invalid predicted section")
            np.testing.assert_allclose(target[-1], f[key+"_station"], rtol=1e-10, atol=1e-11)
            outdata[key] = target
            print("Matched frozen endpoint", key, flush=True)
        _, verify = shoot(z, phases=m)
        np.testing.assert_array_equal(unpack(verify, p.dt), reference)
    np.savez(out/"phases.npz", **outdata)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "first", "previous", "executable", "out"):
        cli.add_argument(name, type=Path)
    predict(**vars(cli.parse_args()))
