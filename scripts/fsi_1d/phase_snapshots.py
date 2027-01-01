"""Read aligned ALE checkpoint phases and restrict the same material cuts each time."""
import argparse
from pathlib import Path

import numpy as np
import yaml

from .biased_cycle import history
from .fsi_sections import lines, sections
from .fsi_snapshot import geometry, snapshot
from .periodic import Ports, check, diagnose, load


def extract(case, mesh, out, cycle, count=8):
    p = Ports(load(case/"case.json"))
    check(count >= 4 and p.n % count == 0 and cycle in (1, 2, 3), "Unsupported phase grid")
    steps = (cycle-1)*p.n+np.arange(1, count+1)*int(p.n//count)
    prev = load(case/("seed.json" if cycle == 1 else f"after{cycle-1}.json"))
    path = "field.csv" if cycle == 1 else f"field_restart{(cycle-1)*p.n}.csv"
    h = history(case/"results"/path)
    start = prev["Pc_Pa"] if cycle == 1 else prev.get("next_Pc_Pa", prev["end_Pc_Pa"])
    q = prev["Q0_m3_s"] if cycle == 1 else prev["end_Q_m3_s"]
    diag = diagnose(p, h, np.asarray(start), np.asarray(q))
    check(diag["step"] == cycle*p.n and prev["tags"] == p.tags, "History mismatch")
    x, cells, wall, initial = geometry(case, mesh)
    with np.load(mesh/"solid.npz") as m:
        solid = m["x"]
    out.mkdir(exist_ok=False)
    fields = [initial]
    for j, step in enumerate(steps):
        row = h[step-(cycle-1)*p.n-1]
        pc = np.array([row[f"endpoint_capacitor_pressure_{k}"] for k in p.tags])
        f, d, v = snapshot(case, cycle, p, x, wall, pc, solid, at_step=step)
        np.savez(out/f"field{j}.npz", u=f[:, :3], d=d, v=v, p=f[:, 3], pc=pc)
        fields.append(f)
    grid = lines(load(case/"network_geometry.json"), yaml.safe_load((case/"network.yaml").read_text()))
    ids, cols = sections(x, cells, wall, grid, fields)
    check(np.isfinite(cols).all(), "Nonfinite observations")
    np.savez(out/"series.npz", steps=steps, grid=grid, ids=ids, initial=cols[0],
             stations=cols[1:], inlet=h["endpoint_inlet_flow"], period=p.period)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "mesh", "out"):
        ap.add_argument(name, type=Path)
    ap.add_argument("cycle", type=int)
    ap.add_argument("--count", type=int, default=8)
    extract(**vars(ap.parse_args()))
