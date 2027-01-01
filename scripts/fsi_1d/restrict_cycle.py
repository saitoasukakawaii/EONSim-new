"""Reduce only C0 and C1 on matching ALE stations. No later checkpoints required."""
import argparse
from pathlib import Path

import numpy as np
import yaml

from .biased_cycle import history
from .fsi_snapshot import geometry, snapshot
from .fsi_sections import lines, sections
from .periodic import check, load, Ports, diagnose


def restrict(case, mesh, out):
    p, seed = Ports(load(case/"case.json")), load(case/"seed.json")
    h = history(case/"results/field.csv")
    diag = diagnose(p, h, p.pc, seed["Q0_m3_s"])
    check(diag["step"] == p.n, "Not the first cycle")
    grid = lines(load(case/"network_geometry.json"), yaml.safe_load((case/"network.yaml").read_text()))
    x, cells, w, initial = geometry(case, mesh)
    f1, _, _ = snapshot(case, 1, p, x, w, diag["end_Pc_Pa"])
    ids, values = sections(x, cells, w, grid, [initial, f1])
    check(np.isfinite(values).all(), "Bad cross-section state")
    out.mkdir(exist_ok=False)
    np.savez(out/"sections.npz", ids=ids, grid=grid, values=values, pc=diag["end_Pc_Pa"],
             signature=np.array([p.n, p.dt]))
    print("max |A1/A0-1|, |Q1-Q0| mL/s", np.max(abs(values[1, :, 0]/values[0, :, 0]-1)),
          np.max(abs(values[1, :, 1]-values[0, :, 1]))*1e6)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("case", "mesh", "out"):
        ap.add_argument(name, type=Path)
    restrict(**vars(ap.parse_args()))
