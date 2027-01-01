"""Held-out, mass-weighted scores. No target fields are used in the predictor."""
import argparse
import csv
from pathlib import Path

import numpy as np

from .biased_cycle import MM
from .lift_cycle import rms, weights
from .periodic import check, load
from .phase_response import digest
from .pod_basis import projection_energy
from .pod_cycle import correction


def write_rows(file, rows):
    with file.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def score(mesh, first, predicted, second, third, out):
    report = load(predicted/"training.json")
    for name, value in report["c1"].items():
        check(digest(first/name) == value, "Changed C1 snapshots")
    with np.load(predicted/"basis.npz") as data:
        basis = dict(data)
    wf, ws = basis["wf"], basis["ws"]
    for name, actual in (("fluid", wf), ("solid", ws)):
        with np.load(mesh/(name+".npz")) as data:
            np.testing.assert_array_equal(weights(data["x"], data["t"]), actual)
    c1 = np.load(first/"series.npz")
    count = len(c1["steps"])
    out.mkdir()
    scales = dict(zip("dv", basis["W_scales"]))
    errors, projections = [], []
    for cycle, folder in enumerate((second, third), 2):
        with np.load(folder/"series.npz") as info:
            check(np.array_equal(c1["steps"]+(cycle-1)*len(c1["inlet"]), info["steps"]) and
                  np.array_equal(c1["grid"], info["grid"]) and
                  np.array_equal(c1["ids"], info["ids"]) and
                  np.array_equal(c1["period"], info["period"]) and
                  np.allclose(c1["inlet"], info["inlet"], atol=1e-12, rtol=0),
                  "Different stations, phase or inlet")
        for i in range(count):
            with np.load(first/f"field{i}.npz") as obs, np.load(folder/f"field{i}.npz") as other:
                base, target = dict(obs), dict(other)
            with np.load(predicted/f"lift{i}.npz") as sources:
                increments = dict(sources)
            for method, key in (("forecast", "full"+str(cycle)), ("candidate", "fixed")):
                pod = correction(basis, key, i)
                time = float(c1["period"])*(i+1)/count
                row = dict(method=method, cycle=cycle, phase_s=time)
                joint = np.zeros(5)
                b_joint = np.zeros((2, len(basis["d"])))
                for k, name, w, unit in (
                        ("u", "fluid_mm_s", wf, 1e3), ("d", "wall_um", ws, 1e6),
                        ("v", "wall_mm_s", ws, 1e3), ("p", "pressure_mmHg", wf, 1/MM)):
                    raw = target[k]-base[k]
                    remaining = raw-increments[key+k]
                    delta = pod.get(k, np.zeros_like(raw))
                    energy = np.array([rms(y, w)**2 for y in
                                       (raw, remaining, remaining-delta, delta, target[k])])
                    errors.append(error_row(row, name, energy, unit))
                    if k == "p":
                        continue
                    a, total, b0 = projection_energy(basis[k], w, raw)
                    b, rest, b1 = projection_energy(basis[k], w, remaining)
                    projections.append(projection_row(row, name, a, total, b, rest))
                    if k in scales:
                        joint += energy/scales[k]**2
                        b_joint += np.stack([b0, b1])/scales[k]**2
                # The two wall components share coefficients, as in training.
                best = np.sum(b_joint**2, axis=1)
                errors.append(error_row(row, "wall_joint", joint, 1))
                projections.append(projection_row(row, "wall_joint", best[0], joint[0],
                                                  best[1], joint[1]))
    write_rows(out/"errors.csv", errors)
    write_rows(out/"coverage.csv", projections)


def error_row(row, name, energy, unit):
    a, b, c, magnitude, reference = np.sqrt(energy)*unit
    check(np.isfinite(energy).all() and min(a, b, reference) > 0, "Zero error scale")
    return dict(**row, field=name, A=a, B=b, C=c, delta=magnitude, reference=reference,
                rel_A_pct=100*a/reference, rel_B_pct=100*b/reference, rel_C_pct=100*c/reference,
                gain_vs_A_pct=100*(1-c/a), gain_vs_B_pct=100*(1-c/b))


def projection_row(row, name, a, total, b, remaining):
    check(min(total, remaining) > 0 and 0 <= a <= total*(1+1e-9) and
          0 <= b <= remaining*(1+1e-9), "Invalid modal coverage")
    return dict(**row, field=name, raw_captured=a, raw_total=total,
                remaining_captured=b, remaining_total=remaining,
                raw_pct=100*a/total, remaining_pct=100*b/remaining)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("mesh", "first", "predicted", "second", "third", "out"):
        cli.add_argument(name, type=Path)
    score(**vars(cli.parse_args()))
