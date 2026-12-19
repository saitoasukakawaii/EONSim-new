"""Additional B80 all-row gate at the archived, actual time coefficients.

Use after the independent predecessor, endpoint and nine-field audit. Never
infer trajectory qualification from this one-step check.
"""
import csv
from decimal import Decimal, localcontext
import json
from pathlib import Path
import struct
import sys

import numpy as np

import fsi_pipe_audit as audit
from fsi_weak_row import TOOLS, module, read, replay, require, sha256
from fsi_weak_bundle import PHYSICS
from fsi_wall_energy import wall_check


def monitor(path, count):
    n = 288326
    raw = path.read_bytes()
    size = 8*(n+1)
    require(len(raw) == count*size, "capture count")
    for i in range(count):
        require(struct.unpack_from(">ii", raw, i*size) == (1211214, n), "PETSc vector")
    values = np.ndarray((count, n), dtype=">f8", buffer=raw, offset=8, strides=(size, 8))
    require(np.isfinite(values).all(), "nonfinite monitor")
    return values.astype(float)


def compare_cells(terms, reference, energy, stages):
    """All deltas are signed residual contributions. Preserve both old verdicts."""
    keys = set(reference)
    require(len(keys) == 8 and set(energy) == keys and all(set(s) == keys for s in stages),
            "incomplete B80 diagnostic support")
    raw = {}
    for t in terms:
        key = (t["entity"], t["term"])
        require(t["kind"] == "solid_tets" and t["node"] == 38754 and
                key[0] in keys and key[1] in ("solid_inertia", "solid_m94") and key not in raw,
                "unexpected or duplicate B80 term")
        raw[key] = Decimal.from_float(t["value"])
    require(len(raw) == 16, "missing B80 term")
    result = []
    with localcontext() as ctx:
        ctx.prec = 90
        for i in sorted(keys):
            for j, name in enumerate(("solid_inertia", "solid_m94")):
                exact = reference[i][j]
                require(abs(energy[i][j]-exact) < Decimal("1e-32")*max(1, abs(exact)),
                        "cell energy and PK1 disagree")
                path = [exact, *(stage[i][j] for stage in stages), raw[i, name]]
                require(all(x.is_finite() for x in path), "nonfinite B80 input")
                result.append(dict(cell=i, term=name, reference=str(exact), energy=str(energy[i][j]),
                                   observed=str(path[-1]), delta=str(path[-1]-exact),
                                   increments=[str(b-a) for a, b in zip(path, path[1:])]))
    return result


def scan(weak, data, state, rhs, p, protocol, extended_wall):
    """Retain the FP64 gate and independently resolve the same rows at 60 digits."""
    residual = np.zeros_like(state)
    scale = np.zeros_like(state)
    batches = weak.make_batches(data, state, p, 4096, extended_wall=extended_wall)
    for batch in batches:
        for _, cols, term in batch.apply(batch.local, split=True):
            weak.scatter(residual, batch.test[:, :, cols], term)
            weak.scatter(scale, batch.test[:, :, cols], abs(term))
    error = residual-protocol.rhs_sign*rhs
    limits = protocol.residual_atol+protocol.residual_rtol*scale
    ratios = abs(error)/limits
    require(np.isfinite(ratios).all() and np.isfinite(limits).all(), "invalid row ratios")
    failing = np.flatnonzero(ratios > 1)
    # Keep the entire failed set even when this specialized wall replay is inapplicable.
    details = []
    for i in sorted(set(map(int, failing)) | {93410}):
        node, slot = map(int, data["representative"][i])
        item = dict(row=i, node=node, slot=slot, signed_error=float(error[i]),
                    limit=float(limits[i]), ratio=float(ratios[i]))
        if 7 <= slot <= 9 and not data["interface"][node]:
            exact, energy = {}, {}
            item["decimal"] = replay(data, state, rhs, p, protocol, i, contributions=exact)
            if i == 93410:
                require((node, slot, item["decimal"]["cells"]) == (38754, 8, 8), "B80 support changed")
                item["energy"] = wall_check(data, state, rhs, p, protocol, i, item["decimal"],
                                            contributions=energy)
                stages = [] if extended_wall else [{}, {}, {}]
                for mode, values in enumerate(stages, 1):
                    replay(data, state, rhs, p, protocol, i, mode, contributions=values)
                item["increment_order"] = (["extended_minus_reference"] if extended_wall else
                                           ["stage", "metric", "gradient", "remaining"])
                item["cell_terms"] = compare_cells(weak.row_contributions(batches, i), exact, energy, stages)
                require(item["energy"]["exceeds"] == item["decimal"]["exceeds"], "row verdict mismatch")
        details.append(item)
    return dict(worst=float(ratios.max()), failed=len(failing), rows=details)


def evaluate(raw, bundle, settings, receipt, extended_wall):
    bound = read(receipt)
    require(bound["status"] == "PASS" and bound["arm"] == "B" and bound["step"] == 80
            and bound["capture_manifest"] == sha256(raw/"archive.sha256"), "parent audit")
    require(sha256(settings) == "156646db54bd9796e9e891c69e5feeaeed5782088f0e01bacd076199957be633",
            "unregistered B80 physics")
    spec = read(settings)
    stem = "correction.step-80.attempt-1"
    for rank in range(32):
        with (raw/f"{stem}.rank-{rank}.meta.csv").open() as stream:
            item, = csv.DictReader(stream)
        require(int(item["rank"]) == rank and int(item["step"]) == 80 and
                all(float(item[k]) == spec["physics"][k] for k in PHYSICS), "stage metadata")
    weak = module(Path(__file__).resolve().parents[2]/TOOLS/"fsi-qual-01/weak-form/verify.py",
                  "qual01_weak")
    p = weak.weak.Physics(**spec["physics"])
    protocol = weak.Protocol(**spec["protocol"])
    data, counts = weak.bundle(bundle, 288326, spec["expected_counts"])
    n = len(bound["corrections"])
    require(n > 0, "empty corrections")
    states, residuals, updates = [monitor(raw/f"snes-{k}.petsc", n+1)
                                  for k in ("state", "residual", "update")]
    reports = []
    for i in range(n):
        vectors = weak.read_capture(raw/f"{stem}.solve-{i+1}.petsc")
        state, rhs, delta, action = vectors
        np.testing.assert_array_equal(state, states[i])
        np.testing.assert_array_equal(rhs, residuals[i])
        # Monitor 0 precedes Newton. Correction i+1 ends at state i+1.
        factor = audit.correction_factor(state, states[i+1], delta, updates[i+1])
        result = weak.check_equations(data, counts, vectors, p, protocol, 4096, False, extended_wall=extended_wall)
        review = scan(weak, data, state, rhs, p, protocol, extended_wall)
        require(review["worst"] == result["residual"]["max_row_ratio"], "row scan mismatch")
        row = next(item["decimal"] for item in review["rows"] if item["row"] == 93410)
        limit = max(1e-12, 1e-8*np.linalg.norm(rhs))
        passed = bool(result["passed"] and np.linalg.norm(action-rhs) <= limit and not row["exceeds"])
        reports.append(dict(ordinal=i+1, passed=passed, damping=float(factor), scan=review,
                            worst=result["residual"]["max_row_ratio"],
                            linear=result["independent_linear"]["l2_true_residual"],
                            captured=float(np.linalg.norm(action-rhs)), limit=float(limit)))
    metrics = dict(weak_step=80)
    audit.check_snes_rms(residuals[0], residuals[-1], data["representative"][:, 1], 80, metrics)
    endpoint = scan(weak, data, states[-1], residuals[-1], p, protocol, extended_wall)
    return dict(corrections=reports, endpoint=endpoint, parent=sha256(receipt),
                bundle=sha256(bundle), dt=p.dt,
                passed=not endpoint["failed"] and all(r["passed"] for r in reports))


def main(raw, bundle, settings, receipt):
    reports = {name: evaluate(raw, bundle, settings, receipt, mode)
               for name, mode in (("fp64", False), ("extended_wall", True))}
    print(json.dumps(reports, allow_nan=False))
    return int(not all(item["passed"] for item in reports.values()))


if __name__ == "__main__":
    raise SystemExit(main(*map(Path, sys.argv[1:])))
