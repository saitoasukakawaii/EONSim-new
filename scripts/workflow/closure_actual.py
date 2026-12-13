"""Additional B80 all-row gate at the archived, actual time coefficients.

Use after the independent predecessor, endpoint and nine-field audit. Never
infer trajectory qualification from this one-step check.
"""
import csv
import json
from pathlib import Path
import struct
import sys

import numpy as np

import fsi_pipe_audit as audit
from fsi_weak_row import TOOLS, module, read, replay, require, sha256
from fsi_weak_bundle import PHYSICS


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


def main(raw, bundle, settings, receipt):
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
        result = weak.check_equations(data, counts, vectors, p, protocol, 4096, False)
        row = replay(data, state, rhs, p, protocol, 93410)
        limit = max(1e-12, 1e-8*np.linalg.norm(rhs))
        passed = bool(result["passed"] and np.linalg.norm(action-rhs) <= limit and not row["exceeds"])
        reports.append(dict(ordinal=i+1, passed=passed, damping=float(factor), row=row,
                            worst=result["residual"]["max_row_ratio"],
                            linear=result["independent_linear"]["l2_true_residual"],
                            captured=float(np.linalg.norm(action-rhs)), limit=float(limit)))
    metrics = dict(weak_step=80)
    audit.check_snes_rms(residuals[0], residuals[-1], data["representative"][:, 1], 80, metrics)
    endpoint = audit.endpoint_residual(weak, weak.make_batches(data, states[-1], p, 4096),
                                       residuals[-1], protocol, metrics, data["representative"])
    print(json.dumps(dict(corrections=reports, endpoint=float(endpoint), parent=sha256(receipt),
                          bundle=sha256(bundle), dt=p.dt), allow_nan=False))
    return int(not all(r["passed"] for r in reports))


if __name__ == "__main__":
    raise SystemExit(main(*map(Path, sys.argv[1:])))
