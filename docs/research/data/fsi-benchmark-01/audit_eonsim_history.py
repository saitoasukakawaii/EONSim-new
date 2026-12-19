"""Audit the accepted cold-start trajectory of the official fixed-step pipe case."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


DT = 1e-4
STEPS = 80
FIELDS = {"mesh", "pressure", "structure", "velocity"}


def check_clock(step, endpoint, dt, previous, correction):
    # Match TimeStepper::dt and ::accept. Native records print 17 significant
    # digits, so their binary64 times and increments round-trip exactly.
    expected_dt = min(DT, STEPS * DT - previous)
    increment = expected_dt - correction
    # The FSI driver emits clock.time + dt before TimeStepper::accept updates
    # its compensated internal clock. These two endpoints may differ by one ulp.
    expected_time = previous + expected_dt
    if dt != expected_dt or endpoint != expected_time:
        raise ValueError(f"Step {step}: expected time={expected_time!r}, dt={expected_dt!r}; "
                         f"found time={endpoint!r}, dt={dt!r}")
    updated = previous + increment
    return updated, (updated - previous) - increment


def audit(run):
    log = run / "solver.stdout"
    history = run / "eonsim_pipe3d.csv"
    if (run / "run.exit").read_text().strip() != "0":
        raise ValueError("Solver exit status must be zero")
    fields = set()
    accepted = 0
    previous = correction = 0.0
    min_j = {"endpoint_min_fluid_j": math.inf, "endpoint_min_solid_j": math.inf}
    with history.open(newline="") as csv_file, log.open() as stdout:
        rows = csv.DictReader(csv_file)
        for line in stdout:
            if line.startswith("field_residual "):
                items = dict(token.split("=", 1) for token in line.split()[1:])
                name = items["name"]
                if name not in FIELDS or name in fields or items["accepted"] != "1":
                    raise ValueError(f"Step {accepted + 1}: unexpected or rejected field {name}")
                for key, limit in [("rms", "limit"), ("constraint_max", "constraint_limit")]:
                    value, bound = float(items[key]), float(items[limit])
                    if not (math.isfinite(bound) and 0 <= value <= bound):
                        raise ValueError(f"Step {accepted + 1}: {name} {key} outside reported limit")
                fields.add(name)
            elif line.startswith("fsi_step="):
                items = dict(token.split("=", 1) for token in line.split() if "=" in token)
                step = accepted + 1
                row = next(rows, None)
                if (step > STEPS or fields != FIELDS or int(items["fsi_step"]) != step
                        or row is None or int(row["step"]) != step):
                    raise ValueError(f"Step {step}: incomplete or inconsistent log/CSV records")
                for key in ("time", "accepted_dt", *min_j):
                    if float(items[key]) != float(row[key]):
                        raise ValueError(f"Step {step}: log/CSV mismatch for {key}")
                endpoint, dt = float(row["time"]), float(row["accepted_dt"])
                previous, correction = check_clock(step, endpoint, dt, previous, correction)
                for key in min_j:
                    jacobian = float(row[key])
                    if not (math.isfinite(jacobian) and jacobian > 0):
                        raise ValueError(f"Step {step}: invalid {key}")
                    min_j[key] = min(min_j[key], jacobian)
                accepted = step
                fields.clear()
        if accepted != STEPS or fields or next(rows, None) is not None:
            raise ValueError(f"Incomplete trajectory or extra records after {accepted} steps")
    return {"accepted_steps": accepted, "final_time": endpoint, "last_dt": dt,
            "fields_checked_per_step": sorted(FIELDS), "minimum": min_j,
            "sha256": {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                       for p in (history, log, run / "run.exit")}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    print(json.dumps(audit(parser.parse_args().run), indent=2, allow_nan=False))
