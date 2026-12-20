#!/usr/bin/env python3
"""Compare six fields in two raw-endpoint audit receipts with an identical 772 reference."""
import argparse
import json
from pathlib import Path

import numpy as np

from replay_residual import load_json
from spatial_velocity import digest, require


FIELDS = ("fluid_velocity", "pressure", "wall_velocity", "wall_displacement",
          "ale_displacement", "interface_displacement")


def reference_inputs(report):
    paths = report["inputs"]
    native = {}
    for name, identity in paths.items():
        path = Path(name)
        if path.name in ("histor.dat", "svFSI.inp") or path.name.startswith(("result_", "stFile_")):
            native[name] = identity
        elif "/mesh/" in name and path.suffix in (".vtu", ".vtp"):
            native[name] = identity
    require(sum(Path(name).name.startswith("stFile_") for name in native) == 8
            and sum(Path(name).name.startswith("result_") for name in native) == 8,
            "Eight reference native VTU and restart inputs are required")
    return native


def check_acceptance(endpoint):
    history = endpoint["eon_reported_history"]
    fields = history["field_residual"]
    require(set(fields) == {"mesh", "pressure", "structure", "velocity"}, "Unexpected residual block set")
    acceptance = {}
    for field, row in fields.items():
        accepted = (row["accepted"] == 1.0 and row["rms"] <= row["limit"]
                    and row["constraint_max"] <= row["constraint_limit"])
        require(accepted, f"Candidate acceptance failed in {field}")
        acceptance[field] = dict(rms=row["rms"], limit=row["limit"], fraction=row["rms"] / row["limit"])
    endpoints = endpoint["jacobian"]["eonsim"]
    min_j = {domain: endpoints[domain]["min"] for domain in ("lumen", "wall")}
    require(all(endpoints[domain]["nonpositive"] == 0 and min_j[domain] > 0 for domain in min_j),
            "Nonpositive endpoint Jacobian")
    stage_j = {domain: history[f"stage_min_{name}_j"]
               for domain, name in (("lumen", "fluid"), ("wall", "solid"))}
    require(all(j > 0 for j in stage_j.values()), "Nonpositive stage Jacobian")
    return {"stage_min_j": stage_j, "endpoint_min_j": min_j, "residuals": acceptance,
            "interface_motion": endpoint["interface"]["eonsim"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("baseline", "candidate", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    a, b = [load_json(path) for path in (args.baseline, args.candidate)]
    a_ref, b_ref = reference_inputs(a), reference_inputs(b)
    require(a_ref == b_ref, "772 reference file identities differ")
    require(len(a["endpoints"]) == len(b["endpoints"]) == 8, "Expected exactly eight common endpoints")
    fields = {key: {"improved_steps": [], "regressed_steps": [], "equal_steps": []} for key in FIELDS}
    rows = []
    for k, (base, new) in enumerate(zip(a["endpoints"], b["endpoints"]), start=1):
        for endpoint in (base, new):
            require(endpoint["sv_step"] == endpoint["eon_step"] == k and endpoint["sv_restart_ranks"] == 32,
                    "Step, clock, stride or rank mismatch")
            np.testing.assert_allclose([endpoint["time"], endpoint["sv_restart_time"]], [k * 1e-4] * 2,
                                       atol=1e-16, rtol=0)
        results = {}
        for field in FIELDS:
            left, right = base["fields"][field], new["fields"][field]
            np.testing.assert_allclose(left["reference_l2"], right["reference_l2"], atol=0, rtol=1e-13)
            size = max(left["absolute_rms"], right["absolute_rms"])
            delta = right["absolute_rms"] - left["absolute_rms"]
            status = "equal" if abs(delta) <= 1e-13 * size else ("improved" if delta < 0 else "regressed")
            fields[field][f"{status}_steps"].append(k)
            results[field] = {
                "baseline_absolute_rms": left["absolute_rms"], "candidate_absolute_rms": right["absolute_rms"],
                "baseline_relative_l2": left["relative_l2"], "candidate_relative_l2": right["relative_l2"],
                "absolute_rms_delta": delta, "absolute_rms_percent_change": 100 * delta / left["absolute_rms"]
                if left["absolute_rms"] > 0 else None, "status": status,
            }
        rows.append({"step": k, "time": base["time"], "fields": results,
                     "baseline_accepted": check_acceptance(base), "candidate_accepted": check_acceptance(new)})
    report = {
        "schema": 1, "status": "PASS_REFERENCE_AND_ACCEPTED_ENDPOINTS",
        "baseline_sha256": digest(args.baseline), "candidate_sha256": digest(args.candidate),
        "identical_reference_files_verified": len(a_ref), "field_summary": fields, "steps": rows,
    }
    with args.output.open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
