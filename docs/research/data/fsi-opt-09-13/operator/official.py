"""Replay one exact MF correction sequence and compare all official first-step endpoint fields."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import sys

from run import trajectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "official"))
import pilot


def partition_hashes(partition):
    return {p.name: pilot.sha(p) for p in sorted(partition.iterdir()) if p.is_file()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exe", type=Path, required=True)
    p.add_argument("--case", type=Path, required=True)
    p.add_argument("--reference", type=Path, required=True,
                   help="Accepted assembled run (trajectory.log, part/, pipe_step1 fields)")
    p.add_argument("--mode", choices=("full", "reduced"), required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--mpiexec", default="mpiexec")
    args = p.parse_args()
    case, exe, work, reference = (d.resolve() for d in (args.case, args.exe, args.work, args.reference))
    part = reference / "part"
    ranks = int(re.search(r"^ranks:\s*(\d+)$", (part/"manifest.yaml").read_text(), re.M)[1])
    ref_text = (reference / "trajectory.log").read_text()
    ref_report, = trajectory.records(ref_text, "solver_report ")
    if int(ref_report["dofs"]) != 288326 or ref_report["matrix_free"] != "0" or "status=success" not in ref_text:
        raise ValueError("Expected accepted full-size assembled reference")
    work.mkdir(parents=True, exist_ok=False)
    flags = [*pilot.FLAGS, "-fsi_matrix_free", "-fsi_assembly_report", "-fsi_partial_assembly",
             "-fsi_matrix_free_simd", "-fsi_matrix_free_overlap"]
    if args.mode == "reduced":
        flags += ["-fsi_reduced_pc"]
    out = {"scope": "One official pipe_3D fixed step, native nine-field endpoint comparison.",
           "mode": args.mode, "ranks": ranks, "binary_sha256": pilot.sha(exe), "case_sha256": pilot.sha(case),
           "reference_log_sha256": pilot.sha(reference/"trajectory.log"), "partition_sha256": partition_hashes(part),
           "mesh_sha256": {name: pilot.sha(case.parent/name) for name in ("lumen.msh","wall.msh")},
           "options": flags}
    log = work/"trajectory.log"
    out["execution"] = pilot.run([args.mpiexec, "-n", str(ranks), exe, "-case", case, "-partition", part,
                                  "-stop_after", "1", "-output", work/"pipe.vtu", *flags], log, int(1.4*pilot.GIB))
    text = log.read_text()
    out["trajectory_log_sha256"] = hashlib.sha256(text.encode()).hexdigest()
    out["linear"] = trajectory.records(text, "linear_residual ")
    out["fields"] = trajectory.records(text, "field_residual ")
    reports = trajectory.records(text, "solver_report ")
    out["action"] = trajectory.records(text, "fsi_action_report ")
    success = (out["execution"]["exit_code"] == 0 and len(reports) == 1 and "status=success" in text
               and "step_retry=" not in text)
    if success:
        step, = reports
        out["solver_report"] = step
        with (work/"pipe.csv").open() as fp:
            row, = csv.DictReader(fp)
        success = (int(row["step"]) == 1 and float(row["time"]) == 1.e-4 and float(row["accepted_dt"]) == 1.e-4
                   and int(step["dofs"]) == 288326 and int(step["ranks"]) == ranks and step["matrix_free"] == "1"
                   and min(float(v) for k, v in row.items() if k.endswith("_j")) > 0
                   and int(step["matrix_free_actions"]) == int(step["matrix_free_overlapped_actions"]) > 0
                   and len(out["action"]) == 1
                   and all(int(out["action"][0][k]) > 0 for k in
                           ("partial_assembly", "simd", "overlap", "prepared_cells", "cached_actions", "simd_batches", "cache_bytes"))
                   and int(step["linear_completed"]) == len(out["linear"]) > 0
                   and int(step["snes_reason"]) > 0 and int(step["ksp_reason"]) > 0
                   and len(out["fields"]) == 4 and {f["name"] for f in out["fields"]} ==
                       {"pressure", "structure", "velocity", "mesh"} and all(f["accepted"] == "1" for f in out["fields"])
                   and len(re.findall(r"Linear solve converged due to \w+ iterations \d+", text)) == len(out["linear"])
                   and all(0 <= float(r["norm"]) <= max(1.e-12, 1.e-8*float(r["rhs_norm"]))
                           for r in out["linear"]))
        out["comparison"] = trajectory.endpoint_metrics((reference, "pipe"), (work, "pipe"), 1, ranks)
        success = success and all(f["passed"] for f in out["comparison"].values())
    out["passed"] = success
    (work/"results.json").write_text(json.dumps(out, indent=2) + "\n")
    if not success:
        raise RuntimeError("Official action qualification incomplete; inspect results.json and trajectory.log")


if __name__ == "__main__":
    main()
