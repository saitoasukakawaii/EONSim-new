"""Audit a fixed prefix or complete local pipe trajectory from observed solver and endpoint records."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re

FIELDS = {"velocity", "pressure", "structure", "mesh"}


def entries(text, prefix):
    return [dict(re.findall(r"(\w+)=([^\s]+)", line)) for line in text.splitlines() if line.startswith(prefix+" ")]


def write_csv(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def audit(work, output, count, require_success, tuned=False):
    if not __debug__:
        raise RuntimeError("Run without Python -O so numerical checks execute")
    log = (work/"trajectory.log").read_bytes()
    text = log.decode()
    if require_success:
        assert "status=success" in text
    assert "step_retry=" not in text
    timings = entries(text, "fsi_step_timing")
    count = count or len(timings)
    assert count > 0 and len(timings) >= count
    steps, field_rows, corrections = [], [], []
    reports = entries(text, "solver_report")
    fields = entries(text, "field_residual")
    linear = entries(text, "linear_residual")
    failed = entries(text,"linear_iteration_limit_residual")
    if not tuned:
        assert not failed
    with (work/"pipe.csv").open() as f:
        accepted = list(csv.DictReader(f))
    assert min(len(accepted), len(reports), len(fields)//4) >= count
    token = reports[0]["protocol_hash"]
    nranks = int(reports[0]["ranks"])
    if require_success:
        assert count == len(timings) == len(reports) == len(accepted) == len(fields)//4
        assert len(fields) == count*4 and len(linear)+len(failed) == sum(int(report["linear_completed"]) for report in reports)
    for i in range(count):
        step = i+1
        row, report, timing = accepted[i], reports[i], timings[i]
        assert step == int(row["step"]) == int(report["step"]) == int(timing["step"])
        # The final endpoint clips the prescribed dt to the exact remaining
        # horizon. Verify that actual binary64 increment, including its roundoff.
        previous_time = 0. if i == 0 else float(accepted[i-1]["time"])
        expected_dt = min(1.e-4, 0.008 - previous_time)
        assert int(row["time_order"]) == 2 and float(row["accepted_dt"]) == expected_dt
        assert math.isclose(float(row["time"]),step*1e-4,rel_tol=1e-13)
        assert math.isclose(float(row["evaluation_time"]),(i+2/3)*1e-4,rel_tol=1e-13)
        jacobians = {k: float(v) for k,v in row.items() if k.endswith("_j")}
        assert len(jacobians) == 4 and min(jacobians.values()) > 0
        assert int(report["ranks"]) == nranks and int(report["dofs"]) == 288326
        # Older PETSc MatInfo reports print six significant digits before first endpoint output.
        assert float(report["nnz"]) in (20144546, float(format(20144546,".6g")))
        assert int(report["snes_reason"]) > 0 and report["ksp"] == "fgmres" and report["pc"] == "fieldsplit"
        assert report["matrix_free"] == "0" and report["protocol_hash"] == token and int(report["attempt"]) == 1
        step_fields = fields[4*i:4*step]
        assert {f["name"] for f in step_fields} == FIELDS
        for field in step_fields:
            assert field["accepted"] == "1" and float(field["rms"]) <= float(field["limit"])
            assert float(field["constraint_max"]) <= float(field["constraint_limit"])
            field_rows.append({"step":step, **{k:field[k] for k in
                ("name","equation_rows","constraint_rows","rms","limit","constraint_max","constraint_limit")}})
        solves = [r for r in linear if int(r["step"]) == step]
        rejected = [r for r in failed if int(r["step"]) == step]
        assert len(rejected) == int(report["pc_rebuild_retries"]) <= 1
        assert len(solves)+len(rejected) == int(report["linear_completed"]) == int(report["linear_started"])
        assert len(solves) == int(row["snes_iterations"]) > 0
        attempts = sorted(solves+rejected, key=lambda r:int(r["solve"]))
        iterations = [int(r["ksp_iterations"]) for r in attempts]
        assert sum(iterations) == int(report["linear_iterations"])
        pc_attempt, newton = 1, 1
        for j,r in enumerate(attempts,1):
            assert r["protocol_hash"] == token and int(r["attempt"]) == 1
            assert int(r["pc_attempt"]) == pc_attempt and int(r["newton"]) == newton and int(r["solve"]) == j
            assert r["forcing"] == "0" and (tuned or r["nonzero_guess"] == "0")
            assert float(r["requested_atol"]) == 1e-12 and float(r["requested_rtol"]) == 1e-8
            gate = max(1e-12,1e-8*float(r["rhs_norm"]))
            assert float(r["limit"]) == gate
            if int(r["ksp_reason"]) > 0:
                assert int(r["ksp_reason"]) != 4  # KSP_CONVERGED_ITS is a user-selected count stop.
                assert 0 <= int(r["ksp_iterations"]) <= 100 and 0 <= float(r["norm"]) <= gate
                newton += 1
            else:
                # Only a recorded iteration-limit failure may be retried once
                # with fresh P. Never count its rejected correction as accepted.
                assert tuned and int(r["ksp_reason"]) == -3 and int(r["ksp_iterations"]) == 100
                assert float(r["norm"]) > gate and pc_attempt == 1 and j < len(attempts)
                assert r["rhs_norm"] == attempts[j]["rhs_norm"]
                pc_attempt, newton = 2, 1
            corrections.append({k:r[k] for k in ("step","pc_attempt","newton","ksp_reason","ksp_iterations",
                                                  "norm","rhs_norm","limit","linear_seconds")})
        steps.append({"step":step, "time":row["time"], "newton":len(solves), "ksp_iterations":sum(iterations),
                      "step_seconds":timing["step_seconds"], "nonlinear_seconds":timing["nonlinear_seconds"],
                      "prepare_seconds":timing["prepare_seconds"], "before_attempt_seconds":timing["before_attempt_seconds"],
                      "observe_commit_seconds":timing["observe_commit_seconds"], "checkpoint_seconds":timing["checkpoint_seconds"],
                      "output_report_seconds":timing["output_report_seconds"], "assembly_seconds":report["assembly_seconds"],
                      "schur_setup_seconds":report["schur_setup_seconds"], "linear_seconds":report["linear_seconds"],
                      "peak_rss_max_bytes":report["peak_rss_max_bytes"], "peak_rss_sum_bytes":report["peak_rss_sum_bytes"],
                      **{k:report[k] for k in ("recycle_projections","recycle_dot_batches","recycle_dot_products",
                          "recycle_vector_creations","pc_matrix_probes","pc_deferred_probes","pc_reuses",
                          "pc_refreshes","pc_rebuild_retries")},
                      **jacobians})
    output.mkdir(parents=True,exist_ok=True)
    for name, rows in (("steps",steps),("corrections",corrections),("fields",field_rows)):
        write_csv(output/(name+".csv"),rows)
    passed = [r for r in corrections if int(r["ksp_reason"]) > 0]
    summary = {"completed_requested_run":require_success,"audited_steps":count,"ranks":nranks,
               "protocol_sha256":token,"evidence_log_sha256":hashlib.sha256(log).hexdigest(),
               "endpoint_csv_sha256":hashlib.sha256((work/"pipe.csv").read_bytes()).hexdigest(),
               "dofs":int(reports[0]["dofs"]),"reported_nnz":sorted({r["nnz"] for r in reports[:count]}),
               "failed_ksp_attempts":len(corrections)-len(passed),"newton_corrections":len(passed),"field_checks":len(field_rows),
               "total_ksp_iterations":sum(int(r["ksp_iterations"]) for r in corrections),
               "per_correction_ksp_range":[min(int(r["ksp_iterations"]) for r in passed),
                                            max(int(r["ksp_iterations"]) for r in passed)],
               "worst_original_residual_to_gate":max(float(r["norm"])/float(r["limit"]) for r in passed),
               "accepted_loop_seconds":sum(float(r["step_seconds"]) for r in steps),
               "peak_rank_rss_bytes":int(max(float(r["peak_rss_max_bytes"]) for r in steps)),
               "max_sum_rank_peaks_bytes":int(max(float(r["peak_rss_sum_bytes"]) for r in steps)),
               "note":"Per-rank peaks can occur at different times. Nested phase times can overlap."}
    summary["policy_counts"]={k:sum(int(s[k]) for s in steps) for k in
        ("recycle_projections","recycle_dot_batches","recycle_dot_products","recycle_vector_creations",
         "pc_matrix_probes","pc_deferred_probes","pc_reuses","pc_refreshes","pc_rebuild_retries")}
    if tuned:
        assert summary["policy_counts"]["recycle_projections"] > 0 and summary["policy_counts"]["pc_deferred_probes"] > 0
    (output/"audit.json").write_text(json.dumps(summary, indent=2)+"\n")
    return summary


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--steps",type=int)
    parser.add_argument("--require-success",action="store_true")
    parser.add_argument("--tuned",action="store_true")
    args=parser.parse_args()
    print(json.dumps(audit(args.work,args.output,args.steps,args.require_success,args.tuned)))
