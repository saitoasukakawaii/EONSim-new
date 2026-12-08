"""Repeat the first 13 official steps with the exact PR #111 binary on the current 8-rank partition."""
import argparse
import json
import math
from pathlib import Path
import sys

from compare import (ATOL_BY_KEY, HISTORY, RTOL, csv_rows, native, ready_grids, vtk)

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "official"))
from audit import entries
import pilot


def audit_baseline(work, token):
    if not __debug__:
        raise RuntimeError("Use Python without -O for numerical checks")
    text = (work / "trajectory.log").read_text()
    assert "status=success" in text and "step_retry=" not in text and "linear_iteration_limit_residual " not in text
    rows = csv_rows(work / "pipe.csv")
    solvers = entries(text, "solver_report")
    fields = entries(text, "field_residual")
    linear = entries(text, "linear_residual")
    assert len(rows) == len(solvers) == 13 and len(fields) == 4*13
    gates = {}
    for i, (r, s) in enumerate(zip(rows, solvers), 1):
        assert int(r["step"]) == int(s["step"]) == i and abs(float(r["time"]) - i*1e-4) <= 1e-14
        assert float(r["accepted_dt"]) == 1e-4 and int(r["time_order"]) == 2
        assert s["protocol_hash"] == token and s["ksp"] == "fgmres" and s["pc"] == "fieldsplit"
        assert int(s["ranks"]) == 8 and int(s["dofs"]) == 288326 and int(s["attempt"]) == 1
        assert float(s["nnz"]) in (20144546, float(format(20144546, ".6g")))
        assert int(s["snes_reason"]) > 0 and s["matrix_free"] == "0"
        group = fields[4*(i-1):4*i]
        assert {f["name"] for f in group} == {"velocity", "mesh", "pressure", "structure"}
        for f in group:
            assert f["accepted"] == "1" and 0 <= float(f["rms"]) <= float(f["limit"])
            assert 0 <= float(f["constraint_max"]) <= float(f["constraint_limit"])
        corrections = [q for q in linear if int(q["step"]) == i]
        assert len(corrections) == int(s["linear_completed"]) == int(s["linear_started"]) == int(r["snes_iterations"])
        ratios = []
        for q in corrections:
            assert q["protocol_hash"] == token and int(q["ksp_reason"]) > 0
            assert float(q["requested_atol"]) == 1e-12 and float(q["requested_rtol"]) == 1e-8 and q["forcing"] == "0"
            ratio = float(q["norm"]) / max(1e-12, 1e-8*float(q["rhs_norm"]))
            assert 0 <= ratio <= 1
            ratios.append(ratio)
        gates[i] = dict(corrections=len(corrections), ksp_iterations=sum(int(q["ksp_iterations"]) for q in corrections),
                        max_original_relative_to_limit=max(ratios), accepted_final_fields=4)
    assert len(linear) == sum(g["corrections"] for g in gates.values())
    return rows, gates


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("baseline", "case", "official-case", "candidate", "mpiexec", "work", "output"):
        p.add_argument("--"+key, type=Path, required=True)
    p.add_argument("--existing", action="store_true", help="audit an existing work directory with its recorded command")
    args = p.parse_args()
    current = args.candidate.resolve()
    work = args.work.resolve()
    receipt = json.loads((current / "result.json").read_text())
    prior = json.loads((HISTORY.parent/"fsi-opt-01-08"/"trajectory"/"results.json").read_text())
    exe = args.baseline.resolve()
    part = current / "part"
    case = args.case.resolve()
    assert pilot.sha(exe) == prior["binary_sha256"]
    assert {name: pilot.sha(case.parent/name) for name in receipt["input_sha256"]} == receipt["input_sha256"]
    assert {f.name: pilot.sha(f) for f in part.iterdir() if f.is_file()} == receipt["partition_sha256"]
    assert receipt["ranks"] == 8 and receipt["requested_steps"] == 80
    options = receipt["options"]
    assert options == pilot.FLAGS
    token = receipt["protocol_sha256"]
    command = [str(args.mpiexec.absolute()), "-n", "8", str(exe), "-case", str(case), "-partition", str(part),
               "-stop_after", "13", "-output", str(work/"pipe.vtu"), "-linear_protocol_hash", token, *options]
    if not args.existing:
        work.mkdir(parents=True, exist_ok=False)
        outcome = pilot.run(command, work / "trajectory.log", int(1.4*2**30))
        (work / "command.json").write_text(json.dumps(dict(command=command, outcome=outcome,
            binary_sha256=prior["binary_sha256"], partition_sha256=receipt["partition_sha256"],
            input_sha256=receipt["input_sha256"]), indent=2)+"\n")
    recorded = json.loads((work / "command.json").read_text())
    assert Path(recorded["command"][0]).resolve() == Path(command[0]).resolve() and recorded["command"][1:] == command[1:]
    assert recorded["outcome"]["exit_code"] == 0 and pilot.sha(work/"trajectory.log") == recorded["outcome"]["stdout_sha256"]
    assert recorded["binary_sha256"] == pilot.sha(exe) and recorded["partition_sha256"] == receipt["partition_sha256"]
    assert recorded["input_sha256"] == receipt["input_sha256"]
    baseline, gates = audit_baseline(work, token)
    candidate = csv_rows(current / "pipe.csv")
    powers = ("evaluation_body_power", "evaluation_interface_power", "evaluation_power_balance")
    matched = []
    for base, opt in zip(baseline, candidate):
        step = int(base["step"])
        path, = HISTORY.glob(f"trajectory/steps/step-{step:03d}-job-*/*.csv")
        direct, = [r for r in csv_rows(path) if int(r["step"]) == step]
        assert step == int(opt["step"]) and abs(float(base["time"]) - float(direct["time"])) <= 1e-14
        a, b, d = (float(r[powers[-1]]) for r in (base, opt, direct))
        limit = ATOL_BY_KEY[powers[-1]] + RTOL*abs(d)
        scale = max(abs(float(r[k])) for r in (base, opt, direct) for k in powers[:2])
        matched.append(dict(step=step, baseline_numerical_gates=gates[step],
            pr111=[float(base[k]) for k in powers], current=[float(opt[k]) for k in powers],
            historical_direct=[float(direct[k]) for k in powers], mixed_screen_limit=limit,
            pr111_direct_pass=abs(a-d)<=limit, current_direct_pass=abs(b-d)<=limit,
            pr111_direct_abs=abs(a-d), current_direct_abs=abs(b-d), current_pr111_abs=abs(b-a),
            pr111_direct_relative_to_exchange=abs(a-d)/scale, current_direct_relative_to_exchange=abs(b-d)/scale))
    assert len(matched) == 13
    inputs = native.Inputs()
    mesh, groups, rows, tri, areas = vtk.load_mesh(inputs, args.official_case)
    fields = [native.native_eon(inputs,mesh,ready_grids(folder,13,8,0.),False)[0] for folder in (work,current)]
    norms = native.error_metrics(fields[0], fields[1], mesh, tri, areas, groups["interface_all"], rows)
    assert all(math.isfinite(v["relative_l2"]) and v["relative_l2"] <= 1e-8 for v in norms.values())
    summary = dict(purpose="Attribution observation, one PR #111 and one current iterative 8-rank realization.",
        baseline_binary_sha256=pilot.sha(exe), baseline_source="3f8bfe9fc2b550f3c3197657c2bbaaa517e12367",
        baseline_hash_receipt="../../fsi-opt-01-08/trajectory/results.json",
        current_binary_sha256=receipt["binary_sha256"], launch_options=options, protocol_hash=token,
        ranks=8, step_dt=1e-4, requested_steps=13, partition_sha256=receipt["partition_sha256"],
        mesh_case_sha256=receipt["input_sha256"], baseline_log_sha256=recorded["outcome"]["stdout_sha256"],
        baseline_csv_sha256=pilot.sha(work/"pipe.csv"), current_csv_sha256=pilot.sha(current/"pipe.csv"),
        power_order=powers, native_fields_step13_relative_l2_threshold=1e-8,
        native_fields_step13=norms, per_step=matched,
        pr111_fixed_screen_exceedances=[r["step"] for r in matched if not r["pr111_direct_pass"]],
        current_fixed_screen_exceedances=[r["step"] for r in matched if not r["current_direct_pass"]])
    args.output.write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
