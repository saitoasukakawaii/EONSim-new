"""Exercise assembled elastic FSI with single-subdomain fallback, BDDC, or adaptive deluxe."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess


def records(text, event):
    for line in text.splitlines():
        if line.startswith(event + " "):
            yield dict(item.split("=", 1) for item in line.split()[1:] if "=" in item)


def check(test, message):
    if not test:
        raise RuntimeError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("work", type=Path, help="new output directory")
    parser.add_argument("--ranks", type=int, default=4, choices=(1, 2, 4, 8))
    args = parser.parse_args()
    out = args.work.resolve()
    out.mkdir(parents=True, exist_ok=False)
    root = Path(__file__).resolve().parents[4]
    n = args.ranks
    env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    base = [str(args.executable.resolve()), "-case", str(root / "cases/fsi/domains/case.yaml"), "-skip_petscrc"]
    if n > 1:
        subprocess.run(base + ["-prepare", "parts", "-parts", str(n)], cwd=out, check=True,
                       env=env, timeout=60)
        base.extend(["-partition", "parts"])
    opt = ("-linear_report -log_format kv -log_phases -options_left -pc_recipe physics "
           "-pc_plan_schur_approx nodal_trace -pc_trace_compact true -ksp_type fgmres "
           "-ksp_pc_side right -ksp_gmres_restart 90 -nonlinear_true_residual true "
           "-ksp_rtol 1e-9 -ksp_atol 1e-18 -fsi_coo true "
           "-fieldsplit_solid_pc_type shell -pc_plan_solid_modes bddc").split()
    inner = "-fieldsplit_solid_inner_"
    if n > 1:
        opt.extend([inner+"pc_bddc_use_faces", "true"])
    if n >= 4:
        for name, value in (("pc_bddc_use_deluxe_scaling", "true"),
                            ("pc_bddc_adaptive_threshold", "10"),
                            ("pc_bddc_adaptive_nmin", "1"),
                            ("pc_bddc_deluxe_zerorows", "true"),
                            ("sub_schurs_mat_solver_type", "mumps"),
                            ("sub_schurs_mat_mumps_icntl_14", "300")):
            opt.extend([inner+name, value])
    if n > 1:
        opt.extend(("-nonlinear_adaptive_pc true -nonlinear_pc_max_reuse 12 "
                    "-nonlinear_pc_probe_interval 12 -nonlinear_pc_iteration_growth 1.5").split())
    if n >= 4:
        opt.extend(("-eon_solid_refresh_interval 2 -eon_pressure_refresh_interval 3 "
                    "-eon_ale_refresh_interval 4 -eon_pressure_delta_rank 2 "
                    "-eon_refresh_report true -eon_pressure_max_age 6").split())
    with (out/"solver.log").open("w") as f:
        subprocess.run(["mpiexec", "-n", str(n), *base, "-output", "sol.vtu", *opt], env=env, cwd=out,
                       stdout=f, stderr=subprocess.STDOUT, check=True, timeout=90)
    text = (out/"solver.log").read_text(errors="replace")
    totals = list(records(text, "phase_total"))
    check(len(totals) == 1 and totals[0]["steps"] == "5" and totals[0]["rejected"] == "0"
          and "status=success" in text, "incomplete FSI run")
    for line in text.splitlines():
        if "Option left:" in line and "source: code" not in line:
            # Ranks with zero interior dofs do not factor a local Schur block.
            check(inner+"sub_schurs_mat_mumps_icntl_14" in line, line)
            print("rank-local option not consumed:", line)
    solids = list(records(text, "solid_bddc"))
    check(solids and all(q["method"] == ("bddc" if n > 1 else "jacobi_single_subdomain")
                         and float(q["reconstruction"]) <= 1e-11 and math.isfinite(float(q["proxy_change"]))
                         for q in solids), "MATIS check or method failed")
    residuals = list(records(text, "linear_residual"))
    check(residuals and all(float(q["norm"]) <= max(1.e-18, 1.e-9 * float(q["rhs_norm"]))
                            for q in residuals), "physical true residual gate failed")
    events = list(records(text, "selective_refresh"))
    if n >= 4:
        check({"solid", "ale", "delta"} <= {q["kind"] for q in events}, "missing independent refresh")
    summary = dict(ranks=n, corrections=len(residuals), generations=len(solids),
                   max_reconstruction=max(float(q["reconstruction"]) for q in solids),
                   max_proxy_change=max(float(q["proxy_change"]) for q in solids), events=events)
    (out/"bddc.json").write_text(json.dumps(summary, indent=2)+"\n")
    print(n, len(residuals), len(solids), summary["max_reconstruction"], summary["max_proxy_change"])


if __name__ == "__main__":
    main()
