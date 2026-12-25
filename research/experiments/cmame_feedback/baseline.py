"""Only the M0N4 options shared by the three feedback experiments."""
from pathlib import Path

OPTIONS = Path(__file__).resolve().parents[3] / "benchmarks/kernels/fsi_server"


def options(name):
    return dict(line.split() for line in (OPTIONS / name).read_text().splitlines()
                if line.strip())


def spec(grid, code, steps, stage):
    if grid not in ("34", "257") or code != "M0N4" or not 1 <= steps <= 200:
        raise ValueError("Unknown profile or illegal window")
    reuse = "12" if grid == "34" else "480"
    values = options(grid + "-pressure-retained.opts")
    values.update({
        "-nonlinear_pc_max_reuse": reuse,
        "-nonlinear_pc_probe_interval": reuse,
        "-fsi_matnest": "0",
        "-fsi_matnest_report": "true",
        "-eon_outer_report": "true",
        "-nonlinear_correction_report": "true",
        "-fsi_power_audit_step": str(steps),
        "-nonlinear_krylov_history": "4",
        "-nonlinear_inexact_newton": "true",
        "-nonlinear_forcing_guard": "true",
        "-nonlinear_forcing_initial": "0.001",
        "-nonlinear_forcing_max": "0.01",
        "-nonlinear_forcing_gamma": "0.9",
        "-nonlinear_forcing_alpha": "1.5",
        "-nonlinear_forcing_staged": "false",
    })
    if stage in ("diagnostic", "smoke"):
        values["-fsi_matnest_check"] = "true"
    if stage == "diagnostic":
        values["-pc_outer_trace"] = "true"
        values["-eon_icc_timing"] = "true"
    return values
