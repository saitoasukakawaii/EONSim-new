"""Rotate CPU and CUDA runs on one VMS tube. Use --schur to isolate PC migration."""
import argparse
from contextlib import nullcontext
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys
import tempfile

from benchmark_gpu import ROOT, run_measured
from benchmark_gpu_fsi_fields import check_balance, compare_fields, compare_history

sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "cases/fsi"))
from generate_tube import generate
from verify_gpu_solver import compare, require, rows

MODES = {"cpu": [], "assembly": ["-fsi_gpu_assembly"], "solve": ["-eon_gpu"],
         "both": ["-fsi_gpu_assembly", "-eon_gpu"]}
SCHUR_MODES = {"cpu": [], "host_pc": MODES["both"], "device_pc": [*MODES["both"], "-eon_gpu_schur"]}


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024*1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def schur_summary(rounds, medians):
    """Use ratios of medians for the headline, retaining each round and its order."""
    result = {}
    for mode in medians:
        runs = [r[mode] for r in rounds]
        wall = [r["wall_s"] for r in runs]
        entry = dict(wall_range_s=[min(wall), max(wall)], max_rss_bytes=max(r["max_rss_bytes"] for r in runs)
                     if runs[0]["max_rss_bytes"] is not None else None,
                     max_linear_fraction=max(r["max_linear_fraction"] for r in runs))
        if mode != "cpu":
            entry["speedup_from_cpu"] = {
                key: medians["cpu"][key]/medians[mode][key] if medians[mode][key] else None
                for key in ("wall_s", "nonlinear_s", "linear_s")}
            entry["max_abs"] = max(r["max_abs"] for r in runs)
            entry["max_history_error"] = max(max(r["history_errors"].values()) for r in runs)
            entry["max_relative_l2"] = max((v["relative_l2"] for r in runs for series in r["fields"].values()
                                             for v in series if v["relative_l2"] is not None), default=None)
        if mode in ("cpu", "host_pc"):
            entry["speedup_to_device_pc"] = {
                key: medians[mode][key]/medians["device_pc"][key] if medians["device_pc"][key] else None
                for key in ("wall_s", "nonlinear_s", "linear_s")}
        result[mode] = entry
    return result


def run_case(exe, case, output, log, options, cpu_cgs2, count=2, binary=False, restart=100, limit=500, dt=.002):
    flags = ["-case", case, "-output", output, "-stop_after", str(count), "-fsi_coo", "-fsi_assembly_report",
             "-fsi_step_timing", "-schur_pc", "-schur_local_ilu", "-schur_fsi_sweep", "-log_format", "kv",
             "-linear_report", "-nonlinear_true_residual", "-ksp_type", "fgmres", "-ksp_gmres_restart", str(restart),
             "-ksp_rtol", "1e-9", "-ksp_atol", "1e-13", "-ksp_max_it", str(limit)]
    device = "-eon_gpu" in options
    schur = "-eon_gpu_schur" in options
    if binary:
        flags.extend(["-vtu_format", "binary"])
    if not device and cpu_cgs2:
        # PETSc's default classical Gram-Schmidt is single-pass. The CUDA
        # implementation always makes a second pass over the basis.
        flags.extend(["-ksp_gmres_cgs_refinement_type", "refine_always"])
    if options:
        flags.extend([*options, "-eon_gpu_report"])
    started = datetime.now(timezone.utc).isoformat()
    text, elapsed, peak = run_measured([exe, *flags], log)
    steps = rows(text, "fsi_step=")
    timing = rows(text, "fsi_step_timing ")
    reports = rows(text, "solver_report ")
    solves = rows(text, "gpu_solve ")
    volumes = rows(text, "gpu_fsi_volume ")
    pcs = rows(text, "gpu_schur ")
    residuals = rows(text, "linear_residual ")
    require("status=success" in text and len(steps) == len(timing) == len(reports) == count,
            f"Incomplete FSI history in {log}")
    require([int(r["fsi_step"]) for r in steps] == list(range(1, count+1))
            and all(float(r["accepted_dt"]) == dt and abs(float(r["time"])-int(r["fsi_step"])*dt) < 1.e-14
                    for r in steps), f"Step change or retry in {log}")
    require(len(residuals) == sum(int(r["linear_completed"]) for r in reports) > 0
            and all(math.isfinite(float(r["rhs_norm"])) and
                    0 <= float(r["norm"]) <= max(1.e-13, 1.e-9*float(r["rhs_norm"])) for r in residuals),
            f"Missing or failed original-equation residual in {log}")
    require(all(int(r["true_residual_checks"]) >= int(r["linear_completed"]) > 0 for r in reports),
            f"Missing true residual check in {log}")
    require(all(float(r["endpoint_min_fluid_j"]) > 0 and float(r["endpoint_min_solid_j"]) > 0
                and math.isfinite(float(r["stage_fluid_force"]))
                and abs(float(r["stage_body_balance"])) < 1.e-9 and abs(float(r["stage_power_balance"])) < 1.e-9
                and math.isfinite(float(r["residual"])) for r in steps), f"FSI balance or geometry in {log}")
    require(bool(solves) == device and bool(volumes) == ("-fsi_gpu_assembly" in options),
            f"Missing or unexpected CUDA phase in {log}")
    if volumes:
        require({int(r["tangent"]) for r in volumes} == {0, 1}
                and all(int(r["launches"]) > 0 and int(r["cells"]) > 0 for r in volumes),
                f"Missing volume residual or tangent in {log}")
    iterations = [int(r["linear_iterations"]) for r in reports]
    if device:
        require(all(r["pc_path"] == ("schur" if schur else "host") and r["pc"] == "fieldsplit"
                    and int(r["reason"]) > 0 and int(r["iterations"]) == int(r["pc_calls"])
                    and int(r["host_pc_bytes"]) == (0 if schur else 16*int(r["rows"])*int(r["pc_calls"]))
                    and r["method"] == "fgmres" and int(r["restart"]) == restart for r in solves)
                and sum(int(r["iterations"]) for r in solves) == sum(iterations),
                f"GPU Schur iteration accounting in {log}")
    require(len(pcs) == (len(solves) if schur else 0) and all(
        r["flow"] == "full" and r["pressure"] == "selfp_gamg" and r["vector_pc"] == "local_ilu"
        and int(r["calls"]) == int(k["iterations"]) and int(r["graph_replays"]) == max(0, int(r["calls"])-1)
        and sum(int(r[field+"_rows"]) for field in ("velocity", "pressure", "mesh", "structure")) == int(k["rows"])
        and float(r["check_relative"]) < 0 and int(r["halo_bytes"]) == 0
        and int(r["apply_h2d_bytes"]) == int(r["apply_d2h_bytes"]) == 0
        and float(r["apply_s"]) > 0 and int(r["buffer_bytes"]) > 0 for r, k in zip(pcs, solves)),
        f"Missing or instrumented device Schur action in {log}")
    return dict(started_utc=started, wall_s=elapsed, max_rss_bytes=peak,
                nonlinear_s=sum(float(r["nonlinear_seconds"]) for r in timing),
                dofs=int(reports[0]["dofs"]), nnz=int(reports[0]["nnz"]), linear_iterations=iterations,
                newton_iterations=[int(r["snes_iterations"]) for r in steps],
                true_checks=[int(r["true_residual_checks"]) for r in reports],
                accepted_dt=[float(r["accepted_dt"]) for r in steps],
                max_body_balance=max(abs(float(r["stage_body_balance"])) for r in steps),
                max_power_balance=max(abs(float(r["stage_power_balance"])) for r in steps),
                min_j=min(float(r["endpoint_min_"+field+"_j"]) for r in steps for field in ("solid", "fluid")),
                step_residual=[float(r["residual"]) for r in steps],
                step_force=[float(r["stage_fluid_force"]) for r in steps],
                max_linear_fraction=max(float(r["norm"])/max(1.e-13, 1.e-9*float(r["rhs_norm"])) for r in residuals),
                linear_s=sum(float(r["linear_seconds"]) for r in reports),
                assembly_s=sum(float(r["assembly_seconds"]) for r in reports),
                pc_calls=sum(int(r["pc_calls"]) for r in solves),
                device_pc_s=sum(float(r["apply_s"]) for r in pcs),
                device_pc_setup_s=sum(float(r["setup_s"]) for r in pcs),
                device_pc_setup_bytes=sum(int(r["setup_h2d_bytes"]) for r in pcs),
                device_pc_apply_bytes=sum(int(r["apply_h2d_bytes"])+int(r["apply_d2h_bytes"]) for r in pcs),
                graph_replays=sum(int(r["graph_replays"]) for r in pcs),
                device_pc_buffer_bytes=max((int(r["buffer_bytes"]) for r in pcs), default=0),
                solver_h2d_bytes=sum(int(r["h2d_bytes"]) for r in solves),
                solver_d2h_bytes=sum(int(r["d2h_bytes"]) for r in solves),
                host_pc_bytes=sum(int(r["host_pc_bytes"]) for r in solves),
                host_pc_s=sum(float(r["host_pc_s"]) for r in solves),
                solver_buffer_bytes=max((int(r["buffer_bytes"]) for r in solves), default=0),
                volume_buffer_bytes=max((int(r["buffer_bytes"]) for r in volumes), default=0),
                volume_transfer_bytes=sum(int(r["h2d_bytes"])+int(r["d2h_bytes"]) for r in volumes))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", type=Path, help="Separate CPU build, defaults to the GPU binary in CPU mode")
    parser.add_argument("--gpu", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True, help="New directory for the mesh, logs and report")
    parser.add_argument("--sectors", type=int, default=24)
    parser.add_argument("--radial", type=int, default=4)
    parser.add_argument("--axial", type=int, default=12)
    parser.add_argument("--wall-layers", type=int, default=1)
    parser.add_argument("--curved", action="store_true",
                        help="Use the generated 75 degree bend with a compliant RCR outlet and one solid layer")
    parser.add_argument("--steps", type=int, default=2)
    parser.add_argument("--restart", type=int, default=100, help="Same FGMRES basis length in every run")
    parser.add_argument("--max-it", type=int, default=500, help="Same per-solve iteration cap in every run")
    parser.add_argument("--schur", action="store_true",
                        help="Compare CPU vs CUDA with host or device Schur using binary VTU for every run")
    parser.add_argument("--include-cpu-assembly", action="store_true",
                        help="Also run device Schur with the original CPU volume assembly (requires --schur)")
    parser.add_argument("--rounds", type=int, default=4, help="Rotate the starting mode each round")
    parser.add_argument("--keep-fields", action="store_true", help="Keep all per-step and final VTUs per round")
    parser.add_argument("--native-orthogonalization", action="store_true",
                        help="Use PETSc's default single-pass FGMRES in the two CPU Krylov runs")
    args = parser.parse_args()
    if args.rounds < 1:
        parser.error("Expected at least one round")
    if args.include_cpu_assembly and not args.schur:
        parser.error("--include-cpu-assembly requires --schur")
    if args.curved and args.wall_layers != 1:
        parser.error("The curved generator uses one wall layer")
    if not 1 <= args.steps <= 20:
        parser.error("Expected 1..20 steps")
    if not 1 <= args.restart <= 512 or args.max_it < 1:
        parser.error("Expected restart 1..512 and a positive iteration cap")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    if args.curved:
        from generate_curved import generate as curved
        curved(work, sectors=args.sectors, radial=args.radial, axial=args.axial)
    else:
        generate(work, sectors=args.sectors, radial=args.radial, axial=args.axial, wall_layers=args.wall_layers)
    config = json.loads((work / "case.json").read_text())
    config["fsi"].pop("stabilization_tau")
    config["fsi"].update(stabilization_model="svfsi_vms", mesh_elasticity_poisson=0.3, output_interval=1)
    dt = config["fsi"]["dt"]
    case = work / "svfsi_vms.json"
    case.write_text(json.dumps(config, indent=2))
    cgs2 = not args.native_orthogonalization
    arms = dict(SCHUR_MODES if args.schur else MODES)
    if args.include_cpu_assembly:
        arms["device_pc_cpu_assembly"] = ["-eon_gpu", "-eon_gpu_schur"]
    hashes = dict(cpu=digest(args.cpu or args.gpu), gpu=digest(args.gpu),
                  case=digest(case), fluid=digest(work / "fluid.msh"), solid=digest(work / "solid.msh"))
    modes = list(arms)
    rounds = []
    for k in range(args.rounds):
        result = {}
        directory = nullcontext(work / f"round-{k+1}") if args.keep_fields else tempfile.TemporaryDirectory(dir=work)
        with directory as temporary:
            folder = Path(temporary)
            if args.keep_fields:
                folder.mkdir()
            for name in modes:
                exe = args.cpu if name == "cpu" and args.cpu else args.gpu
                log = work / f"{name}-{k+1}.log"
                result[name] = run_case(exe.resolve(), case, folder / f"{name}.vtu", log, arms[name], cgs2,
                                        args.steps, args.schur, args.restart, args.max_it, dt)
                if args.schur:
                    outlet = config["fsi"]["domains"].get("rcr_outlet")
                    result[name]["max_stage_residuals"] = check_balance(folder / f"{name}.csv", args.steps, outlet)
                print(k+1, name, f"wall_s={result[name]['wall_s']:.6g}", result[name]["linear_iterations"], flush=True)
            for name in (m for m in modes if m != "cpu"):
                require(all(result[name][key] == result["cpu"][key] for key in ("dofs", "nnz", "accepted_dt")),
                        f"Different system or time history in {name}")
                force = max(abs(u-v) for u, v in zip(result[name]["step_force"], result["cpu"]["step_force"]))
                require(force <= 2.e-9, f"Different force history in {name}")
                result[name]["max_force_difference"] = force
                if args.schur:
                    fields = compare_fields(folder / "cpu.vtu", folder / f"{name}.vtu", args.steps)
                    result[name]["fields"] = fields
                    result[name]["history_errors"] = compare_history(folder / "cpu.csv", folder / f"{name}.csv",
                                                                     args.steps)
                    if args.curved:
                        history = result[name]["history_errors"]
                        require(any("stage_rcr_pressure" in k for k in history)
                                and any("endpoint_capacitor_pressure" in k for k in history),
                                "Missing RCR pressure comparison")
                    result[name]["max_abs"] = max(v["max_abs"] for data in fields.values() for v in data)
                else:
                    suffixes = ["", *(f"_step{i}" for i in range(1, args.steps+1))]
                    result[name]["max_abs"] = max(compare(folder / f"cpu{s}{d}.vtu", folder / f"{name}{s}{d}.vtu",
                                                          2.e-9) for s in suffixes for d in ("", "_solid"))
        rounds.append(result)
        modes = modes[1:] + modes[:1]
        medians = {mode: {key: statistics.median(r[mode][key] for r in rounds)
                          for key in ("wall_s", "nonlinear_s", "linear_s", "assembly_s", "host_pc_s",
                                      "device_pc_s", "device_pc_setup_s")} for mode in arms}
        report = dict(rounds=rounds, median=medians, requested_rounds=args.rounds, cpu_cgs2=cgs2,
                      geometry=json.loads((work / "geometry.json").read_text()), steps=args.steps, schur=args.schur,
                      restart=args.restart, max_it=args.max_it, rtol=1.e-9, atol=1.e-13,
                      dt=dt, curved=args.curved, keep_fields=args.keep_fields,
                      include_cpu_assembly=args.include_cpu_assembly, sha256=hashes,
                      executables=dict(cpu=str(args.cpu or args.gpu), gpu=str(args.gpu)))
        if args.schur:
            report["comparison"] = schur_summary(rounds, medians)
        (work / "summary.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(medians))
    if args.schur:
        print(json.dumps(report["comparison"]))


if __name__ == "__main__":
    main()
