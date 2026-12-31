"""Exercise the real PETSc Schur tree and its on-device action, with and without MPI."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from verify_gpu_solver import compare, require, rows

CASES = Path(__file__).resolve().parents[1] / "cases"
sys.path.insert(0, str(CASES.parent / "benchmarks/solvers"))
from benchmark_gpu_fsi_fields import compare_fields, compare_history

GPU = ["-eon_gpu", "-eon_gpu_report", "-eon_gpu_schur", "-eon_gpu_schur_check"]
SCHUR = ["-schur_pc", "-schur_local_ilu", "-linear_report", "-nonlinear_true_residual",
         "-ksp_type", "fgmres", "-ksp_gmres_restart", "100"]
CPU = ["-ksp_gmres_cgs_refinement_type", "refine_always"]


def check_action(text, ranks, elastic, sweep, local_ilu=True, rigid=False):
    events = rows(text, "gpu_solve ")
    blocks = rows(text, "gpu_schur ")
    checks = rows(text, "gpu_schur_check ")
    components = rows(text, "gpu_schur_field_check ")
    reports = rows(text, "solver_report ")
    linear = rows(text, "linear_residual ")
    require(len(blocks) == len(events) == ranks*len(checks) == ranks*len(components) > 0,
            "Missing CPU/device Schur probe or GPU application")
    require(len(linear) == len(checks) and reports and all(int(r["true_residual_checks"]) > 0 for r in reports),
            "Missing true residual acceptance")
    require(all(float(r["norm"]) <= max(1.e-13, 1.e-9*float(r["rhs_norm"])) for r in linear),
            "Original equation failed")
    worst = max(float(r["relative"]) for r in checks)
    fields = [float(r[k]) for r in components for k in ("velocity", "pressure", "mesh", "structure", "rigid")]
    require(all(0 <= e <= 1.e-8 for e in fields) and 0 <= worst <= 1.e-8, "PETSc/CUDA PC disagreement")
    require({int(r["rank"]) for r in events} == set(range(ranks)), "Absent GPU rank")
    for rank in range(ranks):
        local = [r for r in blocks if int(r["rank"]) == rank]
        solves = [r for r in events if int(r["rank"]) == rank]
        require(len(local) == len(solves) == len(checks), "Incomplete per-rank history")
        for pc, solve in zip(local, solves):
            require(solve["method"] == "fgmres" and solve["pc"] == "fieldsplit" and solve["pc_path"] == "schur"
                    and int(solve["reason"]) > 0 and int(solve["host_pc_bytes"]) == 0
                    and float(solve["host_pc_s"]) == 0 and int(solve["iterations"]) == int(solve["pc_calls"])
                    and int(pc["calls"]) == int(solve["pc_calls"])+1, "Unexpected host PC or iteration count")
            require(pc["flow"] == "full" and pc["pressure"] == "selfp_gamg" and int(pc["levels"]) >= 1
                    and 1 <= int(pc["coarse_rows"]) <= 128 and int(pc["buffer_bytes"]) > 0
                    and math.isfinite(float(pc["check_relative"])) and 0 <= float(pc["check_relative"]) <= 1.e-8
                    and int(pc["graph_replays"]) == (int(pc["calls"])-1 if ranks == 1 else 0),
                    "Unexpected Schur factorization, graph or transfer")
            require(sum(int(pc[f"{k}_rows"]) for k in ("velocity", "pressure", "mesh", "structure", "rigid"))
                    == int(solve["rows"]), "Missing or duplicated field")
            require(int(pc["apply_h2d_bytes"])+int(pc["apply_d2h_bytes"]) == int(pc["halo_bytes"])
                    <= int(solve["halo_bytes"]), "Transfer outside the permitted Schur halo")
            require(pc["vector_pc"] == ("local_ilu" if local_ilu else "gamg"), "Wrong vector preconditioner")
            for field in (("velocity", "mesh", "structure") if elastic else ("velocity",)):
                require((int(pc[field+"_mg_levels"]) > 0) == (not local_ilu), f"{field} V-cycle missing")
            if rigid:
                require(int(pc["structure_rows"]) == 0, "Unexpected elastic field in rigid FSI")
            elif not elastic:
                require(int(pc["structure_rows"]) == int(pc["mesh_rows"]) == 0, "Spurious FSI field")
            if ranks == 1:
                require(int(pc["halo_bytes"]) == 0, "Unexpected halo")
    require(sum(int(pc["rigid_rows"]) for pc in blocks) == (len(checks) if rigid else 0),
            "Rigid coordinate is missing or duplicated")
    if ranks > 1:
        require(sum(int(r["halo_bytes"]) for r in blocks) > 0, "No Schur halos")
        if sweep:
            require(sum(int(r["overlap_rows"]) for r in blocks) > 0, "Missing structural ASM overlap")
    return worst, max(fields)


def verify(args, work):
    def run(case, output, flags=(), ranks=1, error=None):
        command = [args.executable, "-case", case, "-log_format", "kv", "-output", output, *flags]
        if ranks > 1:
            command = [args.mpiexec, "-n", str(ranks), *command]
        done = subprocess.run(command, cwd=work, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              timeout=600 if args.extended else 140)
        log = done.stdout
        if error:
            require(done.returncode and error in log and "status=success" not in log and not output.exists(),
                    f"Unexpected result for {command}, expected {error}: {log[-1600:]}")
        else:
            require(not done.returncode and "status=success" in log, f"{command} failed: {log[-2800:]}")
        return log

    elastic = CASES / "fsi/elastic.yaml"
    invalid = work / "invalid.vtu"
    run(elastic, invalid, ["-eon_gpu_schur"], error="requires -eon_gpu")
    run(elastic, invalid, ["-eon_gpu_schur_check"], error="requires -eon_gpu_schur")
    if not args.cuda:
        run(elastic, invalid, [*GPU, *SCHUR], error="EONSIM_ENABLE_CUDA=ON")
        print("CPU-only build rejects GPU Schur requests")
        return
    run(CASES / "poisson/case.yaml", invalid, GPU, error="requires monolithic fluid or FSI")
    run(elastic, invalid, GPU, error="and -schur_pc")
    run(elastic, invalid, [*GPU, *SCHUR, "-fieldsplit_flow_pc_fieldsplit_schur_fact_type", "lower"],
        error="does not support PC override")
    run(elastic, invalid, [*GPU, *SCHUR, "-fieldsplit_flow_fieldsplit_pressure_mg_coarse_pc_jacobi_type", "rowmax"],
        error="does not support PC override")
    for flag, value in [("-snes_lag_preconditioner", "2"), ("-nonlinear_adaptive_pc", "true")]:
        run(elastic, invalid, [*GPU, *SCHUR, flag, value], error="without lag or adaptive reuse")

    if args.spmv:
        for c, sigma, share in ((32, 256, True), (7, 1, True), (16, 57, True),
                                (8, 128, True), (256, 256, True), (32, 256, False)):
            result = subprocess.run([args.spmv.resolve(), "-eon_gpu", "-eon_gpu_sell", "-eon_gpu_sell_c", str(c),
                                     "-eon_gpu_sell_sigma", str(sigma), "-eon_gpu_sell_share_columns",
                                     str(share).lower()], text=True, capture_output=True, timeout=90)
            checks = rows(result.stdout, "spmv_check ")
            mixed = [r for r in checks if r["format"] == "sell_c_sigma" and int(r["columns"]) == 131072]
            require(result.returncode == 0 and len(checks) == 12 and len(mixed) == 3 and all(
                    0 < int(r["narrow_slots"]) < int(r["column_slots"]) and int(r["column_bytes"]) < 4*int(r["slots"])
                    and int(r["share_columns"]) == share and (not share or c < 16 or int(r["shared_blocks"]) == 1)
                    for r in mixed) and all(
                    float(r["relative_inf"]) < 1.e-11 and float(r["selected_relative_inf"]) < 1.e-11 for r in checks),
                    f"CSR/SELL operator test failed: {result.stdout} {result.stderr}")
            print(f"sell rectangular c={c} sigma={sigma} share={share} refresh=ok max_relative_inf="
                  f"{max(float(r['relative_inf']) for r in checks):.6g}", flush=True)

    tube = work / "tube"
    subprocess.run([sys.executable, CASES / "fsi/generate_tube.py", "--output", tube,
                    "--sectors", "12", "--radial", "4", "--axial", "9"], check=True)
    config = json.loads((tube / "case.json").read_text())
    config["fsi"].pop("stabilization_tau")
    config["fsi"].update(stabilization_model="svfsi_vms", mesh_elasticity_poisson=.3)
    case = tube / "vms.json"
    case.write_text(json.dumps(config))
    # The two-domain fixture eliminates different vector components, so a
    # backend assuming three unconditionally consecutive rows is invalid.
    jobs = [("fluid", CASES / "fluid/transient.yaml", 1, 1),
            ("gamg", elastic, 1, 2), ("rigid", CASES / "fsi/rigid.yaml", 1, 2),
            ("ragged", CASES / "fsi/domains/case.yaml", 1, 1),
            ("vms", case, 1, 2), ("vms_mpi", case, 2, 1),
            ("vms_sell", case, 1, 2), ("vms_sell_mpi", case, 2, 1)]
    if args.extended:
        mixed = work / "mixed"
        subprocess.run([sys.executable, CASES / "fsi/generate_mixed_tube.py", "--output", mixed,
                        "--kind", "hybrid", "--wall", "3", "--steps", "2"], check=True)
        jobs = [("vms_mpi4", case, 4, 2), ("vms_restart", case, 2, 2), ("vms_bjacobi", case, 2, 1),
                ("vms_hybrid", mixed / "case.json", 1, 2), ("vms_hybrid_mpi", mixed / "case.json", 2, 2),
                ("gamg", elastic, 2, 1), ("rigid", CASES / "fsi/rigid.yaml", 2, 1)]
    for name, path, ranks, steps in jobs:
        is_fsi = name != "fluid"
        vms = name.startswith("vms")
        sweep = vms and name != "vms_bjacobi"
        root = work / name
        root.mkdir()
        flags = [*SCHUR, "-stop_after", str(steps)]
        if name == "gamg":
            flags.remove("-schur_local_ilu")
        if is_fsi:
            flags.append("-fsi_coo")
        if sweep:
            flags.append("-schur_fsi_sweep")
        if name in ("vms", "vms_sell"):
            flags.extend(["-vtu_format", "binary"])
        if ranks > 1:
            parts = root / "parts"
            subprocess.run([args.executable, "-case", path, "-prepare", parts, "-parts", str(ranks)],
                           cwd=work, check=True, timeout=45)
            flags.extend(["-partition", parts])
        ref = run(path, root / "cpu.vtu", [*flags, *CPU], ranks)
        cuda = [*GPU, *(["-fsi_gpu_assembly"] if vms else [])]
        sliced = args.sell or name.startswith("vms_sell")
        c, sigma = (16, 57) if ranks > 1 else (32, 256)
        if sliced:
            cuda.append("-eon_gpu_sell")
            if ranks > 1:
                cuda.extend(["-eon_gpu_sell_c", str(c), "-eon_gpu_sell_sigma", str(sigma)])
        log = run(path, root / "gpu.vtu", [*flags, *cuda], ranks)
        rigid = name == "rigid"
        whole, split = check_action(log, ranks, is_fsi and not rigid, sweep, "-schur_local_ilu" in flags, rigid)
        layouts = rows(log, "gpu_sparse ")
        require(len(layouts) == len(rows(log, "gpu_solve ")), "Missing sparse storage counts")
        for r in layouts:
            require(int(r["share_columns"]) == sliced, "Incorrect SELL column sharing option")
            for prefix in ("", "pc_"):
                slots = int(r[prefix + "slots"])
                narrow = int(r[prefix + "narrow_slots"])
                size = int(r[prefix + "column_bytes"])
                indices = int(r[prefix + "column_slots"])
                shared = int(r[prefix + "shared_blocks"])
                require(0 <= narrow <= indices <= slots and 4*indices - 2*narrow <= size <= 4*slots
                        and 0 <= shared <= int(r[prefix + "blocks"]) and bool(shared) == (indices < slots)
                        and (sliced or narrow == 0), "Wrong sparse column storage")
        if sliced:
            require(all(r["format"] == "sell_c_sigma" and int(r["c"]) == c and int(r["sigma"]) == sigma
                        and all(int(r[p+"slots"]) % c == 0 and int(r[p+"slots"]) >= int(r[p+"nnz"])
                                for p in ("", "pc_")) for r in layouts), "Wrong SELL layout")
            if vms:
                require(any(int(r["permuted_rows"]) > 0 and int(r["pc_permuted_rows"]) > 0
                            and int(r["narrow_slots"]) > 0 and int(r["pc_narrow_slots"]) > 0
                            and int(r["shared_blocks"]) > 0 and int(r["pc_shared_blocks"]) > 0 for r in layouts)
                        and all(int(r["pc_blocks"]) >= 2 for r in layouts), "Missing SELL permutation in Schur")
        else:
            require(all(r["format"] == "csr" and r["nnz"] == r["slots"] and r["pc_nnz"] == r["pc_slots"]
                        for r in layouts), "Unexpected default layout")
        require(not rows(ref, "gpu_solve "), "CPU reference used CUDA")
        if name == "gamg":
            require(len(rows(log, "gpu_schur_check ")) >= 2, "Missing GAMG numeric refresh probe")
        if rigid:
            left, right = rows(ref, "fsi_step="), rows(log, "fsi_step=")
            require(len(left) == len(right) == steps and all(
                abs(float(a[key])-float(b[key])) <= 2.e-9 for a, b in zip(left, right)
                for key in ("position", "velocity", "fluid_force", "body_balance", "power_balance")),
                "Rigid motion or force history mismatch")
        if vms:
            if name.startswith("vms_hybrid"):
                volume = rows(log, "gpu_fsi_volume ")
                for mode in ("0", "1"):
                    events = [r for r in volume if r["tangent"] == mode]
                    require(sum(int(r["cells"]) for r in events) > sum(int(r["mapped_cells"]) for r in events) > 0,
                            "Missing native tet or mapped cells in the GPU Schur solve")
            history = rows(log, "fsi_step=")
            require(len(history) == steps and all(float(r["accepted_dt"]) == .002
                    and abs(float(r["stage_body_balance"])) < 1.e-9
                    and abs(float(r["stage_power_balance"])) < 1.e-9
                    and min(float(r["endpoint_min_fluid_j"]), float(r["endpoint_min_solid_j"])) > 0
                    for r in history), "VMS time step, balance or geometry")
            if steps > 1:
                require(int(rows(log, "solver_report ")[-1]["solver_reused"]) == 1, "Missing numeric refresh")
        domains = ("", "_solid") if is_fsi and not rigid else ("",)
        times = ["", *(f"_step{k}" for k in range(1, steps+1))] if vms else [""]
        pieces = [f"{t}{d}" + (f"_rank{k}" if ranks > 1 else "") for t in times for d in domains for k in range(ranks)]
        if name in ("vms", "vms_sell"):
            fields = compare_fields(root/"cpu.vtu", root/"gpu.vtu", steps)
            compare_history(root/"cpu.csv", root/"gpu.csv", steps)
            diff = max(v["max_abs"] for data in fields.values() for v in data)
        else:
            diff = max(compare(root/f"cpu{p}.vtu", root/f"gpu{p}.vtu", 2.e-9) for p in pieces)
        print(f"schur {name} ranks={ranks} pc_l2={whole:.6g} worst_field_inf={split:.6g} solution_max={diff:.6g}",
              flush=True)
        if name == "vms_restart":
            for label, seed, resume in (("cpu_gpu", CPU, cuda), ("gpu_cpu", cuda, CPU)):
                checkpoint = root / f"{label}_checkpoint"
                first = list(flags)
                first[first.index("-stop_after")+1] = "1"
                start = run(path, root / f"{label}_start.vtu", [*first, *seed, "-checkpoint", checkpoint], ranks)
                tail = run(path, root / f"{label}.vtu", [*flags, *resume, "-restart", checkpoint], ranks)
                require([int(v["fsi_step"]) for v in rows(start, "fsi_step=")] == [1]
                        and [int(v["fsi_step"]) for v in rows(tail, "fsi_step=")] == [2],
                        "Wrong time history across restart")
                check_action(tail if resume is cuda else start, ranks, True, True)
                # A restarted time series includes the checkpoint step in its stem.
                errors = []
                for p in pieces:
                    stem = "_start" if p.startswith("_step1") else "_restart1" if p.startswith("_step2") else ""
                    errors.append(compare(root/f"cpu{p}.vtu", root/f"{label}{stem}{p}.vtu", 2.e-9))
                error = max(errors)
                print(f"schur restart {label} ranks={ranks} solution_max={error:.6g}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--cuda", action="store_true")
    parser.add_argument("--spmv", type=Path, help="Optional CUDA operator probe")
    parser.add_argument("--extended", action="store_true", help="Run additional MPI and restart cases on a CUDA build")
    parser.add_argument("--sell", action="store_true", help="Use SELL-C-sigma for all CUDA cases")
    opts = parser.parse_args()
    if (opts.extended or opts.sell) and not opts.cuda:
        parser.error("--extended and --sell need --cuda and a CUDA executable")
    opts.executable = opts.executable.resolve()
    opts.work.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=opts.work.resolve()) as temp:
        verify(opts, Path(temp))
