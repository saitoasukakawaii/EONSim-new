"""Fail-closed CPU build and real-device linear, nonlinear and MPI comparisons."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

import verify_scalar_hex as hex_reference


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def rows(text, prefix):
    return [dict(re.findall(r"(\w+)=([^\s]+)", line))
            for line in text.splitlines() if line.startswith(prefix)]


def compare(left, right, tol):
    """Same partition and mesh. Check all fields including ghosts and positions."""
    def read(path):
        root = ET.parse(path)
        return {a.get("Name", "xyz"): [float(v) for v in a.text.split()]
                for group in ("Points", "PointData") for a in root.findall(f".//{group}/DataArray")}
    a, b = read(left), read(right)
    require(a.keys() == b.keys() and len(a) > 1, f"{right}: incomplete point data")
    worst = 0.
    for key, v in a.items():
        w = b[key]
        require(len(v) == len(w) and all(map(math.isfinite, v + w)), f"{right}: invalid {key}")
        error = max((abs(x-y) for x, y in zip(v, w)), default=0.)
        require(error <= tol, f"{right}: {key} max difference {error:.6g}")
        worst = max(worst, error)
    return worst


def check_mapped_fsi(args, work, cases, run):
    """Compare every endpoint field with native cells on both sides of a partition cut."""
    tube = work / "mixed_tube"
    run([sys.executable, cases / "fsi/generate_mixed_tube.py", "--output", tube,
         "--kind", "hybrid", "--wall", "3", "--steps", "2"])
    case, parts = tube / "case.json", tube / "part"
    run([args.executable, "-case", case, "-prepare", parts, "-parts", "2"])
    for label, extra in [("host", []), ("device", ["-fsi_gpu_assembly", "-eon_gpu_report"])]:
        log = run([args.executable, "-case", case, "-partition", parts, "-output", tube / (label+".vtu"),
                   "-fsi_overlap", "-fsi_coo", "-ksp_type", "preonly", "-pc_type", "lu",
                   "-pc_factor_mat_solver_type", "mumps", *extra], 2)
        require("status=success" in log and len(rows(log, "fsi_step=")) == 2, "Mixed FSI solve failed")
        if label == "device":
            events = rows(log, "gpu_fsi_volume ")
            for mode in ("0", "1"):
                data = [r for r in events if r["tangent"] == mode and int(r["cells"])]
                require(sum(int(r["cells"]) for r in data) > sum(int(r["mapped_cells"]) for r in data) > 0,
                        "CUDA did not assemble both native tetrahedra and mapped volumes")
    worst = max(compare(tube / f"host{body}_rank{rank}.vtu", tube / f"device{body}_rank{rank}.vtu", 2.e-9)
                for body in ("", "_solid") for rank in range(2))
    print(f"mixed FSI CUDA ranks=2 max_abs={worst:.6g}")


def check_hex(args, work, run, gpu):
    """Independent GL5 integration and dense elimination, including trace mass."""
    # Two cells can both land on the same METIS rank. Exercise real shared
    # rows here, in addition to the deliberate empty-rank Krylov probe.
    shape = (3, 2, 1)
    mesh = work / "mixed.msh"
    hex_reference.write_mesh(mesh, shape, False)
    for degree in (2, 3):
        config = hex_reference.input_data(degree, "partial_assembly", "mixed")
        expected, _ = hex_reference.dense_reference(degree, shape, config)
        for ranks in (1, 2):
            directory = work / f"hex{degree}-{ranks}"
            directory.mkdir()
            case = directory / "case.json"
            case.write_text(json.dumps(dict(mesh=str(mesh), output=str(directory/"solution.vtu"), scalar3d=config,
                                            solver=dict(relative_tolerance=2.e-12, absolute_tolerance=1.e-12,
                                                        maximum_iterations=1500))))
            parts = directory / "parts"
            run([args.executable, "-case", case, "-prepare", parts, "-parts", str(ranks)])
            flags = ["-hex_pc_type", "jacobi", "-hex_ksp_type", "cg"] if degree == 2 else []
            if degree == 2 and ranks == 1:
                run([args.executable, "-case", case, "-partition", parts, *gpu, *flags, "-eon_gpu_sell"],
                    failure="requires an assembled AIJ operator")
            log = run([args.executable, "-case", case, "-partition", parts, "-log_format", "kv",
                       *gpu, *flags], ranks=ranks)
            evidence = rows(log, "gpu_solve ")
            require(len(evidence) == ranks and all(r["operator"] == "hex_partial" and int(r["reason"]) > 0
                    and int(r["matvec"]) > 0 and int(r["spmv"]) == 0
                    and r["pc_path"] == ("jacobi" if degree == 2 else "host") for r in evidence),
                    f"Missing CUDA partial assembly for Q{degree}")
            if ranks == 2:
                require(all(int(r["halo_bytes"]) > 0 for r in evidence), "Missing Hex MPI exchange")
            metrics = rows(log, "scalar_hex ")[0]
            require((int(metrics["coarse_matrix_nonzeros"]) > 0) == (degree == 3)
                    and (int(metrics["interpolation_nonzeros"]) > 0) == (degree == 3),
                    "Incorrect Q1 storage for the selected Hex preconditioner")
            require(int(metrics["high_matrix_nonzeros"]) == 0 and
                    float(metrics["true_residual"]) <= max(1.e-12, 2.e-12*float(metrics["rhs_norm"])),
                    "Partial assembly materialized a matrix or failed CPU residual")
            output = directory / ("solution.pvtu" if ranks > 1 else "solution.vtu")
            observed = hex_reference.read_output(output, degree, shape)["values"]
            error = hex_reference.gap(observed, expected)
            require(error < hex_reference.TOLERANCE, "CUDA Hex differs from the independent dense reference")
            print(f"hex Q{degree} ranks={ranks} max_abs={error:.6g}")
    # Use the physical metric on a warped trilinear map, and independently
    # verify the mean-zero gauge and left-PC projection on a singular system.
    for mode, warped in (("dirichlet", True), ("neumann", False)):
        directory = work / mode
        directory.mkdir()
        mesh, case, parts = (directory / name for name in ("patch.msh", "patch.json", "parts"))
        hex_reference.write_mesh(mesh, shape, warped)
        config = hex_reference.input_data(3, "partial_assembly", mode, "cubic")
        case.write_text(json.dumps(dict(mesh=str(mesh), output=str(directory / "patch.vtu"), scalar3d=config,
                                        solver=dict(relative_tolerance=2.e-12, absolute_tolerance=1.e-12,
                                                    maximum_iterations=1500))))
        run([args.executable, "-case", case, "-prepare", parts, "-parts", "2"])
        log = run([args.executable, "-case", case, "-partition", parts, "-log_format", "kv",
                   *gpu, "-hex_pc_type", "jacobi", "-hex_ksp_type", "cg"], ranks=2)
        projected = mode == "neumann"
        evidence = rows(log, "gpu_solve ")
        require(len(evidence) == 2 and all(r["operator"] == "hex_partial" and int(r["reason"]) > 0
                and r["pc_path"] == ("host" if projected else "jacobi") for r in evidence),
                f"Invalid CUDA PC path on {mode} Q3")
        field = hex_reference.read_output(directory / "patch.pvtu", 3, shape, warped)["values"]
        errors = hex_reference.independent_errors(field, 3, shape, "cubic", warped, projected)
        require(max(errors[k] for k in ("l2", "h1", "nodal_max_abs")) < 2.e-8, f"CUDA Q3 {mode} patch")
        receipt = rows(log, "scalar_hex ")[0]
        require(all(int(receipt[k]) == 0 for k in ("coarse_pin", "coarse_active", "coarse_matrix_nonzeros",
                                                   "interpolation_nonzeros")), "Jacobi allocated a coarse PC")
        if projected:
            require(abs(errors["integral"]) < 2.e-9 and receipt["nullspace"] == "1",
                    "Incorrect Neumann gauge")
        print(f"hex Q3 {mode} ranks=2 nodal_max_abs={errors['nodal_max_abs']:.6g} h1={errors['h1']:.6g}")


def verify(args, work):
    cases = Path(__file__).resolve().parents[1] / "cases"
    gpu = ["-eon_gpu", "-eon_gpu_report"]
    poisson = cases / "poisson/case.yaml"
    elastic = cases / "fsi/elastic.yaml"

    def run(command, ranks=1, failure=None, env=None):
        if ranks > 1:
            command = [args.mpiexec, "-n", str(ranks), *command]
        done = subprocess.run(command, cwd=work, text=True, stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, timeout=100, env=env)
        log = done.stdout
        require((not done.returncode if not failure else
                 done.returncode and failure in log and "status=success" not in log),
                f"Unexpected outcome {done.returncode} for {command}, expected {failure or 'success'}\n{log[-5000:]}")
        return log

    base = [args.executable, "-case", poisson, "-output", work / "invalid.vtu"]
    fsi = [args.executable, "-case", elastic, "-output", work / "invalid.vtu"]
    run([*base, "-eon_gpu_report"], failure="require -eon_gpu")
    run([*base, *gpu, "-eon_gpu_device", "3x"], failure="nonnegative visible CUDA")
    run([*base, "-eon_gpu_sell"], failure="-eon_gpu_sell requires -eon_gpu")
    run([*base, *gpu, "-eon_gpu_sell_sigma", "32"], failure="SELL parameters")
    run([*base, *gpu, "-eon_gpu_sell_share_columns", "false"], failure="SELL parameters")
    for key, value in (("c", "0"), ("c", "257"), ("sigma", "0"), ("sigma", "5x"), ("sigma", "2147483648")):
        run([*base, *gpu, "-eon_gpu_sell", "-eon_gpu_sell_"+key, value], failure="SELL parameters")
    if not args.probe:
        run([*base, *gpu], failure="EONSIM_ENABLE_CUDA=ON")
        run([*base, *gpu, "-eon_gpu_sell"], failure="EONSIM_ENABLE_CUDA=ON")
        run([*fsi, "-fsi_gpu_assembly"], failure="EONSIM_ENABLE_CUDA=ON")
        require(not (work / "invalid.vtu").exists(), "Disabled build produced an output")
        print("CPU-only build rejects explicit CUDA requests")
        return
    run([*base, *gpu, "-eon_gpu_device", "999"], failure="visible CUDA devices")
    run([*base, *gpu], failure="CUDA device selection", env={**os.environ, "CUDA_VISIBLE_DEVICES": ""})
    run([*base, *gpu, "-ksp_type", "preonly"], failure="requires unscaled CG")
    run([*base, *gpu, "-ksp_max_it", "1"], failure="DIVERGED_ITS")
    run([*base, "-fsi_gpu_assembly"], failure="requires monolithic FSI")
    run([*fsi, *gpu, "-nonlinear_true_residual", "false"], failure="true residual checks")
    run([*fsi, "-fsi_gpu_assembly", "-fsi_fd_tangent"], failure="assembled analytic Jacobian")
    run([*fsi, "-fsi_gpu_assembly", "-snes_fd"], failure="assembled application Jacobian")
    run([*fsi, *gpu, "-snes_mf_operator"], failure="assembled application Jacobian")
    run([*fsi, *gpu, "-fsi_matrix_free"], failure="assembled AIJ Jacobian")
    require(not (work / "invalid.vtu").exists(), "Rejected requests produced output")
    volume = run([args.volume_probe.resolve()])
    require("gpu_volume_probe " in volume, "Missing GPU volume test")
    print(volume.strip())
    check_mapped_fsi(args, work, cases, run)
    check_hex(args, work, run, gpu)
    # Include a non-power-of-two slice, no sorting, zero rows on one rank
    # and the same unchanged, numeric-only and rebuilt patterns as CSR.
    sell = run([args.probe, *gpu, "-eon_gpu_sell", "-eon_gpu_sell_c", "7", "-eon_gpu_sell_sigma", "1"], 2)
    sell_events = rows(sell, "gpu_sparse ")
    require(len(sell_events) == 36 and all(
        t["format"] == "sell_c_sigma" and int(t["c"]) == 7 and int(t["sigma"]) == 1 and t["share_columns"] == "1"
        and int(t["permuted_rows"]) == 0 and int(t["slots"]) % 7 == 0
        and int(t["slots"]) >= int(t["nnz"]) for t in sell_events)
        and any(int(t["nnz"]) == 0 for t in sell_events), "Incorrect unsorted SELL layout")
    for rank in (0, 1):
        actual = [r for r in rows(sell, "gpu_solve ") if int(r["rank"]) == rank]
        require(len(actual) == 18 and all(
            [(int(r["graph_upload"]), int(r["values_upload"])) for r in actual[i:i+4]]
            == [(1, 1), (0, 0), (0, 1), (1, 1)] for i in (0, 6, 12)), "Incorrect SELL refresh")
    print("sell krylov ranks=2 empty=1 c=7 sigma=1 refresh=ok")
    # Exercise each independent solver setup, not just calls made through
    # the scalar LinearSystem. These use the same physical fields and mesh.
    stokes_mesh = work / "stokes"
    run([sys.executable, cases / "scalar2d/generate.py", stokes_mesh, "--n", "4",
         "--topology", "tri", "--version", "2.2"])
    for model, case, flags in [
            ("solid", cases / "solid/static.yaml", []),
            ("fluid", cases / "fluid/transient.yaml", ["-stop_after", "2"]),
            ("stokes", cases / "stokes2d/patch.yaml", ["-mesh", stokes_mesh / "mesh.msh"])]:
        cpu, out = work / f"{model}_cpu.vtu", work / f"{model}_gpu.vtu"
        command = [args.executable, "-case", case, "-log_format", "kv", *flags]
        run([*command, "-output", cpu])
        text = run([*command, "-output", out, *gpu])
        events = rows(text, "gpu_solve ")
        require("status=success" in text and events and all(int(row["reason"]) > 0
                and row["operator"] == "aij" and row["method"] == "fgmres" for row in events),
                f"Incomplete GPU solve for {model}")
        print(f"{model} ranks=1 max_abs={compare(cpu, out, 2.e-9):.6g}")
    for ranks in (1, 2):
        text = run([args.probe, *gpu], ranks=ranks)
        if ranks > 1:
            require("device=ok pc_reason=ok pc_error=ok" in text, "Missing collective failure probe")
        probe = rows(text, "gpu_probe ")
        require(len(probe) == ranks + 1, "Missing GPU probe or empty rank check")
        for line in text.splitlines():
            if line.startswith(("gpu_probe ", "gpu_rank_failures ")):
                print(line)
        records = rows(text, "gpu_solve ")
        for rank in range(ranks):
            actual = [r for r in records if int(r["rank"]) == rank]
            require(len(actual) == 6 * len(probe), "Missing GPU solver events")
            for offset in range(0, len(actual), 6):
                batch = actual[offset:offset + 6]
                changes = [(int(r["graph_upload"]), int(r["values_upload"])) for r in batch[:4]]
                require(changes == [(1, 1), (0, 0), (0, 1), (1, 1)], f"Incorrect CSR refresh {changes}")
                require(int(batch[4]["iterations"]) == 0 and int(batch[5]["reason"]) < 0,
                        "Incorrect zero RHS or iteration budget")
        for name, case in [("poisson", poisson), ("elastic", elastic)]:
            part = work / f"{name}_parts"
            command = [args.executable, "-case", case, "-log_format", "kv"]
            if ranks == 2:
                run([*command, "-prepare", part, "-parts", "2"])
                command.extend(["-partition", part])
            if name == "elastic":
                command.extend(["-fsi_coo", "-solver_report", "-linear_report"])

            def compute(label, options, step=3):
                out = work / f"{name}_{ranks}_{label}.vtu"
                stop = ["-stop_after", str(step)] if name == "elastic" else []
                log = run([*command, "-output", out, *stop, *options], ranks)
                require("status=success" in log, f"Missing final status for {out}")
                return out, log

            cpu, ref = compute("cpu", [])
            extra = ["-fsi_gpu_assembly", "-fsi_overlap"] if name == "elastic" else []
            if name == "poisson" and ranks == 1:
                extra.append("-ksp_monitor_true_residual")
            out, log = compute("gpu", [*gpu, *extra])
            require("gpu_solve " not in ref and "gpu_fsi_volume " not in ref, "Default solve used CUDA")
            records = rows(log, "gpu_solve ")
            require({int(r["rank"]) for r in records} == set(range(ranks)), "CUDA missing on a rank")
            for row in records:
                require(row["method"] == ("cg" if name == "poisson" else "fgmres")
                        and row["operator"] == "aij" and row["pc_path"] == "jacobi" and int(row["reason"]) > 0
                        and row["pc"] == "jacobi" and row["matvec"] == row["spmv"]
                        and int(row["spmv"]) >= int(row["iterations"])
                        and int(row["buffer_bytes"]) > 0 and int(row["host_pc_bytes"]) == 0,
                        f"Unexpected GPU execution {row}")
            require(sum(int(r["spmv"]) for r in records) > 0, "No GPU products")
            if ranks == 2:
                require(sum(int(r["halo_bytes"]) for r in records) > 0, "No distributed halo")
            if name == "poisson":
                eq = rows(log, "rtol=")[0]
                require(float(eq["true_residual"]) <= max(float(eq["atol"]), float(eq["rtol"])*float(eq["rhs_norm"])),
                        "Poisson true residual")
                if ranks == 1:
                    history = re.findall(r"true resid norm\s+(\S+)", log)
                    require(len(history) == int(records[-1]["iterations"]) + 1 and
                            math.isclose(float(history[-1]), float(eq["true_residual"]), rel_tol=1.e-10, abs_tol=1.e-18),
                            "PETSc true-residual monitor did not see the current GPU iterate")
            else:
                batches = rows(log, "gpu_fsi_volume ")
                for rank in range(ranks):
                    kinds = {int(row["tangent"]) for row in batches if int(row["rank"]) == rank
                             and int(row["cells"]) > 0 and int(row["launches"]) > 0
                             and min(int(row[k]) for k in ("buffer_bytes", "h2d_bytes", "d2h_bytes")) > 0}
                    require(kinds == {0, 1}, f"Missing FSI volume or derivative on rank {rank}")
                history = rows(log, "fsi_step=")
                require(len(history) == 3 and any(int(v) > 0 for v in re.findall(r"true_residual_checks=(\d+)", log)),
                        "Missing true residual checks or accepted steps")
                for current, reference in zip(history, rows(ref, "fsi_step=")):
                    require(abs(float(current["body_balance"])) < 1.e-9, "FSI body imbalance")
                    for key in ("position", "velocity", "fluid_force"):
                        require(abs(float(current[key])-float(reference[key])) < 2.e-9, f"FSI history {key}")
            domains = ("", "_solid") if name == "elastic" else ("",)
            pieces = [domain + (f"_rank{rank}" if ranks > 1 else "") for domain in domains for rank in range(ranks)]

            def compare_pieces(candidate):
                return max(compare(cpu.with_stem(cpu.stem+suffix), candidate.with_stem(candidate.stem+suffix),
                                   2.e-9 if name == "elastic" else 1.e-10) for suffix in pieces)

            worst = compare_pieces(out)
            print(f"{name} ranks={ranks} max_abs={worst:.6g} gpu_events={len(records)}")
            if name == "elastic" and ranks == 1:
                hybrid, text = compute("hybrid", [*gpu, "-block_pc"])
                events = rows(text, "gpu_solve ")
                require(events and all(r["pc_path"] == "host" and int(r["reason"]) > 0
                                       and int(r["host_pc_bytes"]) == 16*int(r["rows"])*int(r["pc_calls"])
                                       for r in events) and any(int(r["pc_calls"]) for r in events),
                        "Missing PETSc PC application or transfer accounting")
                compare_pieces(hybrid)
            if name == "elastic" and ranks == 2:
                # A checkpoint contains accepted physical state. No GPU
                # allocations, streams or Krylov state should be required.
                for label, seed, resume in [("cpu_to_gpu", [], [*gpu, *extra]),
                                            ("gpu_to_cpu", [*gpu, *extra], [])]:
                    checkpoint = work / f"{label}_checkpoint"
                    _, seed_log = compute(f"{label}_seed", [*seed, "-checkpoint", checkpoint], step=1)
                    restarted, tail = compute(label, [*resume, "-restart", checkpoint])
                    require(("gpu_solve " in seed_log) == bool(seed) and
                            ("gpu_solve " in tail) == bool(resume) and
                            [int(r["fsi_step"]) for r in rows(tail, "fsi_step=")] == [2, 3],
                            f"Incorrect restart trajectory {label}")
                    worst = compare_pieces(restarted)
                    print(f"elastic restart {label} ranks={ranks} max_abs={worst:.6g}")

    # The same multi-tile VMS assembly works with the native Schur solver
    # and with GPU FGMRES applying that Schur preconditioner on the host.
    tube = work / "tube"
    run([sys.executable, cases / "fsi/generate_tube.py", "--output", tube,
         "--sectors", "12", "--radial", "4", "--axial", "9"])
    config = json.loads((tube / "case.json").read_text())
    config["fsi"].pop("stabilization_tau")
    config["fsi"].update(stabilization_model="svfsi_vms", mesh_elasticity_poisson=0.3)
    path = tube / "vms.json"
    path.write_text(json.dumps(config))
    for label, flags in [("cpu", []), ("cuda", ["-fsi_gpu_assembly", "-eon_gpu_report"]),
                         ("hybrid", ["-fsi_gpu_assembly", *gpu])]:
        text = run([args.executable, "-case", path, "-output", tube / f"{label}.vtu",
                    "-fsi_coo", "-stop_after", "2", "-schur_pc", "-schur_local_ilu",
                    "-schur_fsi_sweep", "-log_format", "kv", "-linear_report", *flags])
        require("status=success" in text and ("gpu_solve " in text) == (label == "hybrid"),
                "Unexpected VMS solver")
        require(len(rows(text, "fsi_step=")) == 2 and all(abs(float(r["stage_body_balance"])) < 1.e-9
                for r in rows(text, "fsi_step=")), "VMS step history or force imbalance")
        if label == "cpu":
            continue
        batches = rows(text, "gpu_fsi_volume ")
        require(any(int(r["launches"]) > 1 and int(r["tangent"]) for r in batches), "No tiled Jacobian")
        if label == "hybrid":
            events = rows(text, "gpu_solve ")
            require(any(int(r["host_pc_bytes"]) > 0 for r in events)
                    and all(r["pc_path"] == "host" and r["pc"] == "fieldsplit" and int(r["reason"]) > 0
                            for r in events) and any(int(r["true_residual_checks"]) > 0
                            for r in rows(text, "solver_report ")), "Missing Schur PC or true residual check")
        worst = max(compare(tube / f"cpu{suffix}.vtu", tube / f"{label}{suffix}.vtu", 2.e-9)
                    for suffix in ("", "_solid", "_step1", "_step1_solid", "_step2", "_step2_solid"))
        print(f"svfsi_vms {label} max_abs={worst:.6g} gpu_batches={len(batches)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--probe", type=Path)
    parser.add_argument("--volume-probe", type=Path)
    opts = parser.parse_args()
    opts.executable = opts.executable.resolve()
    if opts.probe:
        opts.probe = opts.probe.resolve()
    opts.work.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=opts.work.resolve()) as directory:
        verify(opts, Path(directory))
