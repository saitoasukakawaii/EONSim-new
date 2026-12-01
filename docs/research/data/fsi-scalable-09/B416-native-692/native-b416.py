"""Full native 32-rank B416 qualification against the original cold case."""
import csv
import json
import math
import os
import re
import shlex
import shutil
import struct
import subprocess
import sys
import traceback
from pathlib import Path

ROOT = Path.home() / "fsi09-pr89-20261201-WSIDOkfv"
WORK = Path.home() / "workspace"
SOURCE = WORK / "fsi-scalable-08-runs/analysis-d5fdcb6"
DATA = SOURCE / "docs/research/data"
sys.path[:0] = [str(DATA / "fsi-scalable-05"), str(DATA / "fsi-scalable-02"), str(DATA / "fsi-scalable-04")]
from paired_tube import compare, digest, physical, read_mesh, run, save
from tube_protocol import audit_corrections, compare_trajectories, output_manifest, records, select, solver_options

CANDIDATE = "fea7e3e6792594c347278fd9fd031e59e22b4e41"
TREE = "cd6f16e2196846259f7e7a0a480231c9a39fc832"
BASE = "56c215030c16097ce01b048f3277ffcc1f935ab3"
BRANCH = "codex/fsi-scalable-09-solid-near-nullspace-review"
REF = "refs/eonsim/qualification/fsi-scalable-09"
BUILD = ROOT / "build-release"
BINARY = BUILD / "eonsim"
BUILD_RECEIPT = BUILD / "build-receipt-691.json"
ORIGINAL = WORK / "fsi-scalable-03-runs/B-system/lu-refined"
PARTITION = ORIGINAL.parent / "partition"
ARCHIVE_RUN = WORK / "fsi-scalable-04-runs/B-return/run.json"
FLAGS_RUN = WORK / "fsi-scalable-05-runs/B1-scaled-mg/window.json"
HISTORICAL = WORK / "fsi-scalable-06-final/B20-pair-608"
RANKS, STEPS, ROWS, INTERVAL = 32, 20, 101085, 4
DT, RSS_LIMIT, TIME_LIMIT = 0.03125, 140 * 2**30, 420
RHS_NORM = 5.5265209279905081e-9
INPUTS = {
    "case.json": "285a334707ca0068bd2fe5d518067e702efc7748fca61e84f3b5fe567774f4b6",
    "fluid.msh": "f78ceba104936313b7c4318f179bfae584461a528455a004964da4df9fcbc0d5",
    "solid.msh": "1b210d1cf4dc9f1ee0ff2a98aee1e322acc9b4607970be35f5cf224daf249029",
}
ARCHIVE_EQUATION = {
    "operator.petsc": "55fdd9624f2bda091c5335be0a86fe87a8faa72e6ae851b0671942208c6f2867",
    "rhs.petsc": "15ed3c6c35f779f0909aafdcf03fd3b9be282743518649c7aab3c9dfa762277c",
}
MPI = "/opt/software/openmpi-4.1.8-gcc-11.5.0/bin/mpiexec"
PREFIX = "-rcr_bulk_monolithic_mg_"
ARMS = (("mumps", 0), ("gmres_gamg_baseline", 0), ("gmres_gamg_near_nullspace", 1))
FIXED = select("CALIBRATED-v2", "fixed-1e-6")
LU = select("CALIBRATED-v2", "lu")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(path):
    return json.loads(path.read_text())


def git(*args):
    return subprocess.check_output(["git", *args], cwd=SOURCE, text=True).strip()


def source_identity():
    identity = dict(source=git("rev-parse", REF), tree=git("rev-parse", f"{CANDIDATE}^{{tree}}"),
                    host_branch=git("symbolic-ref", "--short", "HEAD"), host_base=git("rev-parse", "HEAD"))
    require(tuple(identity.values()) == (CANDIDATE, TREE, BRANCH, BASE), f"Changed source: {identity}")
    subprocess.run(["git", "diff-index", "--cached", "--quiet", CANDIDATE, "--"], cwd=SOURCE, check=True)
    subprocess.run(["git", "diff-files", "--quiet", "--"], cwd=SOURCE, check=True)
    require(not git("ls-files", "--others", "--exclude-standard"), "Untracked source files")
    return identity


def partition_identity():
    return {entry.name: digest(entry) for entry in sorted(PARTITION.iterdir()) if entry.is_file()}


def prepare_inputs():
    require({name: digest(ORIGINAL / name) for name in INPUTS} == INPUTS, "Changed original case or mesh")
    require({name: digest(ORIGINAL / name) for name in ARCHIVE_EQUATION} == ARCHIVE_EQUATION,
            "Changed archived first equation")
    require(digest(ARCHIVE_RUN) == "9bbe3028ecfbd857e7dce886f076b77e759f34b728a6935929c4c9960cbe33a0",
            "Changed stage-04 B-return receipt")
    require(digest(FLAGS_RUN) == "e1b27aea67b346c6f20f73bdf4a3932534a04f8507105900b228a649545889fe",
            "Changed stage-05 native solver recipe")
    original, flags = read(ARCHIVE_RUN), read(FLAGS_RUN)
    pieces = partition_identity()
    require(set(pieces) == {"manifest.yaml", *(f"rank_{rank}.h5" for rank in range(RANKS))},
            "Wrong partition member set")
    require(original["inputs"] == INPUTS and pieces == original["partition"] == flags["partition"],
            "32-rank partition differs from the two source receipts")
    case = read(ORIGINAL / "case.json")["fsi"]
    require((case["steps"], case["dt"], case["output_interval"]) == (STEPS, DT, INTERVAL),
            "Changed window or output cadence")
    historical = flags["command"]
    require(historical[:7] == [MPI, "--map-by", "core", "--bind-to", "core", "-n", str(RANKS)]
            and historical[8:12] == ["-case", "case.json", "-partition", str(PARTITION)]
            and flags["start_step"] == 0, "Changed archived native invocation")
    recipe = historical[12:historical.index("-linear_protocol_hash")]
    recipe.remove("-skip_petscrc")
    recipe.remove("-options_view")
    return pieces, recipe


def build_identity(out):
    require(digest(BUILD_RECEIPT) == "3899e4aece1416941d3fcae7f7a0df01dfd215ea25af27477883cfc7c0d1a2df",
            "Changed build receipt 691")
    build = read(BUILD_RECEIPT)
    require(build["source"] == CANDIDATE and build["tree"] == TREE
            and build["qualification"] == "passed" and build["mode"] == "Release"
            and build["petsc"] == "3.23.7" and build["petsc_scalar"] == "real double"
            and build["mpi"] == "Open MPI 4.1.8", "Wrong Release build receipt")
    require(build["binary"] == digest(BINARY) and build["archive"] == digest(BUILD / "libeonsim_core.a"),
            "Qualified executable or Release archive changed")
    links = subprocess.check_output(["ldd", str(BINARY)], text=True)
    (out / "eonsim.ldd.txt").write_text(links)
    require("not found" not in links, "Missing runtime library")
    for key, soname in (("petsc", "libpetsc.so"), ("mpi", "libmpi.so")):
        linked = next(line.split()[2] for line in links.splitlines() if line.lstrip().startswith(soname))
        actual = Path(linked).resolve()
        require(actual == Path(build[f"{key}_library"]) and digest(actual) == build[f"{key}_library_sha256"],
                f"Changed linked {key} library")
    shutil.copyfile(BUILD_RECEIPT, out / "build-receipt-691.json")
    return build


def capture(result, key, operation):
    try:
        result[key] = operation()
    except Exception as exc:
        result.setdefault("errors", {})[key] = f"{type(exc).__name__}: {exc}"
        print(f"{result['arm']} {key}: {result['errors'][key]}", flush=True)
        traceback.print_exc()


def first_correction(folder, all_lines):
    candidates = [row for prefix in ("linear_residual ", "linear_iteration_limit_residual ")
                  for row in records(all_lines, prefix) if row.get("solve") == "1"]
    roots = [row for row in records(all_lines, "solver_node ")
             if row.get("rank") == "0" and row.get("path") == "root" and "operator_rows" in row]
    stream = folder / "outer-rhs.petsc"
    identity = dict(archive=ARCHIVE_EQUATION, logged=candidates[:1], root_operators=roots[:1])
    if stream.is_file() and stream.stat().st_size >= 8:
        with stream.open("rb") as handle:
            header = handle.read(8)
            kind, count = struct.unpack(">ii", header)
            size = 8 + count * 8 if kind == 1211214 and count == ROWS else 8
            first = header + handle.read(size - 8)
        (folder / "first-outer-rhs.petsc").write_bytes(first)
        identity.update(rows=count, vector_class=kind, rhs_sha256=digest(folder / "first-outer-rhs.petsc"))
        identity["rhs_byte_identical"] = identity["rhs_sha256"] == ARCHIVE_EQUATION["rhs.petsc"]
    else:
        identity["rhs_byte_identical"] = None
    if candidates:
        norm = float(candidates[0]["rhs_norm"])
        identity["rhs_norm_matches"] = math.isclose(norm, RHS_NORM, rel_tol=1e-14, abs_tol=0.)
    if roots:
        identity["operator_rows_match"] = int(roots[0]["operator_rows"]) == ROWS
    save(folder / "first-correction.json", identity)
    require(identity["rhs_byte_identical"] is True, "First outer RHS is missing or differs byte-for-byte from B416")
    require(identity.get("rhs_norm_matches", True) and identity.get("operator_rows_match", True),
            "First correction log disagrees with the archived RHS or row count")
    return identity


def solid_status(lines, name, use_near):
    blocks = records(lines, "mg_solid_block ")
    failures = records(lines, "mg_solid_failure ")
    iterative = name != "mumps"
    modes = sorted({int(row.get("near_null_modes", "0")) for row in blocks})
    correct = bool(blocks) and all(
        row.get("solver") == ("gmres_gamg" if iterative else "mumps")
        and int(row["rows"]) == 22995
        and (not iterative or float(row["rtol"]) == 1e-3)
        and ((int(row.get("near_null_modes", "0")) > 0) == bool(use_near))
        for row in blocks)
    return dict(blocks=blocks, near_null_modes=modes, failures=failures, passed=correct and not failures)


def physical_checks(folder, meshes):
    state = physical(folder, "eon", meshes, STEPS, RANKS, write=True, dt=DT, interval=INTERVAL)
    checks = compare(state, state)
    require(all(math.isfinite(value) and 0 <= value <= 1 for value in checks.values()),
            f"Original per-run physical gates failed: {checks}")
    return checks


def make_command(recipe, name, near, policy):
    command = [MPI, "--map-by", "core", "--bind-to", "core", "--report-bindings", "-n", str(RANKS),
               str(BINARY), "-case", "case.json", "-partition", str(PARTITION)]
    if name != "superlu_reference":
        command += recipe + [PREFIX + "solid_block_return", "true", PREFIX + "solid_iterative",
                             str(name != "mumps").lower()]
        if name != "mumps":
            command += [PREFIX + "solid_rtol", "0.001", PREFIX + "solid_near_nullspace", str(bool(near)).lower()]
    return command + solver_options(policy) + [
        "-snes_monitor", "-snes_linesearch_monitor", "-ksp_view_rhs", "binary:outer-rhs.petsc::append",
    ]


def run_arm(out, pieces, recipe, build, meshes, name, near):
    folder = out / name
    folder.mkdir()
    policy = LU if name == "superlu_reference" else FIXED
    result = dict(arm=name, role="untimed_reference" if name == "superlu_reference" else "comparison",
                  source=CANDIDATE, binary=build["binary"], build_receipt=digest(BUILD_RECEIPT),
                  job=os.environ["SLURM_JOB_ID"], steps=STEPS, accepted_steps=[], performance_eligible=False)
    try:
        for file in INPUTS:
            shutil.copyfile(ORIGINAL / file, folder / file)
        require({file: digest(folder / file) for file in INPUTS} == INPUTS, "Case staging changed bytes")
        command = make_command(recipe, name, near, policy)
        (folder / "launch.command").write_text(f"cd {shlex.quote(str(folder))}\n{shlex.join(command)}\n")
        row = dict(arm=name, source=CANDIDATE, compiled_source=CANDIDATE, binary=build["binary"],
                   build_receipt=digest(BUILD_RECEIPT), job=os.environ["SLURM_JOB_ID"], case="B",
                   label="B416", start_step=0, steps=STEPS, ranks=RANKS, policy=policy, profile=policy["profile"],
                   affinity=sorted(os.sched_getaffinity(0)), inputs=INPUTS, partition=pieces,
                   limit_seconds=TIME_LIMIT, rss_limit=RSS_LIMIT, thread_environment={
                       key: os.environ[key] for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
                   })
        capture(result, "launch", lambda: run(folder, command, row, TIME_LIMIT, RSS_LIMIT, trace_rss=True))
        result["status"] = row.get("status")
        result["process_exit_code"] = row.get("exit_code")
        result["process_tree_rss_peak"] = row.get("rss_peak")
        result["elapsed_seconds"] = row.get("T_job")
        result["solve_log_sha256"] = row.get("log_sha256")
        lines = (folder / "solve.log").read_text(errors="replace").splitlines()
        result["accepted_steps"] = [int(step["fsi_step"]) for step in records(lines, "fsi_step=")]
        result["last_corrections"] = records(lines, "linear_residual ")[-3:]
        result["linear_failure_lines"] = [line for line in lines if line.startswith(
            ("linear_iteration_limit", "linear_residual_unavailable", "nonlinear_linear_failure"))]
        capture(result, "first_correction", lambda: first_correction(folder, lines))
        if name != "superlu_reference":
            result["structure"] = solid_status(lines, name, near)
            if not result["structure"]["passed"]:
                result.setdefault("errors", {})["structure"] = "Unexpected structural setup or a recorded structural return failure"
        capture(result, "linear", lambda: audit_corrections(folder, STEPS, RANKS, policy))
        capture(result, "manifest", lambda: output_manifest(folder, STEPS, RANKS, dt=DT, interval=INTERVAL))
        capture(result, "physical", lambda: physical_checks(folder, meshes))
    except Exception as exc:
        result.setdefault("errors", {})["arm"] = f"{type(exc).__name__}: {exc}"
        traceback.print_exc()
    result["complete_individual_gates"] = not result.get("errors")
    save(folder / "qualification.json", result)
    print(f"{name}: {len(result['accepted_steps'])}/{STEPS} steps, process exit "
          f"{result.get('process_exit_code')}, individual gates {result['complete_individual_gates']}", flush=True)
    return result


def historical_reference(pieces, meshes):
    direct, measured = (read(HISTORICAL / name / "window.json") for name in ("lu", "measured"))
    require(direct["job"] == measured["job"] == "608" and measured["qualification"] == "independent_pair_passed"
            and Path(measured["reference_directory"]).resolve() == (HISTORICAL / "lu").resolve()
            and measured["reference_receipt"] == digest(HISTORICAL / "lu/window.json"), "Changed job 608 pairing")
    for name, receipt, policy in (("lu", direct, LU), ("measured", measured, FIXED)):
        folder = HISTORICAL / name
        require(receipt["inputs"] == INPUTS and receipt["partition"] == pieces
                and receipt.get("start_step", 0) == 0 and receipt["ranks"] == RANKS
                and receipt["steps"] == STEPS and receipt["profile"] == policy["profile"]
                and receipt["log_sha256"] == digest(folder / "solve.log"), f"Changed historical {name} window")
        require(audit_corrections(folder, STEPS, RANKS, policy)["dofs"] == ROWS,
                f"Historical {name} row count differs from B416")
        require(output_manifest(folder, STEPS, RANKS, dt=DT, interval=INTERVAL) == receipt["outputs"],
                f"Changed historical {name} output manifest")
    return dict(arm="historical_reference", job="608", path=str(HISTORICAL / "lu"),
                source=direct["compiled_source"], receipt_sha256=digest(HISTORICAL / "lu/window.json"),
                pair_sha256=digest(HISTORICAL / "measured/window.json"),
                comparison=compare_trajectories(HISTORICAL / "measured", HISTORICAL / "lu",
                                                STEPS, meshes, (RANKS, RANKS), FIXED, dt=DT, interval=INTERVAL))


def summarize(result):
    linear = result.get("linear", {})
    return dict(arm=result["arm"], accepted_steps=result["accepted_steps"],
                eligible=result.get("eligible", False), performance_eligible=result["performance_eligible"],
                process_exit_code=result.get("process_exit_code"), errors=result.get("errors", {}),
                near_null_modes=result.get("structure", {}).get("near_null_modes", []),
                structural_failures=result.get("structure", {}).get("failures", []),
                rhs_byte_identical=result.get("first_correction", {}).get("rhs_byte_identical"),
                dofs=linear.get("dofs"), corrections=linear.get("corrections"),
                ksp_iterations=linear.get("ksp_iterations"), max_outer_threshold_fraction=linear.get("max_ratio"),
                validated_references=list(result.get("comparisons", {})),
                qualified_elapsed_seconds=(result.get("elapsed_seconds") if result["performance_eligible"] else None))


def main(out):
    affinity = sorted(os.sched_getaffinity(0))
    require(affinity == list(range(RANKS)), f"Wrong affinity: {affinity}")
    pieces, recipe = prepare_inputs()
    source = source_identity()
    build = build_identity(out)
    save(out / "provenance.json", dict(**source, partition=str(PARTITION), affinity=affinity,
                                      snapshot=str(ORIGINAL), inputs=INPUTS, pieces=pieces, start_step=0,
                                      archive_equation=ARCHIVE_EQUATION, dt=DT, steps=STEPS,
                                      recipes_sha256={path.name: digest(path) for path in (
                                          Path(__file__), out / "run-native-b416.sbatch",
                                          DATA / "fsi-scalable-05/tube_protocol.py",
                                          DATA / "fsi-scalable-05/CALIBRATED-v2.json",
                                      )}))
    meshes = [read_mesh(ORIGINAL / name) for name in ("fluid.msh", "solid.msh")]
    results = [run_arm(out, pieces, recipe, build, meshes, name, near) for name, near in ARMS]
    reference = run_arm(out, pieces, recipe, build, meshes, "superlu_reference", 0)
    historic = {"arm": "historical_reference"}
    capture(historic, "reference", lambda: historical_reference(pieces, meshes))
    save(out / "historical-reference.json", historic)
    references = {}
    if reference["complete_individual_gates"] and reference.get("linear", {}).get("dofs") == ROWS:
        references["same_build_superlu"] = out / "superlu_reference"
    if "reference" in historic:
        references["historical_608_superlu"] = HISTORICAL / "lu"
    for result in results:
        folder = out / result["arm"]
        if result["complete_individual_gates"] and result.get("linear", {}).get("dofs") == ROWS:
            result["comparisons"] = {}
            for label, path in references.items():
                try:
                    result["comparisons"][label] = compare_trajectories(
                        folder, path, STEPS, meshes, (RANKS, RANKS), FIXED, dt=DT, interval=INTERVAL)
                except Exception as exc:
                    result.setdefault("errors", {})[label] = f"{type(exc).__name__}: {exc}"
                    traceback.print_exc()
        result["eligible"] = bool(result.get("comparisons")) and not result.get("errors")
        result["performance_eligible"] = result["eligible"]
        save(folder / "qualification.json", result)
    require(source_identity() == source, "Source identity changed during qualification")
    require(partition_identity() == pieces and {name: digest(ORIGINAL / name) for name in INPUTS} == INPUTS,
            "Archived native inputs changed during qualification")
    require(digest(BINARY) == build["binary"], "Release executable changed during qualification")
    summary = dict(job=os.environ["SLURM_JOB_ID"], source=source, arms=[summarize(row) for row in results],
                   same_build_reference=summarize(reference),
                   historical_reference=historic.get("reference", {}).get("path"),
                   historical_reference_errors=historic.get("errors", {}),
                   elapsed_scope="Instrumented native qualification, including the same RHS viewer in all three arms")
    save(out / "native-summary.json", summary)
    print(json.dumps(summary, indent=2), flush=True)
    return 0 if all(row["eligible"] for row in results) else 2


if __name__ == "__main__":
    if sys.argv[1] == "--imports-only":
        print("Native B416 audit imports ready")
    else:
        sys.exit(main(Path(sys.argv[1])))
