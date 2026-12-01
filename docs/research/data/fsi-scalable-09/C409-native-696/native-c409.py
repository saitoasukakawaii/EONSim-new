"""Run the original C409 nonlinear window and qualify it against the archived 588/593 pair."""
import json
import math
import os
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
sys.path[:0] = [str(DATA / f"fsi-scalable-{stage}") for stage in ("07", "05", "02", "04")]
from capture import recipe
from paired_tube import compare, digest, physical, read_mesh, run, save
from scale_c import read_bindings
from tube_checkpoint import checkpoint_receipt
from tube_protocol import audit_corrections, compare_trajectories, output_manifest, records, select, solver_options

RANKS, ROWS, STEPS, INTERVAL, DT = 64, 924953, 20, 4, 0.03125
WALL, RSS = 1500, 140 * 2**30
CANDIDATE = "fea7e3e6792594c347278fd9fd031e59e22b4e41"
TREE = "cd6f16e2196846259f7e7a0a480231c9a39fc832"
HOST_BASE = "56c215030c16097ce01b048f3277ffcc1f935ab3"
HOST_BRANCH = "codex/fsi-scalable-09-solid-near-nullspace-review"
CANDIDATE_REF = "refs/eonsim/qualification/fsi-scalable-09"
BUILD = ROOT / "build-release"
ELF = BUILD / "eonsim"
BUILD_RECEIPT = BUILD / "build-receipt-691.json"
ARCHIVE = WORK / "fsi-scalable-03-runs/C-first-64"
PARTITION = WORK / "fsi-scalable-02-runs/C20-fixed/partition"
FROZEN = ROOT / "C409-693/C409_near_nullspace/frozen-gate.json"
REF_LU = WORK / "fsi-scalable-06-runs/C20-LU-588"
REF_PAIR = WORK / "fsi-scalable-06-runs/C20-comm-593/baseline"
REF_LU_SHA = "2cd7b1257f15b9037f63c69c3b0d46fc61fc0225bd9bd70324d8879d6e64174e"
REF_PAIR_SHA = "8a02b8359bb4412c9ba91b2f92432768745670433bdd43e5355ac23a656d3add"
FIXED = select("CALIBRATED-v2", "fixed-1e-6")
LU = select("CALIBRATED-v2", "lu")
PREFIX = "-rcr_bulk_monolithic_mg_"


def need(ok, reason):
    if not ok:
        raise ValueError(reason)


def read(path):
    return json.loads(path.read_text())


def pin(path, expected):
    need(digest(path) == expected, f"Changed evidence: {path}")
    return read(path)


def member_hashes(directory, names):
    return {name: digest(directory / name) for name in names}


def source_identity():
    def git(*args):
        return subprocess.check_output(["git", *args], cwd=SOURCE, text=True).strip()
    source = dict(source=git("rev-parse", CANDIDATE_REF), tree=git("rev-parse", f"{CANDIDATE}^{{tree}}"),
                  host_branch=git("symbolic-ref", "--short", "HEAD"), host_base=git("rev-parse", "HEAD"))
    need(tuple(source.values()) == (CANDIDATE, TREE, HOST_BRANCH, HOST_BASE), f"Changed candidate or host ref: {source}")
    subprocess.run(["git", "diff-index", "--cached", "--quiet", CANDIDATE, "--"], cwd=SOURCE, check=True)
    subprocess.run(["git", "diff-files", "--quiet", "--"], cwd=SOURCE, check=True)
    need(not git("ls-files", "--others", "--exclude-standard"), "Untracked source files")
    return source


def verify_artifact_identity(build, evidence):
    need(build["source"] == CANDIDATE and build["tree"] == TREE and build["qualification"] == "passed"
         and (build["mode"], build["petsc"], build["petsc_scalar"], build["mpi"]) ==
         ("Release", "3.23.7", "real double", "Open MPI 4.1.8"), "Wrong qualified Release")
    need(digest(ELF) == build["binary"] and digest(BUILD / "libeonsim_core.a") == build["archive"],
         "Changed production artifacts")
    text = subprocess.check_output(["ldd", str(ELF)], text=True)
    (evidence / "eonsim.ldd.txt").write_text(text)
    need("not found" not in text, "Unresolved library")
    for key, soname in (("petsc", "libpetsc.so"), ("mpi", "libmpi.so")):
        linked = next(line.split()[2] for line in text.splitlines() if line.lstrip().startswith(soname))
        path = Path(linked).resolve()
        need(path == Path(build[f"{key}_library"]) and digest(path) == build[f"{key}_library_sha256"],
             f"Changed linked {key} library")


def verify_reference(folder, receipt, inputs, pieces, policy):
    need(receipt["inputs"] == member_hashes(folder, inputs) == inputs and receipt["partition"] == pieces
         and receipt["start_step"] == 0 and receipt["steps"] == STEPS and receipt["ranks"] == RANKS
         and receipt["accepted_steps"] == list(range(1, STEPS + 1))
         and receipt["profile"] == policy["profile"] and receipt["policy"] == policy
         and receipt["log_sha256"] == digest(folder / "solve.log"), f"Incompatible historical reference: {folder}")
    epochs = receipt["outputs"]["phase_hashes"]
    need(len(epochs) == 2 * (STEPS // INTERVAL), f"Unexpected historical output phase count: {folder}")


def with_reference_audit(folder, receipt, policy):
    audit = audit_corrections(folder, STEPS, RANKS, policy)
    need(audit["dofs"] == ROWS, f"Changed historical equation size: {folder}")
    manifest = output_manifest(folder, STEPS, RANKS, dt=DT, interval=INTERVAL)
    need(manifest == receipt["outputs"], f"Historical output manifest changed: {folder}")
    return dict(dofs=audit["dofs"], corrections=audit["corrections"], max_ratio=audit["max_ratio"],
                receipt_sha256=digest(folder / "window.json"), solve_log_sha256=receipt["log_sha256"],
                phase_count=STEPS // INTERVAL, path=str(folder), job=receipt["job"])


def run_check(result, name, action):
    try:
        result[name] = action()
    except Exception as exc:
        result.setdefault("errors", {})[name] = f"{type(exc).__name__}: {exc}"
        print(f"{name}: {result['errors'][name]}", flush=True)
        traceback.print_exc()


def first_identity(folder, lines, archived, gate):
    collection = folder / "outer-rhs.petsc"
    roots = [row for row in records(lines, "solver_node ")
             if row.get("rank") == "0" and row.get("path") == "root" and "operator_rows" in row]
    start = [row for tag in ("linear_residual ", "linear_iteration_limit_residual ")
             for row in records(lines, tag) if row.get("solve") == "1"]
    first = folder / "first-outer-rhs.petsc"
    with collection.open("rb") as f:
        header = f.read(8)
        kind, size = struct.unpack(">ii", header)
        need(kind == 1211214 and size == ROWS, f"Wrong native first RHS class or dimension: {kind}, {size}")
        vec = f.read(8 * size)
    need(len(vec) == 8 * size, "Truncated native first RHS")
    first.write_bytes(header + vec)
    identity = dict(rows=size, rhs_sha256=digest(first), archived_rhs_sha256=archived["inputs"]["rhs.petsc"],
                    logged_first_correction=start[:1], logged_first_root=roots[:1])
    identity["byte_identical"] = identity["rhs_sha256"] == identity["archived_rhs_sha256"]
    save(folder / "first-correction.json", identity)
    need(identity["byte_identical"], "First native RHS differs from archived 409")
    if start:
        need(math.isclose(float(start[0]["rhs_norm"]), gate["rhs_norm"], rel_tol=1e-14, abs_tol=0),
             "Logged original first RHS norm differs from frozen gate")
    if roots:
        need(int(roots[0]["operator_rows"]) == ROWS, "Live first root operator size differs from 409")
    return identity


def structure_evidence(lines):
    blocks = records(lines, "mg_solid_block ")
    rejected = records(lines, "mg_solid_failure ")
    mode_counts = sorted({int(row.get("near_null_modes", "0")) for row in blocks})
    first = blocks[0] if blocks else None
    checked = bool(first) and int(first["rows"]) == 186615 and all(
        row.get("solver") == "gmres_gamg" and float(row["rtol"]) == 1e-3
        and int(row.get("near_null_modes", "0")) > 0 for row in blocks)
    return dict(first_setup=first, setups=len(blocks), mode_counts=mode_counts,
                rejected_returns=rejected, passed=checked and not rejected)


def original_flags(flags):
    duplicate_keys = {"-ksp_type", "-ksp_pc_side", "-ksp_norm_type", "-ksp_rtol", "-ksp_atol"}
    standalone = {"-linear_report", "-solver_report", "-options_view", "-skip_petscrc"}
    clean = []
    i = 0
    while i < len(flags):
        if flags[i] in duplicate_keys:
            i += 2
            continue
        if flags[i] not in standalone:
            clean.append(flags[i])
        i += 1
    need(clean[clean.index("-ksp_max_it") + 1] == "500"
         and clean[clean.index("-ksp_gmres_restart") + 1] == "100", "Changed frozen outer window")
    return clean


def physical_gates(folder, meshes):
    state = physical(folder, "eon", meshes, STEPS, RANKS, write=True, dt=DT, interval=INTERVAL)
    checks = compare(state, state)
    need(all(math.isfinite(v) and 0 <= v <= 1 for v in checks.values()), "A per-run physical gate failed")
    return checks


def main(out):
    job = os.environ["SLURM_JOB_ID"]
    affinity = sorted(os.sched_getaffinity(0))
    need(affinity == list(range(RANKS)), f"Wrong CPU mask: {affinity}")
    source = source_identity()
    build = pin(BUILD_RECEIPT, "3899e4aece1416941d3fcae7f7a0df01dfd215ea25af27477883cfc7c0d1a2df")
    verify_artifact_identity(build, out)
    gate = pin(FROZEN, "c58d18dbe5d5e508ed7327e7e7cc4a0d6506c833a92247091de6a90a5414bb39")
    need(gate["case"] == "C409" and gate["job"] == "693" and gate["source"] == CANDIDATE
         and gate["eligible"] and gate["solid_near_null_modes"] == [6], "C409 frozen gate is ineligible")
    launcher, flags, snapshot, partition, frozen = recipe("C409")
    need(snapshot == ARCHIVE and partition == PARTITION and launcher[-1] == str(RANKS), "Wrong C409 recipe")
    original = pin(ARCHIVE / "diagnosis.json", "00e69d7e99975abec797ebacd413b81615295f06bd76181b24d66c6d9df7ee86")
    inputs, pieces = original["inputs"], original["partition"]
    need(inputs == member_hashes(ARCHIVE, inputs) and pieces == frozen["partition"]
         and len(pieces) == RANKS + 1, "Physical C409 inputs differ from the archived system")
    window = read(ARCHIVE / "case.json")["fsi"]
    need((window["steps"], window["dt"], window["output_interval"]) == (STEPS, DT, INTERVAL), "Wrong physical window")
    lu, pair = pin(REF_LU / "window.json", REF_LU_SHA), pin(REF_PAIR / "window.json", REF_PAIR_SHA)
    need(pair["qualification"] == "independent_pair_passed" and pair["reference_receipt"] == REF_LU_SHA
         and Path(pair["reference_directory"]).resolve() == REF_LU.resolve(), "Unproven historical LU qualification")
    for folder, pair_receipt, policy in ((REF_LU, lu, LU), (REF_PAIR, pair, FIXED)):
        verify_reference(folder, pair_receipt, inputs, pieces, policy)
    shutil.copyfile(BUILD_RECEIPT, out / "build-receipt-691.json")
    shutil.copyfile(FROZEN, out / "frozen-gate-693.json")
    shutil.copyfile(REF_LU / "window.json", out / "historical-reference-588.json")
    shutil.copyfile(REF_PAIR / "window.json", out / "historical-pair-593.json")
    save(out / "provenance.json", dict(**source, job=job, inputs=inputs, partition=str(partition),
         pieces=pieces, original_case=str(snapshot), history=frozen, first_solve_archive_job="409",
         affinity=affinity, ranks=RANKS, start_step=0, steps=STEPS, dt=DT,
         output_phases=list(range(INTERVAL, STEPS + 1, INTERVAL)), solver_wall_seconds=WALL, rss_limit=RSS,
         references=[str(REF_LU), str(REF_PAIR)], scripts_sha256={p.name: digest(p) for p in (
             Path(__file__), out / "run-native-c409.sbatch", DATA / "fsi-scalable-05/tube_protocol.py",
             DATA / "fsi-scalable-05/CALIBRATED-v2.json", DATA / "fsi-scalable-07/capture.py",
         )}))
    folder = out / "near_nullspace"
    folder.mkdir()
    for name in inputs:
        shutil.copyfile(ARCHIVE / name, folder / name)
    need(member_hashes(folder, inputs) == inputs, "Case staging changed bytes")
    native_launcher = launcher[:5] + ["--report-bindings"] + launcher[5:]
    command = native_launcher + [str(ELF), "-case", "case.json", "-partition", str(partition)] + original_flags(flags)
    command += [
        PREFIX + "solid_block_return", "true", PREFIX + "solid_iterative", "true",
        PREFIX + "solid_near_nullspace", "true", PREFIX + "solid_rtol", "0.001",
    ] + solver_options(FIXED) + [
        "-snes_monitor", "-snes_linesearch_monitor", "-checkpoint", str(folder / "checkpoint"),
        "-ksp_view_rhs", "binary:outer-rhs.petsc::append",
    ]
    (folder / "launch.command").write_text(f"cd {shlex.quote(str(folder))}\n{shlex.join(command)}\n")
    row = dict(job=job, source=CANDIDATE, compiled_source=CANDIDATE, binary=build["binary"],
               build_receipt=digest(BUILD_RECEIPT), case="C", label="C409", policy=FIXED, profile=FIXED["profile"],
               steps=STEPS, start_step=0, ranks=RANKS, affinity=affinity, inputs=inputs, partition=pieces,
               limit_seconds=WALL, rss_limit=RSS, thread_environment={
                   key: os.environ[key] for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")
               })
    result = dict(arm="C409 native near-nullspace", job=job, source=CANDIDATE, eligible=False)
    print("Validated C409 archive and historical reference identities. Launching native candidate.", flush=True)
    run_check(result, "launch", lambda: run(folder, command, row, WALL, RSS, trace_rss=True))
    lines = (folder / "solve.log").read_text(errors="replace").splitlines()
    result.update(process_exit_code=row.get("exit_code"), elapsed_seconds=row.get("T_job"),
                  rss_peak=row.get("rss_peak"), solve_log_sha256=row.get("log_sha256"),
                  accepted_steps=[int(step["fsi_step"]) for step in records(lines, "fsi_step=")],
                  latest_original_residuals=records(lines, "linear_residual ")[-3:],
                  linear_failures=[line for line in lines if line.startswith((
                      "linear_iteration_limit", "linear_residual_unavailable", "nonlinear_linear_failure"))],
                  structure=structure_evidence(lines))
    if not result["structure"]["passed"]:
        result.setdefault("errors", {})["structure"] = "Structural mode provenance or a late structural return was rejected"
    run_check(result, "first_correction", lambda: first_identity(folder, lines, frozen, gate))
    run_check(result, "rank_bindings", lambda: read_bindings("\n".join(lines), RANKS))
    run_check(result, "linear", lambda: audit_corrections(folder, STEPS, RANKS, FIXED))
    if result.get("linear", {}).get("dofs") != ROWS:
        result.setdefault("errors", {})["row_count"] = "No complete original 924953-row correction audit"
    if len(result["accepted_steps"]) == STEPS and row.get("exit_code") == 0:
        meshes = [read_mesh(ARCHIVE / name) for name in ("fluid.msh", "solid.msh")]
        run_check(result, "manifest", lambda: output_manifest(folder, STEPS, RANKS, dt=DT, interval=INTERVAL))
        run_check(result, "checkpoint", lambda: checkpoint_receipt(folder / "checkpoint", STEPS, RANKS))
        run_check(result, "physical", lambda: physical_gates(folder, meshes))
        run_check(result, "reference_lu", lambda: with_reference_audit(REF_LU, lu, LU))
        run_check(result, "reference_partner", lambda: with_reference_audit(REF_PAIR, pair, FIXED))
        if result.get("reference_lu") and result.get("reference_partner"):
            run_check(result, "physical_comparison", lambda: compare_trajectories(
                folder, REF_LU, STEPS, meshes, (RANKS, RANKS), FIXED, dt=DT, interval=INTERVAL))
    run_check(result, "source_after", source_identity)
    run_check(result, "release_after", lambda: need(digest(ELF) == build["binary"], "Executable changed"))
    run_check(result, "inputs_after", lambda: need(
        member_hashes(folder, inputs) == inputs
        and member_hashes(partition, pieces) == pieces
        and set(pieces) == {p.name for p in partition.iterdir() if p.is_file()}, "Physical inputs changed"))
    result["eligible"] = not result.get("errors") and "physical_comparison" in result
    save(folder / "qualification.json", result)
    linear = result.get("linear", {})
    summary = dict(job=job, source=CANDIDATE, eligible=result["eligible"], accepted_steps=result["accepted_steps"],
                   process_exit_code=result["process_exit_code"], first_rhs_byte_identical=
                   result.get("first_correction", {}).get("byte_identical"), structure=result["structure"],
                   dofs=linear.get("dofs"), corrections=linear.get("corrections"),
                   outer_ksp_iterations=linear.get("ksp_iterations"), max_outer_threshold_fraction=linear.get("max_ratio"),
                   max_physical_fraction=max(result.get("physical_comparison", {}).get("physical_gates", {}).values(), default=None),
                   historical_reference=str(REF_LU), qualified_by=str(REF_PAIR),
                   elapsed_seconds=result["elapsed_seconds"] if result["eligible"] else None,
                   process_tree_rss_peak=result["rss_peak"], errors=result.get("errors", {}))
    save(out / "native-summary.json", summary)
    print(json.dumps(summary, indent=2), flush=True)
    return 0 if result["eligible"] else 1


if __name__ == "__main__":
    if sys.argv[1] == "--imports-only":
        print("Native C409 audit imports ready")
    else:
        sys.exit(main(Path(sys.argv[1])))
