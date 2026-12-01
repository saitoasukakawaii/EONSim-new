"""One post-727 RHS-only MS4 replay. Invoke with the archived moose Python -B."""
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

RUNS = Path("/home/shuoxing/workspace/fsi-scalable-10-runs")
PARENT = RUNS / "svfsi-ms4-ownercopy-4AeZVI"
ARCHIVE = RUNS / "svfsi-ms4-7591-k0X2qu"
SEAL = "5555e550f9eaf7b2507596be287b804848b39caa8be3ef71d011a68fcf4364a3"
RTOL = 2e-11
ATOL = 1e-23


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def build(stage):
    """Recompile sealed 726 sources in isolation with exactly one literal changed."""
    src = stage / "src"
    src.mkdir()
    for file in (PARENT / "src").glob("*.f"):
        shutil.copyfile(file, src / file.name)
    shutil.copyfile(PARENT / "ms_projection.f90", stage / "ms_projection.f90")
    driver = src / "native_ms_replay.f"
    before = driver.read_bytes()
    old = b"      ls%relTol=1.e-10_LSRP\n"
    if before.count(old) != 1:
        raise ValueError("unexpected replay source")
    driver.write_bytes(before.replace(old, b"      ls%relTol=2.e-11_LSRP\n"))
    cmds = json.loads((PARENT / "build.json").read_text())
    for cmd in cmds:
        for i, arg in enumerate(cmd):
            if Path(arg).is_relative_to(PARENT):
                cmd[i] = str(stage / Path(arg).relative_to(PARENT))
        if Path(cmd[cmd.index("-o") + 1]).parent != src:
            raise ValueError("unexpected build output")
    save(stage / "build.json", cmds)
    with (stage / "build.log").open("w") as log:
        for cmd in cmds:
            subprocess.run(cmd, cwd=src, stdout=log, stderr=subprocess.STDOUT, check=True)
    return src / "replay"


def metrics(result, rtol):
    native = result["native"]
    threshold = max(ATOL, rtol * native["initial_norm"])
    return dict(iterations=native["iterations"], native_success=result["native_success"],
                scaled_initial=native["initial_norm"], scaled_final=native["final_norm"],
                scaled_relative=native["final_norm"] / native["initial_norm"],
                scaled_threshold=threshold, original_rhs_norm=result["unscaled_rhs_norm"],
                original_threshold=result["original_threshold"],
                owner_norm=result["original_owner_residual_norm"],
                owner_relative=result["original_owner_relative_residual"],
                actual_local_copy_norm=result["actual_local_copy_residual_norm"],
                original_owner_pass=result["original_owner_pass"],
                eligible_frozen_ms4=(result["native_success"] and
                                     native["final_norm"] <= threshold and
                                     result["original_owner_pass"]))


def main():
    job = os.environ["SLURM_JOB_ID"]
    if job == "727" or os.environ.get("SLURM_NTASKS") != "32" or os.environ.get("SLURM_JOB_NUM_NODES") != "1":
        raise RuntimeError("requires a separate 32-task, one-node post-727 allocation")
    cpus = sorted(os.sched_getaffinity(0))
    if len(cpus) < 32:
        raise RuntimeError("requires 32 allocated cores")
    if sha(PARENT / "variant.sha256") != SEAL:
        raise ValueError("726 source manifest differs")
    for folder, manifest in [(PARENT, "variant.sha256"), (ARCHIVE, "diagnostic.sha256"),
                             (ARCHIVE, "baseline.sha256")]:
        subprocess.run(["sha256sum", "--quiet", "-c", manifest], cwd=folder, check=True)
    [previous] = sorted(PARENT.glob("run-726-*/rhs/assessment.json"))
    prior = previous.parent
    run726 = json.loads((prior / "run.json").read_text())
    if (run726["job"] != "726" or run726["arm"] != "rhs" or run726["exit_code"] != 0 or
            run726["binary"] != sha(PARENT / "src/replay")):
        raise ValueError("unexpected 726 RHS receipt")

    repo = Path.home() / "workspace/fsi-scalable-08-runs/analysis-d5fdcb6"
    data = repo / "docs/research/data"
    sys.path[:0] = list(map(str, [PARENT, ARCHIVE, data / "fsi-scalable-05", data / "fsi-scalable-02",
                                  repo / "scripts", repo / "tests", repo / "cases/fsi",
                                  data / "fsi-pressure-faces-2026-11-24", data / "fsi-smooth-load-2026-11-24"]))
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    mpi = "/opt/software/openmpi-4.1.8-gcc-11.5.0"
    os.environ["PATH"] = mpi + "/bin:" + os.environ["PATH"]
    os.environ["LD_LIBRARY_PATH"] = mpi + "/lib:" + os.environ.get("LD_LIBRARY_PATH", "")
    from assess import check, nodes, trace
    from evidence import cap, collect, read
    from paired_tube import run

    os.sched_setaffinity(0, cpus[:1])
    if json.loads(json.dumps(collect())) != read(ARCHIVE / "recovered.json"):
        raise ValueError("archive identity")
    old = read(previous)
    for rank in range(32):
        name = f"ms-4-{rank:03}.raw"
        if sha(prior / name) != sha(cap / name):
            raise ValueError(("726 raw equation differs", rank))
    repeated = check(prior, "rhs")
    for field in ("returned_sha256", "native", "native_success", "original_owner_pass"):
        if repeated[field] != old[field]:
            raise ValueError(("726 RHS return differs", field))
    for field in ("unscaled_rhs_norm", "original_owner_residual_norm", "actual_local_copy_residual_norm"):
        if not math.isclose(repeated[field], old[field], rel_tol=1e-12, abs_tol=0.0):
            raise ValueError(("726 RHS independent recheck differs", field))
    if old["native"]["iterations"] != 797 or not old["native_success"] or old["original_owner_pass"]:
        raise ValueError("unexpected reference outcome")

    stage = Path(tempfile.mkdtemp(prefix=f"svfsi-ms4-rhs-tight-{job}-", dir=RUNS))
    print(stage, flush=True)
    shutil.copyfile(__file__, stage / "handoff.py")
    tmp = stage / "tmp"
    tmp.mkdir()
    os.environ["TMPDIR"] = str(tmp)
    exe = build(stage)
    folder = stage / "rhs"
    folder.mkdir()
    for rank in range(32):
        name = f"ms-4-{rank:03}.raw"
        (folder / name).symlink_to(cap / name)
    cmd = run726["command"]
    if cmd[-3:] != [str(PARENT / "src/replay"), str(cap), "rhs"]:
        raise ValueError("unexpected reference launch")
    os.sched_setaffinity(0, cpus[:32])
    run(folder, [*cmd[:-3], str(exe), str(cap), "rhs"],
        dict(job=job, arm="rhs", native_rtol=RTOL, original_rtol=1e-10, binary=sha(exe),
             reference_assessment=sha(previous), parent_manifest=SEAL,
             driver=sha(stage / "src/native_ms_replay.f"), capture=sha(cap / "ms-snapshot.json")),
        120, 8 * 2**30)
    current = check(folder, "rhs")
    # Archived assessor hardcodes the old *reported* native threshold.
    # Its independent owner-residual calculation and physical gate are reused verbatim.
    current["native_threshold"] = max(ATOL, RTOL * current["native"]["initial_norm"])
    save(folder / "assessment.json", current)
    if (current["native"]["initial_norm"] != old["native"]["initial_norm"] or
            current["unscaled_rhs_norm"] != repeated["unscaled_rhs_norm"] or
            current["original_threshold"] != repeated["original_threshold"] or
            not 797 <= current["native"]["iterations"] <= 2000):
        raise ValueError("inconsistent initial condition, gate or iteration count")
    for rank in nodes:
        name = f"node-{rank:03}.dat"
        baseline, tightened = trace(prior / name), trace(folder / name)
        for key, values in baseline.items():
            if key[1] != "returned" and (key not in tightened or values.tobytes() != tightened[key].tobytes()):
                raise ValueError(("726 recurrence prefix differs", rank, key))
    summary = dict(reference_726=metrics(old, 1e-10), tight_rhs=metrics(current, RTOL),
                   reference=str(prior), same_recorded_recurrence_prefix=True)
    save(stage / "comparison.json", summary)
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
