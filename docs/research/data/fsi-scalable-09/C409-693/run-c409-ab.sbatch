#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=00:30:00
#SBATCH --job-name=fsi09-c409-ab
#SBATCH --chdir=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv
#SBATCH --output=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/slurm-c409-%j.stdout
#SBATCH --error=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/slurm-c409-%j.stderr
set -euo pipefail
umask 077
root=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv
src=/home/shuoxing/workspace/fsi-scalable-08-runs/analysis-d5fdcb6
data="$src/docs/research/data"
build="$root/build-release"
prior="$root/B416-690/pinned-build"
out="$root/C409-$SLURM_JOB_ID"
pin="$out/pinned-build"
python="$HOME/miniforge/envs/moose/bin/python"
driver="$data/fsi-scalable-08/block_replay.py"
capture="$data/fsi-scalable-07/capture.py"
gate="$data/fsi-scalable-08/frozen_gate.py"
candidate=fea7e3e6792594c347278fd9fd031e59e22b4e41
candidate_tree=cd6f16e2196846259f7e7a0a480231c9a39fc832
compile_source=96dad2fb20bb718a540cfb8d459663c8d42db939
host_base=56c215030c16097ce01b048f3277ffcc1f935ab3
host_ref=refs/heads/codex/fsi-scalable-09-solid-near-nullspace-review
candidate_ref=refs/eonsim/qualification/fsi-scalable-09
mpi=/opt/software/openmpi-4.1.8-gcc-11.5.0
gcc=/opt/software/gcc-11.5.0
export PATH="$mpi/bin:$gcc/bin:/opt/software/make-4.4-gcc-4.8.5/bin:/opt/software/cmake-3.25.1/bin:/opt/software/slurm-20.02/bin:$PATH"
export LD_LIBRARY_PATH="$gcc/lib64:$mpi/lib:/opt/software/openblas-0.3.29-gcc-11.5.0/lib"
export PYTHONPATH="$src/tests:$HOME/workspace/fsi-scalable-06-runs/formal-python/site"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
export PETSC_DIR="$HOME/software/petsc-3.23.7" PETSC_ARCH=arch-linux-c-opt
export PKG_CONFIG_PATH="$PETSC_DIR/$PETSC_ARCH/lib/pkgconfig"
unset CFLAGS CXXFLAGS CPPFLAGS LDFLAGS PETSC_OPTIONS PETSC_OPTIONS_YAML PYTHONOPTIMIZE PYTHONHOME
test "$(hostname -s)" = node01
test "$SLURM_JOB_PARTITION" = debug
test "$SLURM_JOB_NUM_NODES" = 1
test "$SLURM_NTASKS" = 64
test "$SLURM_CPUS_PER_TASK" = 1
mkdir "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
mkdir "$pin"
cp -- "$root/run-c409-ab.sbatch" "$out/"
printf '%s\n' "$out"
cd "$src"

source_identity() {
    test "$(git symbolic-ref HEAD)" = "$host_ref"
    test "$(git rev-parse HEAD)" = "$host_base"
    test "$(git rev-parse --verify "$candidate_ref")" = "$candidate"
    test "$(git rev-parse "$candidate^{tree}")" = "$candidate_tree"
    git diff-index --cached --quiet "$candidate" --
    git diff-files --quiet --
    test -z "$(git ls-files --others --exclude-standard)"
    test "$(git diff --name-only "$compile_source" "$candidate")" = tests/verify_monolithic_fsi_mg.cpp
    printf 'host_ref=%s\nhost_base=%s\ncandidate_ref=%s\ncandidate=%s\ntree=%s\ncompile_source=%s\n' \
        "$host_ref" "$host_base" "$candidate_ref" "$candidate" "$candidate_tree" "$compile_source"
}
source_identity >"$out/source-and-tree.txt"
scontrol show job -o "$SLURM_JOB_ID" >"$out/allocation.txt"
taskset -c 0-63 "$python" -B -c 'import os; a=sorted(os.sched_getaffinity(0)); assert a==list(range(64)); print(a)' >"$out/affinity.txt"
printf '%s  %s\n' \
    5bb8aa3e8b807e34419ea130a967731dc8b5ad38d62822990296977ddf99ba60 "$driver" \
    38ee94f36ca3e6ee9d94fb80e2cd42afbd7dfec6379e110906a52b66f780d83f "$capture" \
    c08d117c8a62240295482935c226f203bfeb1167c3fd2dd976af329965c400ff "$gate" >"$out/driver-scripts.sha256"
sha256sum -c "$out/driver-scripts.sha256"
exec 9<"$gate"
gate_fd="/proc/$$/fd/9"
test "$gate" -ef "$gate_fd"
sha256sum "$gate_fd" >"$out/gate-fd.sha256"
test "$(cut -d ' ' -f 1 "$out/gate-fd.sha256")" = c08d117c8a62240295482935c226f203bfeb1167c3fd2dd976af329965c400ff

"$python" -B - "$src" "$pin" "$build" "$prior" "$candidate" "$candidate_tree" "$compile_source" <<'C409_PIN'
import json
import shutil
import sys
from pathlib import Path

src, pin, build, prior = map(Path, sys.argv[1:5])
candidate, tree, compile_source = sys.argv[5:]
data = src / "docs/research/data"
sys.path.insert(0, str(data / "fsi-scalable-07"))
from capture import digest, recipe

def read(path):
    return json.loads(path.read_text())

def save(path, value):
    with path.open("x") as f:
        json.dump(value, f, indent=2, allow_nan=False)
        f.write("\n")

original_receipt = prior / "build-receipt.json"
current_receipt = build / "build-receipt-691.json"
compile_receipt = build / "build-receipt-689.json"
assert digest(original_receipt) == "be39bd131f073da314afa5de3f061fb8413f17869dfb59eebdf54c76602130b8"
assert digest(current_receipt) == "3899e4aece1416941d3fcae7f7a0df01dfd215ea25af27477883cfc7c0d1a2df"
assert digest(compile_receipt) == "ab92655b09dfd83cedbe6b4024cb7cf3a461d094513676ef8625b03ae6143e99"
old, current, compiled = map(read, (original_receipt, current_receipt, compile_receipt))
assert current["source"] == candidate and current["tree"] == tree and current["qualification"] == "passed"
assert old["source"] == compiled["source"] == compile_source and old["tree"] == compiled["tree"]
assert old["release_receipt_sha256"] == digest(compile_receipt)
for receipt in (old, current, compiled):
    assert (receipt["mode"], receipt["petsc"], receipt["petsc_scalar"], receipt["mpi"]) == (
        "Release", "3.23.7", "real double", "Open MPI 4.1.8")
    assert receipt["archive"] == digest(prior / "libeonsim_core.a") == digest(build / "libeonsim_core.a")
    assert receipt["binary"] == digest(build / "eonsim")
    for key in ("petsc", "mpi"):
        assert digest(Path(receipt[f"{key}_library"])) == receipt[f"{key}_library_sha256"]
replay = dict(old["frozen_replay"])
assert replay["sha256"] == digest(prior / "replay_c") == "39de9ae4c4a089e4b196a724a56f1db8e788367c3d2fdc70ea7f0a2744ffd2dc"
assert replay["translation_unit_sha256"] == digest(data / "fsi-scalable-05/replay_c.cpp")
replay.update(compile_source=compile_source, compile_tree=compiled["tree"], build_job="689",
              reuse_job="690", origin_receipt_sha256=digest(original_receipt),
              compile_release_receipt_sha256=digest(compile_receipt))
for name, expected in (("libeonsim_core.a", current["archive"]), ("replay_c", replay["sha256"])):
    shutil.copy2(prior / name, pin / name)
    assert digest(pin / name) == expected
launcher, flags, snapshot, partition, pins = recipe("C409")
assert launcher == ["/opt/software/openmpi-4.1.8-gcc-11.5.0/bin/orterun",
                    "--map-by", "core", "--bind-to", "core", "-n", "64"]
workspace = Path.home() / "workspace"
assert snapshot == workspace / "fsi-scalable-03-runs/C-first-64"
assert partition == workspace / "fsi-scalable-02-runs/C20-fixed/partition"
assert len(pins["partition"]) == 65
for flag, value in (("-ksp_max_it", "500"), ("-ksp_gmres_restart", "100"),
                    ("-ksp_rtol", "1e-6"), ("-ksp_atol", "1e-23")):
    assert flags[flags.index(flag) + 1] == value
save(pin.parent / "original-inputs.json", dict(case="C409", rows=924953, snapshot=str(snapshot),
     starting_iterate="zero", partition_path=str(partition), launcher=launcher, frozen_options=flags,
     process_tree_wall_seconds=420, process_tree_rss_limit_bytes=140 * 2**30, **pins))
current.update(release_receipt_sha256=digest(current_receipt), frozen_replay=replay)
save(pin / "build-receipt.json", current)
shutil.copy2(original_receipt, pin.parent / "original-replay-receipt-690.json")
shutil.copy2(current_receipt, pin.parent / "qualified-release-receipt-691.json")
C409_PIN
ldd "$pin/replay_c" >"$out/replay-runtime.txt"
! grep -q 'not found' "$out/replay-runtime.txt"
grep -F "libpetsc.so.3.23 => $PETSC_DIR/$PETSC_ARCH/lib/" "$out/replay-runtime.txt"
grep -F "libmpi.so.40 => $mpi/lib/" "$out/replay-runtime.txt"
sha256sum "$pin/build-receipt.json" "$pin/libeonsim_core.a" "$pin/replay_c" >"$out/build-and-replay.sha256"

run_arm() {
    local name=$1 status=0
    shift
    test "$gate" -ef "$gate_fd"
    sha256sum -c "$out/driver-scripts.sha256"
    local -a cmd=(taskset -c 0-63 "$python" -B "$driver" C409 "$pin/build-receipt.json" "$out/$name"
                  --solver gmres_gamg --solid-rtol 1e-3 --capture-script "$capture" --gate-script "$gate" "$@")
    printf '%q ' "${cmd[@]}" >"$out/$name.command"
    printf '\n' >>"$out/$name.command"
    "${cmd[@]}" >"$out/$name.stdout" 2>"$out/$name.stderr" || status=$?
    printf '%s\n' "$status" >"$out/$name.exit-code"
    printf '%s exited %s\n' "$name" "$status"
}

run_arm C409_baseline
run_arm C409_near_nullspace --solid-near-nullspace
source_identity >"$out/source-after.txt"
cmp "$out/source-and-tree.txt" "$out/source-after.txt"
test "$gate" -ef "$gate_fd"
sha256sum -c "$out/driver-scripts.sha256"
sha256sum -c "$out/build-and-replay.sha256"

"$python" -B - "$out" <<'C409_PAIR'
import hashlib
import json
import sys
import traceback
from pathlib import Path

root = Path(sys.argv[1])
names = ("C409_baseline", "C409_near_nullspace")
keys = ("case", "ranks", "affinity", "threads", "compiled_source", "source", "library", "build_receipt",
        "inputs", "partition", "history_sha256", "policy", "levels", "binary")
flag = "-rcr_bulk_monolithic_mg_solid_near_nullspace"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(path):
    return json.loads(path.read_text()) if path.is_file() else None

def normalized(command, folder, enabled):
    cmd = list(command)
    assert cmd.count(flag) == int(enabled)
    if enabled:
        index = cmd.index(flag)
        assert cmd[index + 1] == "true"
        del cmd[index:index + 2]
    assert cmd[7] == str(folder / "replay_c") and cmd[11] == str(folder / "iterate.petsc")
    assert cmd.count("-log_view") == 1
    log_index = cmd.index("-log_view") + 1
    assert cmd[log_index] == f":{folder / 'solid-events.csv'}:ascii_csv"
    cmd[7], cmd[11], cmd[log_index] = "<arm replay>", "<arm iterate>", ":<arm solid events>:ascii_csv"
    return cmd

receipt_path = root / "pinned-build/build-receipt.json"
receipt = read(receipt_path)
origin = read(root / "original-inputs.json")
captures = []
commands = []
arms = {}
errors = {}
for index, name in enumerate(names):
    folder = root / name
    cap_path = folder / "capture.json"
    cap, gate = read(cap_path), read(folder / "frozen-gate.json")
    exit_code = int((root / f"{name}.exit-code").read_text())
    arms[name] = dict(wrapper_exit=exit_code, capture=cap.get("capture") if cap else None,
                      capture_failure=cap.get("failure") if cap else None,
                      gate_eligible=bool(gate and gate["eligible"]),
                      near_null_modes=gate.get("solid_near_null_modes") if gate else None,
                      outer=gate.get("outer") if gate else None,
                      rejected=gate.get("rejected_solid_returns") if gate else None)
    try:
        assert cap is not None, "No capture receipt"
        assert cap["case"] == "C409" and int(cap["ranks"]) == 64 and cap["affinity"] == list(range(64))
        assert cap["inputs"] == origin["inputs"] and cap["partition"] == origin["partition"]
        assert cap["history_sha256"] == origin["history_sha256"]
        assert cap["source"] == cap["compiled_source"] == receipt["source"]
        assert cap["library"] == receipt["archive"] and cap["build_receipt"] == sha(receipt_path)
        assert cap["binary"] == receipt["frozen_replay"]["sha256"] == sha(folder / "replay_c")
        assert cap["command"][:7] == origin["launcher"]
        assert cap["command"][8:10] == [origin["snapshot"], origin["partition_path"]]
        captures.append(cap)
        commands.append(normalized(cap["command"], folder, bool(index)))
        if gate:
            assert gate["capture_sha256"] == sha(cap_path)
            assert gate["binary"] == cap["binary"] and gate["build_receipt"] == cap["build_receipt"]
            assert gate["solid_near_nullspace"] == bool(index)
        assert not arms[name]["gate_eligible"] or exit_code == 0
    except Exception as exc:
        traceback.print_exc()
        errors[name] = f"{type(exc).__name__}: {exc}"

match = (not errors and len(captures) == 2 and len(commands) == 2
         and all(captures[0][key] == captures[1][key] for key in keys) and commands[0] == commands[1])
result = dict(case="C409", job=root.name.split("-")[-1], identities_match=bool(match),
              common_identities={key: captures[0][key] for key in keys} if match else None,
              normalized_commands=dict(zip(names, commands)) if len(commands) == 2 else commands,
              normalization_errors=errors, arms=arms,
              replay_compile_source=receipt["frozen_replay"]["compile_source"],
              replay_sha256=receipt["frozen_replay"]["sha256"])
with (root / "pair.json").open("x") as handle:
    json.dump(result, handle, indent=2, allow_nan=False)
    handle.write("\n")
print(json.dumps(dict(identities_match=match, arms=arms, normalization_errors=errors), indent=2))
sys.exit(2 if not match else (0 if all(arm["gate_eligible"] for arm in arms.values()) else 1))
C409_PAIR
