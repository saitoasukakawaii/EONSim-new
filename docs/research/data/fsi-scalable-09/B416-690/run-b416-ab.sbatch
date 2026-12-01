#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=00:30:00
#SBATCH --job-name=fsi09-b416-ab
#SBATCH --chdir=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv
#SBATCH --output=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/slurm-b416-%j.stdout
#SBATCH --error=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/slurm-b416-%j.stderr

set -euo pipefail
test "$#" -eq 2
candidate=$1
build_job=$2
root=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv
src=/home/shuoxing/workspace/fsi-scalable-08-runs/analysis-d5fdcb6
build="$root/build-release"
base_receipt="$build/build-receipt-$build_job.json"
out="$root/B416-$SLURM_JOB_ID"
pin="$out/pinned-build"
python="$HOME/miniforge/envs/moose/bin/python"
driver="$src/docs/research/data/fsi-scalable-08/block_replay.py"
capture="$src/docs/research/data/fsi-scalable-07/capture.py"
gate="$src/docs/research/data/fsi-scalable-08/frozen_gate.py"
export PATH=/opt/software/openmpi-4.1.8-gcc-11.5.0/bin:/opt/software/gcc-11.5.0/bin:/opt/software/make-4.4-gcc-4.8.5/bin:/opt/software/cmake-3.25.1/bin:/opt/software/slurm-20.02/bin:$PATH
export LD_LIBRARY_PATH=/opt/software/gcc-11.5.0/lib64:/opt/software/openmpi-4.1.8-gcc-11.5.0/lib:/opt/software/openblas-0.3.29-gcc-11.5.0/lib
export PYTHONPATH="$src/tests:$HOME/workspace/fsi-scalable-06-runs/formal-python/site"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
export PETSC_DIR="$HOME/software/petsc-3.23.7" PETSC_ARCH=arch-linux-c-opt
export PKG_CONFIG_PATH="$PETSC_DIR/$PETSC_ARCH/lib/pkgconfig"
unset CFLAGS CXXFLAGS CPPFLAGS LDFLAGS PETSC_OPTIONS PETSC_OPTIONS_YAML PYTHONOPTIMIZE
cd "$src"
mkdir "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
mkdir "$pin"
test "$(git rev-parse refs/eonsim/qualification/fsi-scalable-09)" = "$candidate"
git diff --exit-code "$candidate" --
git rev-parse "$candidate" "$candidate^{tree}" >"$out/source-and-tree.txt"
sha256sum "$driver" "$capture" "$gate" >"$out/driver-scripts.sha256"
scontrol show job -o "$SLURM_JOB_ID" >"$out/allocation.txt"
taskset -c 0-31 "$python" -B -c 'import os; a=sorted(os.sched_getaffinity(0)); assert a==list(range(32)); print(a)' >"$out/affinity.txt"
cp -p -- "$build/libeonsim_core.a" "$pin/"
"$python" -B - "$src" "$pin" "$base_receipt" "$candidate" "$build_job" >"$out/replay-build.log" 2>&1 <<'FSI09_PIN_REPLAY'
import json
from pathlib import Path
import sys

source, output, base = map(Path, sys.argv[1:4])
candidate, build_job = sys.argv[4:]
data = source / 'docs/research/data'
sys.path.insert(0, str(data / 'fsi-scalable-07'))
from capture import build_replay, digest, recipe

receipt = json.loads(base.read_text())
archive = output / 'libeonsim_core.a'
assert receipt['source'] == candidate and str(receipt['job']) == build_job
assert receipt['mode'] == 'Release' and receipt['petsc'] == '3.23.7'
assert receipt['archive'] == digest(archive)
launcher, flags, snapshot, partition, pins = recipe('B416')
with (output.parent / 'original-inputs.json').open('x') as file:
    json.dump(dict(snapshot=str(snapshot), original_saved_iterate=digest(snapshot/'iterate.petsc'),
                   starting_iterate='zero', partition_path=str(partition), launcher=launcher,
                   frozen_options=flags, **pins), file, indent=2)
    file.write('\n')
commands = build_replay(output, archive)
receipt['release_receipt_sha256'] = digest(base)
receipt['frozen_replay'] = dict(sha256=digest(output/'replay_c'), compile=commands,
                                translation_unit_sha256=digest(data/'fsi-scalable-05/replay_c.cpp'))
with (output/'build-receipt.json').open('x') as file:
    json.dump(receipt, file, indent=2)
    file.write('\n')
print(json.dumps(receipt['frozen_replay'], indent=2))
FSI09_PIN_REPLAY
ldd "$pin/replay_c" >"$out/replay-runtime.txt"
! grep -q 'not found' "$out/replay-runtime.txt"
grep -F "libpetsc.so.3.23 => $PETSC_DIR/$PETSC_ARCH/lib/" "$out/replay-runtime.txt"
grep -F 'libmpi.so.40 => /opt/software/openmpi-4.1.8-gcc-11.5.0/lib/' "$out/replay-runtime.txt"
sha256sum "$pin/build-receipt.json" "$pin/libeonsim_core.a" "$pin/replay_c" >"$out/build-and-replay.sha256"

run_arm() {
    local name=$1
    shift
    local status=0
    local -a command=(taskset -c 0-31 "$python" -B "$driver" B416 "$pin/build-receipt.json" "$out/$name"
                      --solver gmres_gamg --solid-rtol 1e-3 --capture-script "$capture" --gate-script "$gate" "$@")
    test ! -e "$out/$name"
    printf '%q ' "${command[@]}" >"$out/$name.command"
    printf '\n' >>"$out/$name.command"
    "${command[@]}" >"$out/$name.stdout" 2>"$out/$name.stderr" || status=$?
    printf '%s\n' "$status" >"$out/$name.exit-code"
}

run_arm B416_baseline
run_arm B416_near_nullspace --solid-near-nullspace

"$python" -B - "$out" <<'FSI09_PIN_PAIR'
import hashlib
import json
from pathlib import Path
import sys

root = Path(sys.argv[1])
names = ('B416_baseline','B416_near_nullspace')
keys = ('case','ranks','affinity','threads','compiled_source','source','library','build_receipt',
        'inputs','partition','history_sha256','policy','levels','binary')
flag = '-rcr_bulk_monolithic_mg_solid_near_nullspace'
caps = []
gates = []
for name in names:
    capfile = root/name/'capture.json'
    caps.append(json.loads(capfile.read_text()) if capfile.is_file() else None)
    gatefile = root/name/'frozen-gate.json'
    gates.append(json.loads(gatefile.read_text()) if gatefile.is_file() else None)

def normalized(command, enabled):
    cmd = list(command)
    assert cmd.count(flag) == int(enabled)
    if enabled:
        i = cmd.index(flag)
        assert cmd[i+1] == 'true'
        del cmd[i:i+2]
    cmd[7],cmd[11] = '<verified replay executable>','<arm-specific result>'
    return cmd

equal = False
if all(caps):
    a,b = caps
    equal = (all(a[key]==b[key] for key in keys)
             and normalized(a['command'],False) == normalized(b['command'],True))
pass_arms = {name:bool(gate and gate['eligible']) for name,gate in zip(names,gates)}
with (root/'pair.json').open('x') as file:
    json.dump(dict(case='B416', job=root.name.split('-')[-1], identities_match=equal,
                   common_identities={key:caps[0][key] for key in keys} if equal else None,
                   gate_eligible=pass_arms, near_null_modes=[gate['solid_near_null_modes'] if gate else None for gate in gates],
                   wrapper_exit={name:int((root/(name+'.exit-code')).read_text()) for name in names}),
              file, indent=2)
    file.write('\n')
if not equal:
    raise SystemExit(2)
if not all(pass_arms.values()):
    raise SystemExit(1)
FSI09_PIN_PAIR
