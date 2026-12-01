#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=01:00:00
#SBATCH --job-name=fsi09-pr89-release
#SBATCH --chdir=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv
#SBATCH --output=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/slurm-build-%j.stdout
#SBATCH --error=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/slurm-build-%j.stderr

set -euo pipefail

fail() {
    printf 'Error: %s\n' "$*" >&2
    exit 1
}

configure_only=0
if [[ ${1:-} == --configure-only ]]; then
    configure_only=1
    shift
fi
[[ $# == 1 && $1 =~ ^[0-9a-f]{40}$ ]] || fail "usage: $0 [--configure-only] FULL_COMMIT_SHA"
source_sha=$1
candidate_ref=refs/eonsim/qualification/fsi-scalable-09
host_branch=codex/fsi-scalable-09-solid-near-nullspace-review
host_base=56c215030c16097ce01b048f3277ffcc1f935ab3

root=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv
source_dir=/home/shuoxing/workspace/fsi-scalable-08-runs/analysis-d5fdcb6
build_dir="$root/build-release"
mpi=/opt/software/openmpi-4.1.8-gcc-11.5.0
gcc=/opt/software/gcc-11.5.0
openblas=/opt/software/openblas-0.3.29-gcc-11.5.0
python=/home/shuoxing/miniforge/envs/moose/bin/python
formal_site=/home/shuoxing/workspace/fsi-scalable-06-runs/formal-python/site
cmake=/opt/software/cmake-3.25.1/bin/cmake
ctest=/opt/software/cmake-3.25.1/bin/ctest

export PATH="$mpi/bin:$gcc/bin:/opt/software/make-4.4-gcc-4.8.5/bin:/opt/software/cmake-3.25.1/bin:/opt/software/slurm-20.02/bin:$PATH"
export LD_LIBRARY_PATH="$gcc/lib64:$mpi/lib:$openblas/lib"
export PETSC_DIR=/home/shuoxing/software/petsc-3.23.7 PETSC_ARCH=arch-linux-c-opt
export PKG_CONFIG_PATH="$PETSC_DIR/$PETSC_ARCH/lib/pkgconfig"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
export OMPI_MCA_hwloc_base_binding_policy=core OMPI_MCA_rmaps_base_mapping_policy=core
export PYTHONPATH="$source_dir/tests:$formal_site"
unset CFLAGS CXXFLAGS CPPFLAGS LDFLAGS PETSC_OPTIONS PETSC_OPTIONS_YAML PYTHONOPTIMIZE PYTHONHOME

[[ $(hostname -s) == node01 ]] || fail "this script requires node01"
if (( ! configure_only )); then
    [[ ${SLURM_JOB_ID:-} =~ ^[0-9]+$ &&
       ${SLURM_NTASKS:-} == 4 &&
       ${SLURM_JOB_NUM_NODES:-} == 1 &&
       ${SLURM_CPUS_PER_TASK:-} == 1 &&
       ${SLURM_JOB_PARTITION:-} == debug ]] || fail "launch with sbatch using the recorded four-task debug layout"
fi

exec 9>"$root/build-release.lock"
flock -n 9 || fail "the Release directory is in use"
if (( configure_only )); then
    out=$(mktemp -d "$root/configure.XXXXXXXX")
else
    out="$root/build-evidence-$SLURM_JOB_ID"
    mkdir "$out"
fi
printf '%s\n' "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT

source_identity() {
    local head branch candidate candidate_tree untracked
    head=$(git rev-parse --verify HEAD)
    branch=$(git symbolic-ref --quiet --short HEAD)
    candidate=$(git rev-parse --verify "$candidate_ref")
    [[ $branch == "$host_branch" && $head == "$host_base" ]] || fail "unexpected host branch/HEAD: $branch $head"
    [[ $candidate == "$source_sha" ]] || fail "$candidate_ref points to $candidate, expected $source_sha"
    candidate_tree=$(git rev-parse --verify "$source_sha^{tree}")
    git diff-index --cached --quiet "$source_sha" -- || fail "source index differs from the launch commit"
    git diff-files --quiet -- || fail "source working tree contains tracked changes"
    untracked=$(git ls-files --others --exclude-standard)
    [[ -z $untracked ]] || fail "source working tree contains untracked files: $untracked"
    printf 'host_branch=%s\nhost_base=%s\ncandidate_ref=%s\nsource=%s\ntree=%s\n' "$branch" "$head" "$candidate_ref" "$candidate" "$candidate_tree"
    git log -1 --format='commit=%H %s' "$source_sha"
}

cd "$source_dir"
source_identity | tee "$out/source-before.txt"
taskset -pc $$ >"$out/affinity.txt"
if (( ! configure_only )); then
    scontrol -o show job "$SLURM_JOB_ID" >"$out/allocation.txt"
fi

{
    pkg_version=$(pkg-config --modversion PETSc)
    mpi_version=$("$mpi/bin/ompi_info" --parsable --all | awk -F: '$1=="ompi" && $2=="version" && $3=="full" {print $4}')
    [[ $pkg_version == 3.23.7 && $mpi_version == 4.1.8 ]] || fail "unexpected PETSc or Open MPI version"
    [[ $(pkg-config --variable=libdir PETSc) == "$PETSC_DIR/$PETSC_ARCH/lib" ]] || fail "foreign PETSc pkg-config library directory"
    conf="$PETSC_DIR/$PETSC_ARCH/include/petscconf.h"
    grep -Fx '#define PETSC_USE_REAL_DOUBLE 1' "$conf"
    if grep -Eq '^#define PETSC_USE_COMPLEX[[:space:]]+1([[:space:]]|$)' "$conf"; then
        fail "PETSc is built for complex scalars"
    fi
    printf 'PETSc %s\nOpen MPI %s\n' "$pkg_version" "$mpi_version"
    "$mpi/bin/mpicxx" --showme
    "$mpi/bin/mpiexec" --version
    "$gcc/bin/gcc" --version
    "$cmake" --version
    "$python" -B - "$formal_site" <<'PYTHON_PREFLIGHT'
import sys
from pathlib import Path

import h5py
import numpy
import scipy

site = Path(sys.argv[1]).resolve()
module = Path(h5py.__file__).resolve()
if site not in module.parents:
    raise SystemExit(f"h5py resolved to {module}, expected a module under {site}")
print(f"Python {sys.version.split()[0]}")
print(f"h5py {h5py.__version__}: {module}")
print(f"NumPy {numpy.__version__}: {numpy.__file__}")
print(f"SciPy {scipy.__version__}: {scipy.__file__}")
PYTHON_PREFLIGHT
} 2>&1 | tee "$out/toolchain.log"

configure=(
    "$cmake" -S "$source_dir" -B "$build_dir" -G 'Unix Makefiles'
    -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
    -DEONSIM_ENABLE_PETSC=ON -DEONSIM_BLAS_LAPACK_PROVIDER=OPENBLAS
    "-DCMAKE_C_COMPILER=$mpi/bin/mpicc" "-DCMAKE_CXX_COMPILER=$mpi/bin/mpicxx"
    "-DCMAKE_PREFIX_PATH=/home/shuoxing/miniforge/pkgs/yaml-cpp-0.8.0-h59595ed_0;$openblas"
    -DCMAKE_MAKE_PROGRAM=/usr/bin/gmake "-DMPIEXEC_EXECUTABLE=$mpi/bin/mpiexec"
    "-DPython3_EXECUTABLE=$python"
)
printf '%q ' "${configure[@]}" >"$out/configure.command"
printf '\n' >>"$out/configure.command"
"${configure[@]}" 2>&1 | tee "$out/configure.log"
cp "$build_dir/CMakeCache.txt" "$build_dir/compile_commands.json" "$out/"
grep -Fx "CMAKE_HOME_DIRECTORY:INTERNAL=$source_dir" "$out/CMakeCache.txt"
grep -Fx 'CMAKE_BUILD_TYPE:STRING=Release' "$out/CMakeCache.txt"
grep -Fx 'EONSIM_PETSC_VERSION:INTERNAL=3.23.7' "$out/CMakeCache.txt"
source_identity | tee "$out/source-configured.txt"

test_pattern='^(monolithic_fsi_mg_mpi[124]|monolithic_fsi_physical)$'
status_pattern='^monolithic_fsi_solid_status_mpi(2|4)$'
"$ctest" --test-dir "$build_dir" --show-only=json-v1 -R "$test_pattern" >"$out/ctest-tests.json"
"$ctest" --test-dir "$build_dir" --show-only=json-v1 -R "$status_pattern" >"$out/ctest-solid-status-tests.json"
"$python" -B - "$out" "$python" "$mpi/bin/mpiexec" <<'PYTHON_CTEST'
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])
python, mpi = sys.argv[2:]
original = {f"monolithic_fsi_mg_mpi{ranks}" for ranks in (1, 2, 4)}
original.add("monolithic_fsi_physical")
status = {f"monolithic_fsi_solid_status_mpi{ranks}" for ranks in (2, 4)}
for listing, expected in (("ctest-tests.json", original), ("ctest-solid-status-tests.json", status)):
    tests = json.loads((out / listing).read_text())["tests"]
    if len(tests) != len(expected) or {test["name"] for test in tests} != expected:
        raise SystemExit(f"Unexpected test selection in {listing}")
    for test in tests:
        name, command = test["name"], test["command"]
        if name == "monolithic_fsi_physical":
            if command[0] != python or command[command.index("--mpiexec") + 1] != mpi:
                raise SystemExit(f"Unexpected physical test launcher: {command}")
        elif command[0] != mpi or command[1:3] != ["-n", name[-1]]:
            raise SystemExit(f"Unexpected MPI test launcher: {command}")
        if name in status:
            properties = {entry["name"]: entry["value"] for entry in test["properties"]}
            if properties.get("TIMEOUT") != 45 or "-mgverify_solid_status_failure" not in command:
                raise SystemExit(f"Unexpected status-test mode or timeout: {name}")
        print(name)
PYTHON_CTEST

if (( configure_only )); then
    exit 0
fi

build=("$cmake" --build "$build_dir" --target verify_monolithic_fsi_mg eonsim --parallel 4 --verbose)
printf '%q ' "${build[@]}" >"$out/build.command"
printf '\n' >>"$out/build.command"
"${build[@]}" 2>&1 | tee "$out/build.log"
source_identity | tee "$out/source-after-build.txt"
petsc_lib=$(readlink -f "$PETSC_DIR/$PETSC_ARCH/lib/libpetsc.so")
mpi_lib=$(readlink -f "$mpi/lib/libmpi.so")
for target in verify_monolithic_fsi_mg eonsim; do
    cp "$build_dir/CMakeFiles/$target.dir/link.txt" "$out/$target.link.txt"
    ldd "$build_dir/$target" | tee "$out/$target.ldd.txt"
    links="$out/$target.ldd.txt"
    if grep -Fq 'not found' "$links"; then
        fail "$target has an unresolved shared library"
    fi
    linked_petsc=$(awk '$1 ~ /^libpetsc\.so/ {print $3}' "$links")
    linked_mpi=$(awk '$1 ~ /^libmpi\.so/ {print $3}' "$links")
    [[ -n $linked_petsc && $(readlink -f "$linked_petsc") == "$petsc_lib" &&
       -n $linked_mpi && $(readlink -f "$linked_mpi") == "$mpi_lib" ]] || fail "$target resolved to a foreign PETSc or MPI library"
done
"$python" -B - "$petsc_lib" "$mpi_lib" <<'PYTHON_RUNTIME' | tee "$out/linked-runtime.log"
import ctypes as ct
import sys

petsc = ct.CDLL(sys.argv[1])
version = [ct.c_int() for _ in range(4)]
query = petsc.PetscGetVersionNumber
query.argtypes = [ct.POINTER(ct.c_int)] * 4
query.restype = ct.c_int
if query(*(ct.byref(value) for value in version)) or [v.value for v in version] != [3, 23, 7, 1]:
    raise SystemExit(f"Expected PETSc 3.23.7 release, found {[v.value for v in version]}")
print(f"PETSc 3.23.7 release: {sys.argv[1]}")

mpi = ct.CDLL(sys.argv[2])
description = ct.create_string_buffer(65536)
length = ct.c_int()
query = mpi.MPI_Get_library_version
query.argtypes = [ct.POINTER(ct.c_char), ct.POINTER(ct.c_int)]
query.restype = ct.c_int
if query(description, ct.byref(length)):
    raise SystemExit("MPI_Get_library_version failed")
text = description.value.decode()
if not text.startswith("Open MPI v4.1.8,"):
    raise SystemExit(f"Expected Open MPI 4.1.8, found {text}")
print(f"{text}: {sys.argv[2]}")
PYTHON_RUNTIME

ctest_rc=0
status_rc=0
python_rc=0
"$ctest" --test-dir "$build_dir" --parallel 1 --output-on-failure --no-tests=error -R "$test_pattern" \
    --output-junit "$out/ctest.xml" 2>&1 | tee "$out/ctest.log" || ctest_rc=$?
"$ctest" --test-dir "$build_dir" --parallel 1 --output-on-failure --no-tests=error -R "$status_pattern" \
    --output-junit "$out/ctest-solid-status.xml" 2>&1 | tee "$out/ctest-solid-status.log" || status_rc=$?
"$python" -B "$source_dir/tests/test_fsi_scalable_09_replay.py" 2>&1 | tee "$out/python-test.log" || python_rc=$?
printf '%s\n' "$ctest_rc" >"$out/ctest.exit-code"
printf '%s\n' "$status_rc" >"$out/ctest-solid-status.exit-code"
printf '%s\n' "$python_rc" >"$out/python-test.exit-code"
source_identity | tee "$out/source-after-tests.txt"

"$python" -B - "$build_dir" "$out" "$source_sha" "$(git rev-parse "$source_sha^{tree}")" "$SLURM_JOB_ID" \
    "$ctest_rc" "$status_rc" "$python_rc" "$petsc_lib" "$mpi_lib" "$host_branch" "$host_base" "$candidate_ref" <<'PYTHON_RECEIPT'
import hashlib
import json
import sys
from pathlib import Path

build, evidence = map(Path, sys.argv[1:3])
source, tree, job, ctest, status, python, petsc_lib, mpi_lib, host_branch, host_base, candidate_ref = sys.argv[3:]
ctest, status, python = int(ctest), int(status), int(python)
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

passed = ctest == 0 and status == 0 and python == 0
receipt = {
    "source": source,
    "tree": tree,
    "candidate_ref": candidate_ref,
    "host_branch": host_branch,
    "host_base": host_base,
    "job": job,
    "mode": "Release",
    "archive": digest(build / "libeonsim_core.a"),
    "binary": digest(build / "eonsim"),
    "verify_monolithic_fsi_mg": digest(build / "verify_monolithic_fsi_mg"),
    "compile_commands": digest(build / "compile_commands.json"),
    "cmake_cache": digest(build / "CMakeCache.txt"),
    "petsc": "3.23.7",
    "petsc_scalar": "real double",
    "petsc_library": petsc_lib,
    "petsc_library_sha256": digest(Path(petsc_lib)),
    "mpi": "Open MPI 4.1.8",
    "mpi_library": mpi_lib,
    "mpi_library_sha256": digest(Path(mpi_lib)),
    "ctest_exit_code": ctest,
    "ctest_solid_status_exit_code": status,
    "python_exit_code": python,
    "qualification": "passed" if passed else "failed",
}
data = json.dumps(receipt, indent=2) + "\n"
(evidence / "build-receipt.json").write_text(data)
if passed:
    temp = evidence / "build-receipt.publish"
    temp.write_text(data)
    temp.replace(build / f"build-receipt-{job}.json")
PYTHON_RECEIPT
(( ctest_rc == 0 && status_rc == 0 && python_rc == 0 ))
