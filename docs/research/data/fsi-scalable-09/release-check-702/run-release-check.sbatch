#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=00:15:00
#SBATCH --job-name=fsi09-release-check
set -euo pipefail
umask 077
root="$HOME/fsi09-pr89-20261201-WSIDOkfv"
out="$root/release-check-$SLURM_JOB_ID"
src="$HOME/workspace/fsi-scalable-08-runs/analysis-d5fdcb6"
build="$root/build-release"
mpi=/opt/software/openmpi-4.1.8-gcc-11.5.0
gcc=/opt/software/gcc-11.5.0
cmake=/opt/software/cmake-3.25.1/bin
python="$HOME/miniforge/envs/moose/bin/python"
tested=fea7e3e6792594c347278fd9fd031e59e22b4e41
mkdir "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
scontrol -o show job "$SLURM_JOB_ID" >"$out/allocation.txt"
cp "$1/run-release-check.sbatch" "$build/build-receipt-691.json" "$out/"
export PATH="$mpi/bin:$gcc/bin:/opt/software/make-4.4-gcc-4.8.5/bin:$cmake:$PATH"
export LD_LIBRARY_PATH="$gcc/lib64:$mpi/lib:/opt/software/openblas-0.3.29-gcc-11.5.0/lib"
export PETSC_DIR="$HOME/software/petsc-3.23.7" PETSC_ARCH=arch-linux-c-opt
export PKG_CONFIG_PATH="$PETSC_DIR/$PETSC_ARCH/lib/pkgconfig"
export PYTHONPATH="$src/tests:$HOME/workspace/fsi-scalable-06-runs/formal-python/site"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PETSC_OPTIONS PETSC_OPTIONS_YAML PYTHONOPTIMIZE PYTHONHOME GIT_DIR GIT_WORK_TREE
cd "$src"
test -z "$(git status --porcelain)"
git diff --quiet "$tested" HEAD -- src include cmake cases tests scripts CMakeLists.txt CMakePresets.json docs/research/data/fsi-scalable-07 docs/research/data/fsi-scalable-08
git rev-parse HEAD "$tested" "$tested^{tree}" >"$out/source-shas.txt"
exec 9>>"$root/build-release.lock"
flock -n 9
(cd "$build" && sha256sum eonsim libeonsim_core.a) >"$out/production-before.sha256"
"$cmake/cmake" --build "$build" --parallel 4 --target eonsim verify_monolithic_fsi_mg 2>&1 | tee "$out/incremental-build.log"
(cd "$build" && sha256sum eonsim libeonsim_core.a) >"$out/production-after.sha256"
cmp "$out/production-before.sha256" "$out/production-after.sha256"
(cd "$build" && "$python" -B -c 'import hashlib,json; r=json.load(open("build-receipt-691.json")); assert all(hashlib.sha256(open(f,"rb").read()).hexdigest()==r[k] for f,k in (("eonsim","binary"),("libeonsim_core.a","archive")))')
"$cmake/ctest" --test-dir "$build" --no-tests=error --parallel 1 --output-on-failure \
  -R '^(monolithic_fsi_mg_mpi[124]|monolithic_fsi_physical|monolithic_fsi_solid_status_mpi[24])$' \
  --output-junit "$out/ctest.xml" 2>&1 | tee "$out/ctest.log"
"$python" -B "$src/tests/test_fsi_scalable_09_replay.py" 2>&1 | tee "$out/python-test.log"
