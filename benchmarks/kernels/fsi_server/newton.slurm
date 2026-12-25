#!/bin/bash
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=06:00:00
#SBATCH --signal=B:TERM@180
#SBATCH --output=slurm-%j.log
#SBATCH --open-mode=append
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
mkdir job-lock
export BATCH_DEADLINE=$(( $(date +%s) + 21000 ))
phase=entry
child=
finish() {
    local rc=$?
    trap - EXIT INT TERM
    if [[ -n "$child" ]]; then
        kill -TERM "$child" 2>/dev/null || true
        wait "$child" 2>/dev/null || true
    fi
    local report=false
    if [[ -s report/summary.json && -s report/report.html ]]; then report=true; fi
    printf '{"job":"%s","phase":"%s","exit_code":%d,"report_written":%s,"utc":"%s"}\n' \
        "$SLURM_JOB_ID" "$phase" "$rc" "$report" "$(date -u +%FT%TZ)" > completion.partial
    mv completion.partial completion.json
    exit "$rc"
}
trap finish EXIT
trap 'exit 143' TERM
trap 'exit 130' INT
source ./env.sh
export PETSC_DIR="$p" PETSC_ARCH=arch-linux-c-opt CC=mpicc CXX=mpicxx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
drv=source/benchmarks/kernels/fsi_server
phase=preflight
sha256sum -c batch.sha256 > integrity.log
sha256sum -c source.sha256 >> integrity.log
{
    date -u
    hostname
    uname -a
    lscpu
    df -h .
    free -h
    mpicc --version
    mpirun --version
    cmake --version
    python3 -c 'import numpy,sys;print(sys.version,numpy.__version__)'
    grep 'define PETSC_VERSION_' "$p/include/petscversion.h"
    grep -E 'define PETSC_USE_(REAL|LOG)' "$p/$PETSC_ARCH/include/petscconf.h"
    grep -E 'HYPRE_(RELEASE_VERSION|PACKAGE_VERSION)' "$p/$PETSC_ARCH/include/HYPRE_config.h" || true
    command -v h5dump
    command -v timeout
} > environment.log
grep -q 'EPYC 7763' environment.log
grep -q 'PETSC_USE_REAL_DOUBLE 1' environment.log
grep -q 'PETSC_USE_LOG 1' environment.log
test "$SLURM_NTASKS" = 128
test "$SLURM_JOB_NUM_NODES" = 1
test "$(awk '/MemAvailable:/{print $2}' /proc/meminfo)" -gt 83886080
python3 "$drv/newton_batch.py" check .
(cd "$drv" && python3 -m unittest test_newton_batch test_selective) > preflight-tests.log 2>&1
phase=build
cmake -S source -B out -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
    -DCMAKE_CXX_FLAGS_RELEASE='-O3 -DNDEBUG -march=znver3 -mprefer-vector-width=256 -ffp-contract=off' \
    -DCMAKE_PREFIX_PATH=/opt/software/openblas-0.3.29-gcc-11.5.0 \
    -Dyaml-cpp_DIR="$HOME/miniforge/pkgs/yaml-cpp-0.8.0-h59595ed_0/lib/cmake/yaml-cpp" \
    -DEONSIM_PETSC_ROOT="$p" -DEONSIM_PETSC_ARCH="$PETSC_ARCH" \
    -DEONSIM_ENABLE_VMS_PACK4=ON -DEONSIM_PROFILE_ALE=OFF > configure.log 2>&1
timeout -k 30 1800 cmake --build out --target eonsim -j32 > build.log 2>&1
cp out/eonsim solver
sha256sum solver > binary.sha256
ldd ./solver >> environment.log
if grep -q 'not found' environment.log; then exit 4; fi
phase=trials
python3 -u "$drv/newton_batch.py" run . > driver.log 2>&1 &
child=$!
rc=0
wait "$child" || rc=$?
child=
if [[ -s report/summary.json && -s report/report.html ]]; then
    phase=reported
    [[ "$rc" != 0 ]] || phase=finished
else
    [[ "$rc" != 0 ]] || rc=3
fi
exit "$rc"
