#!/bin/bash
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --output=slurm-%j.log
set -eo pipefail
umask 077
cd "$SLURM_SUBMIT_DIR"
stage=$1
report=11
mode=()
if [[ "${2:-}" == packed ]]; then
    report=7
    mode=(packed)
elif [[ "${2:-}" == n4 ]]; then
    report=5
    mode=(n4)
fi
mkdir "lock-$stage"
source ./env.sh
export PETSC_DIR="$p" PETSC_ARCH=arch-linux-c-opt CC=mpicc CXX=mpicxx
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
drv=source/benchmarks/kernels/fsi_server
if [[ "$stage" = "$report" ]]; then
    python3 -u "$drv/matrix_report.py" "${mode[@]}" || {
        printf '{"report_written":false,"status":"report_error","job":"%s"}\n' "$SLURM_JOB_ID" > completion.json
        exit 1
    }
    exit 0
fi
test "$SLURM_NTASKS" = 128
test "$SLURM_JOB_NUM_NODES" = 1
sha256sum -c --quiet frozen.sha256
sha256sum -c --quiet source.sha256
sha256sum -c --quiet inputs.sha256
if [[ "$stage" = 0 ]]; then
    { date -u; hostname; lscpu; numactl --hardware; df -h .; free -h; mpirun --version
      cmake --version; python3 -c 'import sys,numpy;print(sys.version,numpy.__version__)'
      grep 'define PETSC_VERSION_' "$p/include/petscversion.h"
      grep -E 'define PETSC_USE_(REAL|LOG)' "$p/$PETSC_ARCH/include/petscconf.h"
      grep HYPRE_RELEASE "$p/$PETSC_ARCH/include/HYPRE_config.h" || true
      command -v h5dump; command -v timeout
    } > environment.log
    grep -q 'PETSC_USE_REAL_DOUBLE 1' environment.log
    grep -q 'PETSC_USE_LOG 1' environment.log
    test "$(awk '/MemAvailable:/{print $2}' /proc/meminfo)" -gt 83886080
    cmake -S source -B out -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
        -DCMAKE_CXX_FLAGS_RELEASE='-O3 -DNDEBUG -march=znver3 -mprefer-vector-width=256 -ffp-contract=off' \
        -DCMAKE_PREFIX_PATH=/opt/software/openblas-0.3.29-gcc-11.5.0 \
        -Dyaml-cpp_DIR="$HOME/miniforge/pkgs/yaml-cpp-0.8.0-h59595ed_0/lib/cmake/yaml-cpp" \
        -DEONSIM_PETSC_ROOT="$p" -DEONSIM_PETSC_ARCH="$PETSC_ARCH" \
        -DEONSIM_ENABLE_OPENMP=ON -DEONSIM_ENABLE_VMS_PACK4=ON -DEONSIM_PROFILE_ALE=OFF > configure.log 2>&1
    timeout -k 30 1800 cmake --build out --target eonsim -j40 > build.log 2>&1
    cp out/eonsim solver
    sha256sum solver > binary.sha256
    ldd ./solver >> environment.log
    if grep -q 'not found' environment.log; then exit 4; fi
    # Optional separate binary, never used by ranked trials.
    if grep -q 'HYPRE_RELEASE_NUMBER 23200' environment.log && grep -q 'libHYPRE' environment.log; then
        if cmake -S source -B out -DEONSIM_PROFILE_ALE=ON > profile-build.log 2>&1 &&
           timeout -k 15 480 cmake --build out --target eonsim -j16 >>profile-build.log 2>&1; then
            cp out/eonsim profiler
            sha256sum profiler >> binary.sha256
        fi
    fi
else
    sha256sum -c --quiet binary.sha256
fi
python3 -u "$drv/matrix_batch.py" "$stage" "${mode[@]}"
