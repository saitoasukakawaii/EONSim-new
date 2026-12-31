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
test -f experiment.sha256 && test -f assets.sha256 || exit 1
mkdir lock-run
done_record() {
    local rc=$?
    printf '{"job":"%s","code":%d,"ended":"%s"}\n' "$SLURM_JOB_ID" "$rc" "$(date -Iseconds)" > completion.tmp
    mv completion.tmp completion.json
}
trap done_record EXIT
test "$SLURM_NTASKS" = 128
sha256sum --quiet -c experiment.sha256
sha256sum --quiet -c assets.sha256
source ./env.sh
export PETSC_DIR="$p" PETSC_ARCH=arch-linux-c-opt CC=mpicc CXX=mpicxx EON_VERIFY_WORKERS=15
D=source/benchmarks/kernels/fsi_server
date -Iseconds
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
test "$(awk '/MemAvailable:/{print $2}' /proc/meminfo)" -gt 83886080
test "$(df --output=avail -k . | tail -1)" -gt 29360128
sha256sum --quiet -c inputs.sha256
build_solver() {
    { date -u; hostname; mpirun --version; python3 -c 'import sys,numpy;print(sys.version,numpy.__version__)'
      grep 'define PETSC_VERSION_' "$p/include/petscversion.h"
      grep -E 'define PETSC_USE_(REAL|LOG)' "$p/$PETSC_ARCH/include/petscconf.h"; } > environment.log
    grep -q 'PETSC_USE_REAL_DOUBLE 1' environment.log
    grep -q 'PETSC_USE_LOG 1' environment.log
    cmake -S source -B out -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF -DEONSIM_SIMD=AVX2 \
        -DCMAKE_CXX_FLAGS_RELEASE='-O3 -DNDEBUG -march=znver3 -mprefer-vector-width=256 -ffp-contract=off' \
        -DCMAKE_PREFIX_PATH=/opt/software/openblas-0.3.29-gcc-11.5.0 \
        -Dyaml-cpp_DIR="$HOME/miniforge/pkgs/yaml-cpp-0.8.0-h59595ed_0/lib/cmake/yaml-cpp" \
        -DEONSIM_PETSC_ROOT="$p" -DEONSIM_PETSC_ARCH="$PETSC_ARCH" \
        -DEONSIM_ENABLE_OPENMP=ON -DEONSIM_ENABLE_VMS_PACK4=ON -DEONSIM_PROFILE_ALE=OFF > configure.log 2>&1
    timeout -k 30 1800 cmake --build out --target eonsim -j56 > build.log 2>&1
    cp out/eonsim solver
    sha256sum solver > binary.sha256
    ldd ./solver >> environment.log
    if grep -q 'not found' environment.log; then exit 4; fi
    (cd "$D"; python3 -B -m unittest test_p0_study test_bipn_study test_pack_study test_w1_study test_p1_study)
    PYTHONPATH="$D" python3 -B -c "from matrix_batch import ROOT,save,sha;save(ROOT/'ready.json',dict(sha256=sha(ROOT/'solver'),partitions=sha(ROOT/'partitions.json')))"
}
build_solver
test -f ready.json
failed=0
for round in 0 1 2 3; do
    for grid in 34 257; do
        sha256sum --quiet -c binary.sha256
        echo "$(date -Iseconds) starting $grid round $round"
        # Every trial is independent. A failed arm is recorded and excluded
        # without cancelling unrelated arms or the final report.
        python3 -B -u "$D/p1_study.py" "$grid" "$round" || failed=1
    done
done
python3 -B -u "$D/p1_report.py" || failed=1
for grid in 34 257; do
    sha256sum --quiet -c binary.sha256
    echo "$(date -Iseconds) matched pressure actions $grid"
    python3 -B -u "$D/p1_audit.py" "$grid" || failed=1
done
python3 -B -u "$D/p1_audit.py" finish || failed=1
if [[ -d report ]]; then
    test -s report/summary.json && test -s report/schur.json || failed=1
    sha256sum report/* > results.sha256
    tar -czf results.tar.gz report results.sha256 p0-plan.json audit-plan.json protocol.md environment.log binary.sha256 experiment.sha256 assets.sha256
    sha256sum results.tar.gz > results.tar.gz.sha256
    sha256sum --quiet -c results.sha256
    sha256sum --quiet -c results.tar.gz.sha256
fi
date -Iseconds
exit "$failed"
