#!/bin/bash
#SBATCH --job-name=eonsim-ad02a929-pipe3d
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --time=00:45:00
set -eo pipefail
export LC_ALL=C
r="$SLURM_SUBMIT_DIR"
mpi=/opt/software/openmpi-4.1.8-gcc-11.5.0
gcc=/opt/software/gcc-11.5.0
blas=/opt/software/openblas-0.3.29-gcc-11.5.0
petsc=/home/shuoxing/software/petsc-3.23.7
arch=arch-linux-c-opt
yaml=/home/shuoxing/miniforge/pkgs/yaml-cpp-0.8.0-h59595ed_0
export PATH="$mpi/bin:$gcc/bin:/opt/software/cmake-3.25.1/bin:$PATH"
export LD_LIBRARY_PATH="$mpi/lib:$gcc/lib64:$blas/lib:$petsc/$arch/lib:$yaml/lib:${LD_LIBRARY_PATH:-}"
export PKG_CONFIG_PATH="$petsc/$arch/lib/pkgconfig:${PKG_CONFIG_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
set -u
mode=$1
case "$mode" in diagonal|nodal) ;; *) exit 2;; esac
out="$r/runs/replay/$mode"
test -d "$out"
test -z "$(ls -A "$out")"
cmd=(mpirun -n 32 --map-by core --bind-to core "$r/build-replay/pipe3d_frozen_schur" "$r/artifacts/replay-snapshot" "$r/runs/freeze-796/official_pipe3d_comparison.yaml" "$r/case/part32" "$out" -pc_plan_schur_approx "$mode" -ksp_type fgmres -ksp_pc_side right -ksp_norm_type unpreconditioned -ksp_rtol 1e-8 -ksp_atol 1e-12 -ksp_max_it 100 -log_view ":$out/petsc-profile.txt")
printf '%q ' "${cmd[@]}"
printf '\n'
"${cmd[@]}"
