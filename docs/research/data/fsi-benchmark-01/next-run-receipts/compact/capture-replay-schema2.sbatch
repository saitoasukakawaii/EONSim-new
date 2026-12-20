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
py="$HOME/miniforge/bin/python3"
script="$r/schema2-source/scripts/pipe3d_frozen_capture.py"
case "$1" in
capture)
  "$py" "$script" run "$r/build-schema2/eonsim" "$r/case/official_pipe3d_comparison.yaml" "$r/case/part32" "$r/runs/freeze-schema2" --ranks 32
  "$py" "$script" extract "$r/runs/freeze-schema2" "$r/artifacts/schema2-snapshot"
  ;;
diagonal|nodal)
  "$py" "$script" replay "$r/build-schema2/pipe3d_frozen_schur" "$r/artifacts/schema2-snapshot" "$r/case/part32" "$r/runs/replay-schema2-$1" "$1"
  ;;
esac
