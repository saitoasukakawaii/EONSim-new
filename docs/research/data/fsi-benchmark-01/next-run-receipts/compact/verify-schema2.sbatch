#!/bin/bash
#SBATCH --job-name=eonsim-ad02a929-pipe3d
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=1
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
cd "$r"
sha256sum "$r/jobs/verify_frozen_schur_strict.py"
"$HOME/miniforge/envs/moose/bin/python" "$r/jobs/verify_frozen_schur_strict.py" --frozen "$r/artifacts/schema2-snapshot" --raw "$r/runs/freeze-schema2" --partition "$r/case/part32" --diagonal "$r/runs/replay-schema2-diagonal" --nodal "$r/runs/replay-schema2-nodal" --output "$r/artifacts/schur-strict-audit.json"
