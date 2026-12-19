#!/bin/bash
#SBATCH --job-name=eonsim-ad02a929-pipe3d
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=8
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
b="$r/build-schema2"
(cd "$r/schema2-source"; git rev-parse HEAD)
(cd "$r/schema2-source"; git status --porcelain)
cmake -S "$r/schema2-source" -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DCMAKE_CXX_COMPILER="$mpi/bin/mpicxx" -Dyaml-cpp_DIR="$yaml/lib/cmake/yaml-cpp" -DPython3_EXECUTABLE=/home/shuoxing/miniforge/bin/python3
cmake --build "$b" --parallel 16 --target eonsim pipe3d_frozen_schur
sha256sum "$b/eonsim" "$b/pipe3d_frozen_schur"
ctest --test-dir "$b" -V -R '^pipe3d_frozen_schur_mpi2$'
