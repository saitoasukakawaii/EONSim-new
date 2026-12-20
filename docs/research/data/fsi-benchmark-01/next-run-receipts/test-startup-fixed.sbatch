#!/bin/bash
#SBATCH --job-name=eonsim-ad02a929-pipe3d
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=4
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
b="$r/build-startup-fixed"
(cd "$r/startup-fixed"; git rev-parse HEAD)
(cd "$r/startup-fixed"; git status --porcelain)
cmake -S "$r/startup-fixed" -B "$b" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON -DCMAKE_CXX_COMPILER="$mpi/bin/mpicxx" -Dyaml-cpp_DIR="$yaml/lib/cmake/yaml-cpp" -DPython3_EXECUTABLE=/home/shuoxing/miniforge/bin/python3
cmake --build "$b" --parallel 16 --target eonsim verify_time_integration verify_fsi_element
b="$r/build-startup-fixed"
ctest --test-dir "$b" --output-on-failure -R '^(time_integration|fsi_svfsi_time_integration|fsi_element_jacobian|fsi_alpha_verification)$'
sha256sum "$b/eonsim"
b="$r/build-startup-fixed"
ctest --test-dir "$b" --output-on-failure -R '^(time_integration|fsi_svfsi_time_integration|fsi_element_jacobian|fsi_alpha_verification)$'
