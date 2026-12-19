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
py="$HOME/miniforge/bin/python3"
audit="$HOME/workspace/EONSim-pipe3d-audit.VrzutlyR"
repo="$HOME/workspace/fsi-benchmark-01-sol-evidence/772-independent-audit.Kngh5JId/pinned-tests"
out="$r/artifacts/startup-eight"
"$py" "$r/jobs/slice-reference.py" "$audit/candidate/candidate-796.npz" "$out/baseline-796-eight.npz"
"$py" "$audit/compare_fields.py" --reference "$out/reference-772-eight.npz" --candidate "$out/baseline-796-eight.npz" --probes "$audit/pipe3d-probes.json" > "$out/baseline-comparison.json"
"$py" "$audit/audit_interface_balances.py" --repo "$repo" --reference "$out/reference-772-eight.npz" --candidate "$out/candidate.npz" > "$out/interface-balances.json"
