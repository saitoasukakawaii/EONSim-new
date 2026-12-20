#!/usr/bin/env bash
#SBATCH --job-name=pipe3d-grad-div8
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --time=03:00:00
set -euo pipefail

if [[ $# != 5 ]]; then
  echo "Usage: sbatch run-grad-div8.sbatch SOURCE ELF OUTPUT_DIR FSI_KEY EXPECTED_ELF_SHA256" >&2
  exit 2
fi

source_dir=$(realpath "$1")
elf=$(realpath "$2")
out=$(realpath "$3")
fsi_key=$4
elf_digest=$5
[[ "$fsi_key" =~ ^[a-z][a-z0-9_]*$ ]]
[[ "$elf_digest" =~ ^[0-9a-f]{64}$ ]]
next="$HOME/workspace/EONSim-pipe3d-next-run.nqgwoIvH"
baseline="$next/runs/startup-svfsi8"
deck=official_pipe3d_comparison.yaml

export LC_ALL=C
mpi=/opt/software/openmpi-4.1.8-gcc-11.5.0
gcc=/opt/software/gcc-11.5.0
blas=/opt/software/openblas-0.3.29-gcc-11.5.0
petsc="$HOME/software/petsc-3.23.7/arch-linux-c-opt"
yaml="$HOME/miniforge/pkgs/yaml-cpp-0.8.0-h59595ed_0"
export PATH="$mpi/bin:$gcc/bin:/opt/software/cmake-3.25.1/bin:$PATH"
export LD_LIBRARY_PATH="$mpi/lib:$gcc/lib64:$blas/lib:$petsc/lib:$yaml/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

mkdir "$out"
cd "$out"
trap 'printf "%s\n" "$?" > run.exit' EXIT
printf '%s  %s\n' "$elf_digest" "$elf" > elf.sha256
sha256sum -c elf.sha256 > elf-check.log
(cd "$source_dir"; git rev-parse HEAD) > source.commit
(cd "$source_dir"; git status --porcelain) > source.status
test ! -s source.status
scontrol show job -dd "$SLURM_JOB_ID" > slurm-job.txt

cp "$baseline"/{lumen.msh,wall.msh,official_mesh_maps.npz} .
grep -v 'official_pipe3d_comparison.yaml$' "$next/inputs.sha256" | sha256sum -c > mesh-check.log
(cd "$next/case"; sha256sum -c "$next/partition.sha256") > partition-check.log
printf '%s  %s\n' cc089897ff256393edb0e09212be19a4e7b0b4050d4550c16b36d753455d966e \
  "$baseline/$deck" | sha256sum -c > baseline-deck-check.log
! grep -Eq "^[[:space:]]+$fsi_key:" "$baseline/$deck"
sed "/^fsi:$/a\  $fsi_key: true" "$baseline/$deck" > "$deck"
grep -Fx "  $fsi_key: true" "$deck"
sed "/^  $fsi_key: true$/d" "$deck" | cmp "$baseline/$deck" -
diff -u "$baseline/$deck" "$deck" > config.diff || [[ $? == 1 ]]
sha256sum "$deck" > config.sha256

cmd=(mpirun -n 32 --map-by core --bind-to core --report-bindings "$elf"
  -case "$deck" -partition "$next/case/part32" -ksp_type preonly -pc_type lu
  -pc_factor_mat_solver_type superlu_dist -solver_report -linear_report
  -snes_monitor -snes_converged_reason -ksp_converged_reason -stop_after 8)
printf '%q ' "${cmd[@]}" > launch-command.txt
printf '\n' >> launch-command.txt
/usr/bin/time -v -o time.log "${cmd[@]}" > solver.stdout 2> solver.stderr
