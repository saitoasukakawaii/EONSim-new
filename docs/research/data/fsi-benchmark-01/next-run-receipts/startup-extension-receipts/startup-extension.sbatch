#!/bin/bash
#SBATCH --job-name=eonsim-ad02a929-pipe3d
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --time=03:00:00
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
run="$r/runs/${LABEL:?}"
mkdir "$run"
cd "$run"
for name in lumen.msh wall.msh official_pipe3d_comparison.yaml; do cp "$r/case/$name" .; done
cp "$r/case/official_mesh_maps.npz" .
sha256sum -c "$r/inputs.sha256" > inputs-check.log
(cd "$r/case"; sha256sum -c "$r/partition.sha256") > partition-check.log
sha256sum "${ELF:?}" > elf-check.log
scontrol show job -dd "$SLURM_JOB_ID" > slurm-job.txt
trap 'rc=$?; printf "%s\n" "$rc" > "$run/run.exit"; exit "$rc"' EXIT
if [ "${SVFSI:-0}" = 1 ]; then sed -i "/^fsi:/a\  svfsi_time_integration: true" official_pipe3d_comparison.yaml; grep -q svfsi_time_integration official_pipe3d_comparison.yaml; fi
if [ "$DT" != original ]; then sed -i -e "s/^  dt: 1.0e-4$/  dt: $DT/" -e "s/^  steps: 80$/  steps: $STEPS/" official_pipe3d_comparison.yaml; grep -Fx "  dt: $DT" official_pipe3d_comparison.yaml; grep -Fx "  steps: $STEPS" official_pipe3d_comparison.yaml; fi
sha256sum official_pipe3d_comparison.yaml > trial-case.sha256
git --git-dir="$r/startup-fixed/.git" rev-parse HEAD > source.commit
grep -q "^ee24bf0c8929ea0d10e43b9838d76a8e2b40b4f53c71ce8f263a226df7bb869b " elf-check.log
cmd=(mpirun -n 32 --map-by core --bind-to core --report-bindings "$ELF" -case official_pipe3d_comparison.yaml -partition "$r/case/part32" -ksp_type preonly -pc_type lu -pc_factor_mat_solver_type superlu_dist -solver_report -linear_report -snes_monitor -snes_converged_reason -ksp_converged_reason "$@")
printf '%q ' "${cmd[@]}" > launch-command.txt
printf '\n' >> launch-command.txt
/usr/bin/time -v -o time.log "${cmd[@]}" > solver.stdout 2> solver.stderr
