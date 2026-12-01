#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=00:45:00
#SBATCH --job-name=fsi09-b416-coarse128
#SBATCH --chdir=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv
#SBATCH --output=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/slurm-profile-b416-coarse128-%j.stdout
#SBATCH --error=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/slurm-profile-b416-coarse128-%j.stderr
set -euo pipefail
umask 077
root=/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv
src=/home/shuoxing/workspace/fsi-scalable-08-runs/analysis-d5fdcb6
data="$src/docs/research/data"
mpi=/opt/software/openmpi-4.1.8-gcc-11.5.0
python=/home/shuoxing/miniforge/envs/moose/bin/python
export PATH="$mpi/bin:/opt/software/gcc-11.5.0/bin:/opt/software/slurm-20.02/bin:$PATH"
export LD_LIBRARY_PATH="/opt/software/gcc-11.5.0/lib64:$mpi/lib:/opt/software/openblas-0.3.29-gcc-11.5.0/lib"
export PYTHONPATH="$src/tests:$src/scripts:$src/cases/fsi:$data/fsi-pressure-faces-2026-11-24:$data/fsi-smooth-load-2026-11-24:/home/shuoxing/workspace/fsi-scalable-06-runs/formal-python/site"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 TZ=UTC
unset PETSC_OPTIONS PETSC_OPTIONS_YAML PYTHONOPTIMIZE PYTHONHOME GIT_DIR GIT_WORK_TREE
[[ $(hostname -s) == node01 && $SLURM_JOB_PARTITION == debug && $SLURM_JOB_NUM_NODES == 1 && $SLURM_NTASKS == 32 && $SLURM_CPUS_PER_TASK == 1 ]]
out="$root/B416-profile-coarse128-$SLURM_JOB_ID"
mkdir "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
scontrol -o show job "$SLURM_JOB_ID" >"$out/allocation.txt"
cp "$root/run-profile-b416-coarse128.sbatch" "$root/profile-native-b416-coarse128.py" "$out/"
printf '%s\n' "$out"
cd "$root"
taskset -c 0-31 "$python" -B "$out/profile-native-b416-coarse128.py" "$out"
