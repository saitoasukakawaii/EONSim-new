#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=00:24:00
set -euo pipefail
umask 077
stage=$1
out=$stage/diag-$SLURM_JOB_ID
p0=/home/shuoxing/workspace/fsi-scalable-10-runs/c20-128-newpath-20261201T140247Z-KwKexf
mkdir "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
[[ $(hostname -s) == node01 && $SLURM_JOB_PARTITION == debug && $SLURM_JOB_NUM_NODES == 1 && $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 ]]
source "$p0/env.sh"
cd "$stage"
sha256sum -c stage.sha256 >"$out/stage-verified.txt"
scontrol -o show job "$SLURM_JOB_ID" >"$out/allocation.txt"
taskset -c 0-3 "$py" -B "$stage/stabilization.py" --run "$out"
