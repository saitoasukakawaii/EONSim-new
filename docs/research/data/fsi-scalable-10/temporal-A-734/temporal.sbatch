#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=00:55:00
set -euo pipefail
stage=$1
out=$stage/temporal-$SLURM_JOB_ID
p0=/home/shuoxing/workspace/fsi-scalable-10-runs/c20-128-newpath-20261201T140247Z-KwKexf
mkdir "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
[[ $(hostname -s) == node01 && $SLURM_JOB_PARTITION == debug && $SLURM_JOB_NUM_NODES == 1 && $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 ]]
source "$p0/env.sh"
cd "$stage"
sha256sum -c stage.sha256 >"$out/verified-inputs.txt"
scontrol -o show job "$SLURM_JOB_ID" >"$out/allocation.txt"
squeue -h -w node01 -t RUNNING -o '%i %u %T %R' >"$out/active-at-start.txt"
lscpu -p=CPU,CORE,SOCKET,NODE >"$out/lscpu.csv"
taskset -c 0-3 "$py" -B "$stage/temporal.py" --run "$out"
