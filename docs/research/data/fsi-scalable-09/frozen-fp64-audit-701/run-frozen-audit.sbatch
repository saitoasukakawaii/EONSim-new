#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=00:15:00
#SBATCH --job-name=fsi09-fp64-audit
set -euo pipefail
umask 077
root="$HOME/fsi09-pr89-20261201-WSIDOkfv"
stage=$1
out="$root/frozen-fp64-audit-$SLURM_JOB_ID"
mkdir "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
scontrol -o show job "$SLURM_JOB_ID" >"$out/allocation.txt"
cp "$stage/audit-existing-frozen.py" "$stage/run-frozen-audit.sbatch" "$out/"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
"$HOME/miniforge/envs/moose/bin/python" -B "$out/audit-existing-frozen.py" "$out/fp64-audit.json"
