#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=01:00:00
set -euo pipefail
umask 077
stage=$1
root=$2
out=$stage/job-$SLURM_JOB_ID
p0=/home/shuoxing/workspace/fsi-scalable-10-runs/c20-128-newpath-20261201T140247Z-KwKexf
mkdir "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
[[ $(hostname -s) == node01 && $SLURM_JOB_PARTITION == debug && $SLURM_JOB_NUM_NODES == 1 && $SLURM_NTASKS == 64 && $SLURM_CPUS_PER_TASK == 1 ]]
source "$p0/env.sh"
(cd "$stage"; sha256sum -c stage.sha256)
(cd "$root"; sha256sum -c driver.sha256)
scontrol -o show job "$SLURM_JOB_ID" >"$out/allocation.txt"
failed=0
for arm in gmres2-r100 gmres2-r180 mumps1-fresh mumps1-reuse; do
    dir=$out/$arm
    mkdir "$dir"
    if taskset -c 0-63 "$py" -B "$stage/trial.py" "$root" "$dir" "$arm" >"$dir/driver.log" 2>&1; then
        printf '0\n' >"$dir/exit-code.txt"
    else
        code=$?
        printf '%s\n' "$code" >"$dir/exit-code.txt"
        failed=1
    fi
done
find "$out" -maxdepth 2 -name qualification.json -print0 | sort -z | xargs -0r sha256sum >"$out/qualification.sha256"
exit "$failed"
