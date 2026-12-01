#!/usr/bin/env bash
#SBATCH --job-name=c409-20-restart
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=64
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=02:00:00
#SBATCH --chdir=/home/shuoxing/workspace/fsi-scalable-10-runs/c409-20step-735-restart-1D8top
#SBATCH --output=/home/shuoxing/workspace/fsi-scalable-10-runs/c409-20step-735-restart-1D8top/slurm-%j.out
#SBATCH --error=/home/shuoxing/workspace/fsi-scalable-10-runs/c409-20step-735-restart-1D8top/slurm-%j.err
set -euo pipefail
umask 077
stage=/home/shuoxing/workspace/fsi-scalable-10-runs/c409-20step-735-restart-1D8top
root=/home/shuoxing/workspace/fsi-scalable-10-runs/c409-native-20261201T132253Z-uvz8jX
cd "$stage"
[[ $(hostname -s) == node01 && ${SLURM_JOB_PARTITION:-} == debug && ${SLURM_JOB_NUM_NODES:-} == 1 && ${SLURM_NTASKS:-} == 64 && ${SLURM_CPUS_PER_TASK:-} == 1 ]]
[[ ${SLURM_JOB_ID:-} =~ ^[0-9]+$ && -z ${OMPI_COMM_WORLD_RANK+x} && -z ${LD_PRELOAD:-} ]]
out=$(mktemp -d "$stage/job-$SLURM_JOB_ID-XXXXXX")
echo "$out"
trap 'rc=$?; printf "%s\n" "$rc" >"$out/exit-code.txt"' EXIT
sha256sum --quiet -c manifest.sha256
sha256sum --quiet -c dependencies.sha256
(cd "$root"; sha256sum --quiet -c driver-20.sha256)
source /home/shuoxing/workspace/fsi-scalable-10-runs/c20-128-newpath-20261201T140247Z-KwKexf/env.sh
export GIT_OPTIONAL_LOCKS=0
scontrol -o show job "$SLURM_JOB_ID" >"$out/allocation.txt"
for token in JobId="$SLURM_JOB_ID" NodeList=node01 NumNodes=1 NumCPUs=128 NumTasks=64 CPUs/Task=1 OverSubscribe=NO; do
    grep -Fqw -- "$token" "$out/allocation.txt" || exit 2
done
taskset -c 0-63 "$py" -B "$stage/run_pair.py" "$out"
