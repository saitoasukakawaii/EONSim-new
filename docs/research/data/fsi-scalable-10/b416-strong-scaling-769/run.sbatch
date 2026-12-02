#!/usr/bin/env bash
#SBATCH --partition=debug
#SBATCH --nodelist=node01
#SBATCH --nodes=1
#SBATCH --ntasks=128
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --no-requeue
#SBATCH --time=00:25:00
set -euo pipefail
umask 077
cd "$1"
[[ $(hostname -s) == node01 && ${SLURM_JOB_NUM_NODES:-} == 1 && ${SLURM_NTASKS:-} == 128 && ${SLURM_CPUS_PER_TASK:-} == 1 ]]
[[ -z ${OMPI_COMM_WORLD_RANK:-} ]]
mpi=/opt/software/openmpi-4.1.8-gcc-11.5.0
gcc=/opt/software/gcc-11.5.0
source=/home/shuoxing/workspace/fsi-scalable-10-code
export PATH="$mpi/bin:$gcc/bin:/opt/software/slurm-20.02/bin:$PATH"
export LD_LIBRARY_PATH="$gcc/lib64:$mpi/lib:/opt/software/openblas-0.3.29-gcc-11.5.0/lib"
export PYTHONPATH="$source/tests:$source/scripts:$source/cases/fsi:/home/shuoxing/workspace/fsi-scalable-06-runs/formal-python/site"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 GOTO_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1 GIT_OPTIONAL_LOCKS=0 TZ=UTC LC_ALL=C
unset LD_PRELOAD PETSC_OPTIONS PETSC_OPTIONS_YAML PYTHONHOME PYTHONOPTIMIZE GIT_DIR GIT_WORK_TREE
unset OMPI_MCA_hwloc_base_cpu_list OMPI_MCA_hwloc_base_slot_list OMPI_MCA_hwloc_base_cpu_set
unset OMPI_MCA_hwloc_base_binding_policy OMPI_MCA_rmaps_base_mapping_policy OMPI_MCA_rmaps_rank_file_path
unset OMPI_MCA_orte_rankfile OMPI_MCA_rmaps_rank_file_physical OMPI_MCA_hwloc_base_mem_alloc_policy
sha256sum --quiet -c manifest.sha256
out=$(mktemp -d "$PWD/job-$SLURM_JOB_ID-XXXXXX")
printf '%s\n' "$out"
finish() {
    rc=$?
    trap - EXIT
    printf '%s\n' "$rc" >"$out/exit-code.txt"
    (
        cd "$out"
        find . -type l -printf '%p -> %l\n' | sort >raw-links.txt
        find . -type f ! -name 'raw.sha256*' -print0 | sort -z | xargs -0 sha256sum >raw.sha256.tmp
        mv -T raw.sha256.tmp raw.sha256
    ) || { rc=1; printf '%s\n' "$rc" >"$out/exit-code.txt"; }
    exit "$rc"
}
trap finish EXIT
scontrol show job "$SLURM_JOB_ID" -o >"$out/allocation.txt"
for word in NodeList=node01 NumCPUs=128 NumTasks=128 OverSubscribe=NO; do grep -Fwq "$word" "$out/allocation.txt"; done
sacct -X -n -P -j 766,767 -o JobIDRaw,State,ExitCode,Elapsed,Start,End >"$out/predecessors.psv"
for id in 766 767; do grep -Fq "$id|COMPLETED|0:0|" "$out/predecessors.psv"; done
exec 9</home/shuoxing/workspace/fsi-scalable-10-runs/build-release.lock
flock -sn 9
python=/home/shuoxing/miniforge/envs/moose/bin/python
"$python" -B scaling.py "$out"
