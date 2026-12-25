#!/usr/bin/env bash
# Submit within an authorized allocation or request nodes and time explicitly
# with sbatch. Requires a matching site PETSc and MPI with PMIx support.
set -euo pipefail
: "${SLURM_JOB_ID:?Run with sbatch}"
: "${SLURM_NNODES:?Missing allocated node count}"
: "${SLURM_NTASKS_PER_NODE:?Request --ntasks-per-node explicitly}"
: "${VEM3D_EXE:?Set VEM3D_EXE to the shared path of verify_vem3d_scaling}"
test -x "$VEM3D_EXE"
cd "${SLURM_SUBMIT_DIR:?Submit from the repository root}"
if ((SLURM_NNODES<2)); then echo "Expected at least two nodes" >&2; exit 2; fi
ranks=()
for ((n=1;n<SLURM_NNODES;n*=2)); do
    ranks+=("$((n*SLURM_NTASKS_PER_NODE))")
done
ranks+=("$((SLURM_NNODES*SLURM_NTASKS_PER_NODE))")
out="vem3d-scaling-$SLURM_JOB_ID"
if git rev-parse --verify HEAD >/dev/null 2>&1; then
    revision=$(git rev-parse HEAD)
    changes=$(git status --short)
else
    revision="No git metadata"
    changes="Unknown"
fi
mkdir "$out"
echo "$revision" > "$out/commit.txt"
echo "$changes" > "$out/status.txt"
sha256sum "$VEM3D_EXE" > "$out/executable.sha256"
scontrol show hostnames "$SLURM_JOB_NODELIST" > "$out/nodes.txt"
scontrol show job "$SLURM_JOB_ID" > "$out/allocation.txt"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset OMPI_MCA_rmaps_base_oversubscribe PRTE_MCA_rmaps_default_mapping_policy
# Strong uses the same problem at each size. Weak extends x in direct
# proportion to the node count, keeping exactly the same cells per rank.
for mode in strong weak; do
    nx=${VEM3D_NX:-32}
    if [[ $mode == strong ]]; then nx=$((nx*SLURM_NNODES)); fi
    python3 -B benchmarks/vem3d/scaling.py --executable "$VEM3D_EXE" \
        --tasks-per-node "$SLURM_NTASKS_PER_NODE" --ranks "${ranks[@]}" \
        --shape "$nx" "${VEM3D_NY:-32}" "${VEM3D_NZ:-16}" --mode "$mode" \
        --steps "${VEM3D_STEPS:-6}" --repeat "${VEM3D_REPEATS:-3}" \
        --timeout "${VEM3D_TIMEOUT:-1800}" --output "$out/$mode.json" | tee "$out/$mode.log"
done
