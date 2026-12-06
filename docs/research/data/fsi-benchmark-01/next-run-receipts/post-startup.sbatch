#!/bin/bash
#SBATCH -J pipe3d-577625c-post
#SBATCH -p debug
#SBATCH -w node01
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 00:30:00
set -eo pipefail
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
tools="$SLURM_SUBMIT_DIR"
audit="$HOME/workspace/EONSim-pipe3d-audit.VrzutlyR"
root="$HOME/workspace/fsi-benchmark-01-sol-evidence"
repo="$root/772-independent-audit.Kngh5JId/pinned-tests"
ref="$root/pipe3d-9d5c082-compare.jCoBBRrG/772.npz"
py="$HOME/miniforge/bin/python3"
run="$tools/runs/startup-svfsi8"
out="$tools/artifacts/startup-eight"
mkdir "$out"
cd "$out"
test "$(cat "$run/run.exit")" = 0
grep -E '^(fsi_step=|field_residual )' "$run/solver.stdout" > accepted.log
test "$(grep -c '^fsi_step=' accepted.log)" = 8
"$py" "$audit/adapt_eonsim_fields.py" --repo "$repo" --mesh-maps "$run/official_mesh_maps.npz" --mesh-audit "$audit/official_mesh_audit.json" --fluid-pvd "$run/eonsim_pipe3d.pvd" --solid-pvd "$run/eonsim_pipe3d_solid.pvd" --ranks 32 --steps 1 2 3 4 5 6 7 8 --normalized candidate.npz --run-id node01-slurm-816 --audit-id "node01-$SLURM_JOB_ID" > adapt.json
"$py" "$tools/jobs/slice-reference.py" "$ref" reference-772-eight.npz
"$py" "$audit/compare_fields.py" --reference reference-772-eight.npz --candidate candidate.npz --probes "$audit/pipe3d-probes.json" > comparison.json
sha256sum candidate.npz adapt.json comparison.json accepted.log > sha256.txt
