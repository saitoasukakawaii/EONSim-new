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
set -u
out="$tools/artifacts/startup-extension-comparisons"
mkdir "$out"
cd "$out"
normalized="$root/pipe3d-9d5c082-compare.jCoBBRrG"
full="$tools/artifacts/startup-full80-verification/candidate.npz"
half="$tools/artifacts/startup-half16-verification/candidate.npz"
quarter="$tools/artifacts/startup-quarter32-verification/candidate.npz"
slice() { "$py" "$tools/jobs/slice-trajectory.py" "$@"; }
compare() { "$py" "$audit/compare_fields.py" --reference "$1" --candidate "$2" --probes "$audit/pipe3d-probes.json" > "$3"; }
slice "$full" candidate-h.npz 1 1 8
slice "$half" candidate-h2.npz 2 2 8
slice "$quarter" candidate-h4.npz 4 4 8
slice "$normalized/A.npz" reference-h.npz 1 1 8
slice "$tools/artifacts/startup-half16-verification/native-reference.npz" reference-h2.npz 2 2 8
slice "$tools/artifacts/startup-quarter32-verification/native-reference.npz" reference-h4.npz 4 4 8
compare "$normalized/772.npz" "$normalized/A.npz" tolerance-772-vs-779.json
compare candidate-h4.npz candidate-h.npz eonsim-h-vs-h4.json
compare candidate-h4.npz candidate-h2.npz eonsim-h2-vs-h4.json
compare reference-h4.npz reference-h.npz svfsi-h-vs-h4.json
compare reference-h4.npz reference-h2.npz svfsi-h2-vs-h4.json
for scale in h h2 h4; do compare "reference-$scale.npz" "candidate-$scale.npz" "matched-$scale.json"; done
sacct -j 827,828,829,830,834,835 -X -P -o JobID,State,ExitCode,Elapsed,NodeList > accounting.tsv
for arm in full80 half16 quarter32; do
 run="$tools/runs/startup-$arm"
 (cd "$run"; find . -maxdepth 1 -type f \( -name '*.pvd' -o -name '*.pvtu' -o -name '*.vtu' -o -name '*.csv' \) -print0 | sort -z | xargs -0 sha256sum) > "startup-$arm-raw.sha256"
done
sha256sum -- ./*.json ./*.sha256 > receipts.sha256
