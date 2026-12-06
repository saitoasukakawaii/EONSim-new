#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 2 ]]; then
  echo "Usage: bash run-spatial.sh /path/to/spatial_velocity.py OUTPUT_ROOT" >&2
  exit 2
fi

script=$(realpath "$1")
output=$(realpath "$2")
workspace="$HOME/workspace"
history="$workspace/fsi-benchmark-01-sol-evidence"
next="$workspace/EONSim-pipe3d-next-run.nqgwoIvH"
audit="$workspace/EONSim-pipe3d-audit.VrzutlyR"
reader="$next/delivery/docs/research/data/fsi-benchmark-01"
official="$history/772-independent-audit.Kngh5JId/pinned-tests"
reference="$history/pipe3d-9d5c082-compare.jCoBBRrG/772.npz"
refinement="$next/artifacts/startup-refinement-short"
python="$HOME/miniforge/bin/python3"
historical="$reader/next-validation/pipe3d-full80-comparison.json"

test -r "$script"
mkdir "$output"
cd "$output"
sha256sum "$script" "$reader/compare_fields.py" > tools.sha256
"$python" -VV > python.txt

run_pair() {
  local name=$1 ref=$2 candidate=$3 status=0
  shift 3
  sha256sum "$ref" "$candidate" > "$name.inputs.sha256"
  "$python" -B "$script" --reader-dir "$reader" --official-repo "$official" \
    --reference "$ref" --candidate "$candidate" --output "$output/$name" "$@" \
    > "$name.stdout" 2> "$name.stderr" || status=$?
  printf '%s\n' "$status" > "$name.exit"
  return "$status"
}

run_pair 772-vs-827 "$reference" "$next/artifacts/startup-full80-verification/candidate.npz" --history "$historical"
run_pair 772-vs-796 "$reference" "$audit/candidate/candidate-796.npz" --history "$historical" --history-candidate 796
short_steps=(--steps 1 2 3 4 5 6 7 8)
run_pair 779-vs-816 "$refinement/reference-h.npz" "$refinement/candidate-h.npz" "${short_steps[@]}"
run_pair 780-vs-828 "$refinement/reference-h2.npz" "$refinement/candidate-h2.npz" "${short_steps[@]}"
run_pair 798-vs-829 "$refinement/reference-h4.npz" "$refinement/candidate-h4.npz" "${short_steps[@]}"
