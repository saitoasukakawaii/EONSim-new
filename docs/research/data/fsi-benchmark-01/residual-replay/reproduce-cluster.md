# 772 restart and spatial replay

The server run directory is `/home/shuoxing/workspace/pipe3d-residual-ops.Po78DDCf`.
The tracked archive `spatial-and-states.zip` includes the five paired spatial reports and selected native states.
Its `inputs.sha256` records the actual NPZ, comparison history and script hashes.
`results.sha256` and `owners.sha256` record the corresponding output hashes.

From this directory, replay the archive checks and plot with:

```bash
work=$(mktemp -d)
python -m zipfile -e spatial-and-states.zip "$work"
(cd "$work" && sha256sum -c results.sha256 && sha256sum -c owners.sha256)
python plot_velocity.py "$work/772-vs-827/spatial.json" "$work/velocity.png"
```

The 772 source is the pinned official case and its historical 32-rank output.
Run these commands from this directory in a checkout of the delivery branch on the server.

```bash
ops=$(mktemp -d)
tools=$(realpath ../next-validation)
audit_env=/home/shuoxing/workspace/pipe3d-residual-ops.Po78DDCf/python-deps
bash run-spatial.sh ../spatial_velocity.py "$ops/spatial"
py="$HOME/miniforge/bin/python3"
history="$HOME/workspace/fsi-benchmark-01-sol-evidence"
case_path=07-fsi/ale/03-pipe_3D
official="$history/772-independent-audit.Kngh5JId/pinned-tests/$case_path"
raw="$history/official-pipe3d-bound.3ft7xbS0/$case_path/32-procs"
partition="$history/ad02a929-candidate.1pQFzsed/case/part32"

"$py" -B "$tools/extract_pipe3d_history.py" \
  --official-case "$official" --sv-output "$raw" --step 1 --cells 1 \
  --output "$ops/history-smoke.json"

"$py" -B "$tools/extract_pipe3d_history.py" \
  --official-case "$official" --sv-output "$raw" --step 1 \
  --cells 103000 102973 103001 103013 --output "$ops/history-inlet37-step1.json"

while read -r step cells; do
  read -r -a ids <<< "$cells"
  "$py" -B "$tools/extract_pipe3d_history.py" \
    --official-case "$official" --sv-output "$raw" --step "$step" \
    --cells "${ids[@]}" --output "$ops/history-spatial-step$step.json"
done < <("$py" -B -c 'import json,sys; data=json.load(open(sys.argv[1])); [print(step, *group["cells"]) for step, group in data["by_step"].items()]' "$ops/spatial/772-vs-827/samples.json")

for input in "$ops"/history*.json; do
  name=${input##*/}
  PYTHONPATH="$audit_env" "$py" -B "$tools/map_pipe3d_partition.py" \
    --history "$input" --partition "$partition" --output "$ops/owners-${name#history-}"
done
```

The mapper used h5py 3.12.1 installed into the isolated `python-deps` directory.
Both full-window spatial runs exited zero using the historical per-endpoint comparison.
The three eight-endpoint runs exited zero after adding explicit `--steps 1 2 3 4 5 6 7 8`.
These postprocessing runs used the existing files and consumed no new solver allocation.
The accepted model dispatch and reasoning level are recorded in `provenance.json`.
