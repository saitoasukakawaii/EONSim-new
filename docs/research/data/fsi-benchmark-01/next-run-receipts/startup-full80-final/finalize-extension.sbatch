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
run="$tools/runs/startup-full80"
data="$tools/artifacts/startup-full80-verification"
group="$tools/artifacts/startup-extension-comparisons"
out="$tools/artifacts/startup-full80-final"
mkdir "$out"
"$py" "$audit/compare_fields.py" --reference "$audit/candidate/candidate-796.npz" --candidate "$data/candidate.npz" --probes "$audit/pipe3d-probes.json" > "$out/827-vs-796.json"
"$py" "$tools/jobs/slice-trajectory.py" "$data/candidate.npz" "$data/prefix-eight.npz" 1 1 8
"$py" "$audit/compare_fields.py" --reference "$tools/artifacts/startup-eight/candidate.npz" --candidate "$data/prefix-eight.npz" --probes "$audit/pipe3d-probes.json" > "$out/827-prefix-vs-816.json"
cp "$data"/{acceptance,adapt,comparison,interface-balances,baseline-796-comparison}.json "$out/"
cp "$run"/{trial-case.sha256,source.commit,elf-check.log,inputs-check.log,partition-check.log,launch-command.txt,slurm-job.txt,official_pipe3d_comparison.yaml,run.exit,eonsim_pipe3d.csv} "$out/"
grep -E '^(fsi_step=|field_residual )' "$run/solver.stdout" > "$out/accepted.log"
cp "$group"/startup-full80-raw.sha256 "$out/"
cp "$tools/jobs/finalize-extension.sbatch" "$out/"
sacct -j 827,828,829,830,834,835,836,837 -X -P -o JobID,State,ExitCode,Elapsed,NodeList > "$out/slurm.tsv"
(cd "$out"; sha256sum -- * > manifest.tmp; sed '/ manifest.tmp$/d' manifest.tmp > manifest.sha256; rm manifest.tmp; sha256sum -c manifest.sha256 >/dev/null)
tar -czf "$tools/artifacts/startup-full80-final.tar.gz" -C "$tools/artifacts" startup-full80-final
sha256sum "$tools/artifacts/startup-full80-final.tar.gz"
