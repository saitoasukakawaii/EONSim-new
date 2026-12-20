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
case "$1" in
 full80) n=80; total=80; dt=1e-4; source_job=827; deck="$repo/07-fsi/ale/03-pipe_3D/svFSI.inp"; ref="$root/pipe3d-9d5c082-compare.jCoBBRrG/772.npz";;
 half16) n=16; total=160; dt=5e-5; source_job=828; deck="$root/svfsi-772-reference-B.4Dsd0oLS/07-fsi/ale/03-pipe_3D/svFSI.inp"; ref="$root/pipe3d-9d5c082-compare.jCoBBRrG/B.npz";;
 quarter32) n=32; total=320; dt=2.5e-5; source_job=829; deck="$root/svfsi-772-reference-full-dt4.OMVDqn3p/07-fsi/ale/03-pipe_3D/svFSI.inp"; ref="$root/pipe3d-577625c-post.plUnI7xe/full-dt4/C-full-798.npz";;
esac
run="$tools/runs/startup-$1"
out="$tools/artifacts/startup-$1-verification"
mkdir -p "$out"
cd "$out"
mapfile -t steps < <(seq 1 "$n")
if [ ! -s acceptance.json ] || [ ! -s candidate.npz ]; then
"$py" - "$audit/audit_eonsim_history.py" "$run" "$n" "$dt" "$total" <<'PY' > acceptance.json
import importlib.util, json, sys
from pathlib import Path
source, run, count, dt, total = sys.argv[1:]
spec = importlib.util.spec_from_file_location("history", source)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
m.DT = float(dt)
exec(compile(Path(source).read_text().split("if __name__")[0].replace("STEPS * DT - previous", f"{int(total)} * DT - previous").replace("DT = 1e-4", f"DT = {float(dt)!r}").replace("STEPS = 80", f"STEPS = {int(count)}"), source, "exec"), m.__dict__)
print(json.dumps(m.audit(Path(run)), indent=2, allow_nan=False))
PY
"$py" "$audit/adapt_eonsim_fields.py" --repo "$repo" --mesh-maps "$run/official_mesh_maps.npz" --mesh-audit "$audit/official_mesh_audit.json" --run-input "$deck" --fluid-pvd "$run/eonsim_pipe3d.pvd" --solid-pvd "$run/eonsim_pipe3d_solid.pvd" --ranks 32 --steps "${steps[@]}" --normalized candidate.npz --run-id "node01-slurm-$source_job" --audit-id "node01-$SLURM_JOB_ID" > adapt.json
fi
if [ "$n" != 80 ]; then
  native_root=${deck%%/07-fsi/*}
  "$py" "$audit/audit_svfsi_fields.py" --repo "$repo" --snapshots "$(dirname "$deck")/32-procs" --hash-manifest "$native_root/raw-outputs.sha256" --run-input "$deck" --steps "${steps[@]}" --normalized native-reference.npz --run-id "native-svfsi-$1" --audit-id "node01-$SLURM_JOB_ID" > reference-audit.json
  ref="$out/native-reference.npz"
fi
"$py" "$audit/compare_fields.py" --reference "$ref" --candidate candidate.npz --probes "$audit/pipe3d-probes.json" > comparison.json
"$py" "$audit/audit_interface_balances.py" --repo "$repo" --reference "$ref" --candidate candidate.npz > interface-balances.json
if [ "$n" = 80 ]; then "$py" "$audit/compare_fields.py" --reference "$ref" --candidate "$audit/candidate/candidate-796.npz" --probes "$audit/pipe3d-probes.json" > baseline-796-comparison.json; fi
sha256sum "$ref" candidate.npz ./*.json "$run"/{source.commit,trial-case.sha256,launch-command.txt} > sha256.txt
