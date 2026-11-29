#!/bin/bash
# Run one native capture or one archived MS diagnostic in its Slurm allocation.
set -eu
here=$(cd -- "$(dirname -- "$0")" && pwd)
data=$(dirname -- "$here")
repo=$(cd -- "$data/../../.." && pwd)
case "${1:?expected a native MS diagnostic entry point}" in
    native_ms_snapshot.py|native_ms_replay.py|native_ms_b4.py|native_fs4_probe.py) ranks=32 ;;
    native_ms_system.py) ranks=1 ;;
    *) exit 2 ;;
esac
if [ "${SLURM_NTASKS:?}" -ne "$ranks" ]; then
    echo "Expected $ranks Slurm tasks" >&2
    exit 2
fi
entry="$here/$1"
if [ "$1" = native_fs4_probe.py ]; then entry="$data/fsi-scalable-06/$1"; fi
shift
py=${FSI05_PY:-"$HOME/miniforge/envs/moose/bin/python"}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$data/fsi-scalable-02:$repo/scripts:$repo/tests:$repo/cases/fsi:$data/fsi-pressure-faces-2026-11-24:$data/fsi-smooth-load-2026-11-24"
cpus=$("$py" -c 'import os,sys; a=sorted(os.sched_getaffinity(0)); n=int(sys.argv[1]); assert len(a)>=n; print(",".join(map(str,a[:n])))' "$ranks")
exec taskset -c "$cpus" "$py" "$entry" "$@"
