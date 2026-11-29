#!/bin/sh
set -eu
data=$1
shift
if [ "${OMPI_COMM_WORLD_RANK:?}" = 0 ]; then
    exec perf record -e cpu-clock:u -F 49 --call-graph fp -o "$data" -- "$@"
fi
exec "$@"
