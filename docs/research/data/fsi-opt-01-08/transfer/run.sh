#!/usr/bin/env bash
# Run under the repository's PETSc 3.23.7 Release environment.
set -euo pipefail
root=$(git rev-parse --show-toplevel)
example=$(cd "$(dirname "$0")" && pwd)
base_ref=${1:-0a8adf1708a11451c4d78ae5daf58d4119f123be}
opt_ref=${2:-HEAD}
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

build() {
    local name=$1 ref=$2 src="$work/$1-src"
    mkdir "$src"
    git -C "$root" archive "$ref" include src/algebra src/core/petsc_runtime.cpp | tar -x -C "$src"
    local flags=()
    read -ra flags <<< "$(pkg-config --cflags --libs PETSc)"
    mpicxx -std=c++17 -O3 -DNDEBUG -ffunction-sections -fdata-sections \
        -I"$src/include" -I"$src/src/algebra/multigrid" -I"$src/src/algebra" \
        "$example/bench.cpp" "$src/src/algebra/multigrid/transfer.cpp" \
        "$src/src/core/petsc_runtime.cpp" "${flags[@]}" -Wl,--gc-sections -o "$work/$name"
}

build base "$base_ref"
build opt "$opt_ref"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for ranks in 2 4; do
    for variant in base opt opt base base opt; do
        echo "$variant"
        mpiexec --bind-to none -np "$ranks" "$work/$variant"
    done
done
