#!/usr/bin/env bash
# Each input checkout has its matching Release archive at build/release/libeonsim_core.a.
set -euo pipefail
base=${1:?usage: run.sh BASELINE_CHECKOUT CANDIDATE_CHECKOUT}
candidate=${2:?usage: run.sh BASELINE_CHECKOUT CANDIDATE_CHECKOUT}
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
read -ra petsc_flags <<< "$(pkg-config --cflags --libs PETSc)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for version in base candidate; do
    src=$base
    numeric_builds=9
    if [[ "$version" == candidate ]]; then src=$candidate; numeric_builds=1; fi
    mpicxx -O3 -DNDEBUG -std=c++17 -I"$src/include" -I"$src/tests" "$here/bench.cpp" \
        "$src/build/release/libeonsim_core.a" "${petsc_flags[@]}" -lopenblas -lmetis -lhdf5 -fopenmp \
        -Wl,--wrap=MatNullSpaceCreate -o "$work/$version"
    echo "$version"
    for args in "false false $numeric_builds" "true true $numeric_builds" "true false 9"; do
        read -r scaling reuse expected <<< "$args"
        mpiexec --bind-to none -np 2 "$work/$version" -with_scaling "$scaling" \
            -with_reuse "$reuse" -expected_builds "$expected" -options_left no
    done
done
