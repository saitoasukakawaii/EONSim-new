#!/usr/bin/env bash
# One recovery method for both pinned PETSc environments. No solver or latest URLs.
set -euo pipefail
root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
version=${1:-3.23.7}
state=${2:-"$root/.cloud"}
case "$version" in 3.23.7|3.19.6) ;; *) echo 'Expected PETSc 3.23.7 or 3.19.6' >&2; exit 2;; esac
[[ $(uname -s) == Linux && $(uname -m) == x86_64 ]] || { echo 'Requires Linux x86_64' >&2; exit 2; }
if [[ "$version" == 3.23.7 ]]; then
    # The pinned SuiteSparse builds require x86-64-v3; do not silently install
    # an environment that would later crash with an illegal instruction.
    for flag in avx avx2 bmi1 bmi2 f16c fma abm movbe xsave sse4_1 sse4_2 popcnt ssse3 cx16 lahf_lm; do
        grep -qw "$flag" /proc/cpuinfo || { echo "CPU lacks x86-64-v3 feature: $flag" >&2; exit 2; }
    done
fi
mkdir -p "$state"
state=$(cd "$state" && pwd)
lock="$root/environments/petsc-$version-linux-64.lock"
sha=701f39c06f8e6a670a0e186c8479b9e5c0502a2f0cda6cef65d83bdd2875e8bd
mamba="$state/micromamba"
if [[ ! -f "$mamba" ]]; then
    # The standalone GitHub release asset was replaced under the same tag.
    # The original conda-forge package contains the exact pinned executable.
    archive_sha=9a97976244929bbae28fb1fae504e74a3e7e6d1932870e3a03321f01b7fbd07b
    staging=$(mktemp -d "$state/micromamba.XXXXXXXX")
    trap 'rm -f "$staging/package.tar.bz2" "$staging/binary"; rmdir "$staging"' EXIT
    curl --fail --location --retry 3 --connect-timeout 30 --max-time 300 \
        https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-0.tar.bz2 -o "$staging/package.tar.bz2"
    printf '%s  %s\n' "$archive_sha" "$staging/package.tar.bz2" | sha256sum --check
    tar -xOjf "$staging/package.tar.bz2" bin/micromamba > "$staging/binary"
    printf '%s  %s\n' "$sha" "$staging/binary" | sha256sum --check
    mv "$staging/binary" "$mamba"
fi
printf '%s  %s\n' "$sha" "$mamba" | sha256sum --check
chmod +x "$mamba"
export MAMBA_ROOT_PREFIX="$state/mamba"
export CONDA_PKGS_DIRS="$state/mamba/pkgs"
# Explicit packages include hashes. Re-running verifies the lock, then uses the cache.
prefix="$state/petsc-$version"
action=create
[[ ! -f "$prefix/conda-meta/history" ]] || action=install
"$mamba" "$action" --yes --prefix "$prefix" --file "$lock"
printf '%s\n' "$prefix" > "$state/prefix-$version.txt"
