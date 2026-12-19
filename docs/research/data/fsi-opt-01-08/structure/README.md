# OPT-01 structural GAMG rigid-mode lifetime

The Release experiment links the real production hierarchy and wraps its PETSc `MatNullSpaceCreate` calls. It counts creations of the three-vector structural basis independently of EONSim's build counter. The 2-rank manufactured problem has 35 active structural rows, 147 entries in the structural submatrix and an empty owner. After cold setup, eight increasing diagonal perturbations exercise eight numeric refreshes. At each phase the independent checks require three rigid modes and absolute structural/constraint residual below `1e-10` after applying the preconditioner. The inner GMRES/GAMG tolerance is `1e-12`.

| Field scaling | Hierarchy reuse option | Generations | PETSc basis creations before → after | Worst checked residual in both builds |
|---|---|---:|---:|---:|
| Off | Off | 1 | 9 → 1 | 5.966e-12 |
| On | On | 1 | 9 → 1 | 4.745e-12 |
| On | Off | 9 | 9 → 9 | 4.745e-12 |

In the second case the accepted refresh uses the original left and right scaling vectors. In the third case each changed matrix triggers a new hierarchy and a new rigid basis. For the scaled reuse test only, the age and drift limits admit all eight perturbations. The measurement counts setup operations and checks the structural correction, without estimating a solver wall-time gain.

## Scaling lifetime in the production code

The [hierarchy constructor and refresh](../../../../../src/algebra/multigrid/hierarchy.cpp) establish three dependencies.

- `fine_data()` constructs candidate rows from the supplied semantics and reference coordinates. At hierarchy construction, `equilibrate()` sets the right scale and transforms each candidate to scaled coordinates using that same vector.
- Numeric-only refresh requires the same matrix, ownership, graph and constraint mask. With scaling enabled, it copies the new values and applies the generation's existing left and right scales. Neither the right scale nor candidate rows are rewritten on this path.
- A required rebuild constructs a new hierarchy, recomputes its scale, candidate rows and structural row selection, then transfers the new levels and scales together. The [structural block](../../../../../src/algebra/multigrid/solid_return.cpp) owns its rigid basis within that level. The native FP32 storage-release path cannot be selected with a structural block return under the [option checks](../../../../../src/algebra/fsi_mg_options.cpp).

## Reproduce

Use Linux, a static core library and the repository's PETSc 3.23.7 Release environment. The measurements used the same shared AMD EPYC 9V74 worker as the [transfer experiment](../transfer/README.md), GCC 15.3.0, Open MPI 5.0.8 and one thread per rank.

```sh
git worktree add --detach ../fsi-opt-base 0a8adf1708a11451c4d78ae5daf58d4119f123be
git worktree add --detach ../fsi-opt-candidate 4ededadc1200ca8a27206b3e05f033001786af8a
for checkout in ../fsi-opt-base ../fsi-opt-candidate; do
    cmake -S "$checkout" -B "$checkout/build/release" -G Ninja \
        -DCMAKE_BUILD_TYPE=Release -DEONSIM_ENABLE_PETSC=ON
    cmake --build "$checkout/build/release" --target eonsim_core
done
bash docs/research/data/fsi-opt-01-08/structure/run.sh ../fsi-opt-base ../fsi-opt-candidate
```

[Raw 2-rank output for all six launches](mpi2.log) · [experiment](bench.cpp)
