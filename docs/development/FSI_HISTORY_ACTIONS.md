# Local-contribution accepted-history operators

`solve_fsi_history_actions` is an opt-in derivative observer, parallel to the
bounded assembled reference. The exact global state action and transpose
contract the current local physical tangent with separate test/trial maps.
The observer does not assemble an additional exact global J. It provides a
frozen-geometry P with the same physical block mask as native reduced FSI P
(including port couplings), suitable for testing forward/transpose Krylov.

The five rectangular history and endpoint derivatives share the reference
contribution generator. Local action storage sorts and sums duplicate
rank-local contributions, compresses their row/column ids, then uses PETSc
sparse VecScatter gathers and reverse ADD_VALUES scatter. Both actions
use the same retained values. No global AIJ history matrix or all-state
gather is required. This is **partial assembly**: local coefficients remain
stored, temporary derivative construction still uses element tangents, and
the retained-plan byte count excludes PETSc communication internals and
peak allocations. It is not a claim of matrix-free history AD with zero
local coefficient storage or an entirely assembly-free primal/adjoint.

Existing observer APIs remain available. Borrowed handles cannot survive
their callback. The default primal solver is unchanged. Fixed schedule,
constant pressure parameter and compatible native checkpoints are required.
