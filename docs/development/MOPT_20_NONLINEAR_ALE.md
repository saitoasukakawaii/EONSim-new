# MOPT-20: nonlinear ALE extension (candidate)

Stacked independently on PR #140 at cc7cf4ff. No production FSI model,
preconditioner or time integration is changed.

The artificial mesh residual is the gradient of an nHK/M94 energy on the
accepted geometry, with optional frozen per-cell Young stiffening
(mean accepted volume / cell volume)^power. Reuse existing solid material
stress/tangent and exact action. Rigid translation is eliminated from the
local gradient by subtracting the first nodal increment. The relative
Jacobian J=det(I+grad d) must meet the configured positive floor.

extend_hyperelastic uses existing LinearSystem only for a boundary lifting
predictor and NonlinearSystem for the nonlinear residual. The entire
continuation solves on the same accepted reference configuration. Accepted
load fractions are local to the call: a failed full displacement throws
StepRejected and does not commit any mesh coordinates or history. This is
not physical time stepping or a monolithic FSI coupling.

v1 requires complete exterior Dirichlet data (sorted unique owned rows),
conforming Tet4 and one common MPI option configuration. Optional exact
matrix-free action. Actual trial/final geometry is independently checked
for positive Tet4 orientation, relative volume and minimum mean ratio.
No guarantee of global injectivity. Curved/sliding geometry and a true
nonlinear monolithic mesh block are separate subsequent stages.

New CTests exercise an independent unit-tet M94 energy, directional
finite differences, exact action, affine patch test, signed volume ratio,
1/2 rank agreement against the analytic solution and rejection of a
fully inverted prescribed displacement without modifying the accepted
mesh. Candidate only: compiled numerical results pending.

The local artificial material is built in the existing dependency-free kernel target with `meshopt_ale_kernels.hpp`; only the extension driver depends on MPI/PETSc. This avoids a reverse dependency from future FSI element kernels to the meshopt driver. Inherited the main-aligned CI block-trace mapping repair cfc96c6.

MOPT-21/22 adds an opt-in conforming monolithic mesh law; see [MOPT-21/22](MOPT_21_22_MONOLITHIC_ALE.md). Independent extension remains available.
