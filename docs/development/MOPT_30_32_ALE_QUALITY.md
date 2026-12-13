# MOPT-30–32: nonlinear mesh PC, discrete geometry and adaptive time control

## MOPT-30
The standalone nonlinear ALE extension supports `matrix_free=true,
diffusion_pc=true`. The exact M94 Jacobian-vector product is unchanged.
Only the assembled preconditioner uses a frozen, positively weighted
vector Laplacian on the accepted geometry. Owned constraints and synchronized
ghost constraint masks eliminate both constrained rows and columns; the
driver inserts identity constrained rows. Select PETSc GAMG and FGMRES
using the existing trusted PETSc options. This is not a new global FSI
block preconditioner. The test exercises non-affine displacement, real
nonlinear iterations and exact-action agreement with assembled M94.

## MOPT-31
For a linear-in-time Tet4 trajectory the oriented swept face volumes are
integrated analytically. Their sum must equal the physical volume change.
The cubic determinant is checked at its endpoints and all stationary
points; a valid endpoint pair can still conceal an intermediate inversion.
The optional `linear_path_guard` checks accepted-to-stage and
accepted-to-endpoint segments before publication. This is a geometric
GCL identity and path guard, not yet a conservative space-time flow
discretization or proof of uniform-flow preservation for every FSI
time integrator.

## MOPT-32
Opt-in settings under `fsi.mesh_hyperelastic`:

    linear_path_guard: true
    min_mean_ratio: 0.05
    soft_min_mean_ratio: 0.20
    quality_step_reduction: 0.5

The hard limits still reject and retry a failed candidate without
committing history. If the accepted stage/endpoint global minimum shape
ratio is below the soft threshold, cap the *next* step after commit.
The time-control floor limits the cap; there is no step growth or change
to the accepted time. Configuration agreement and checkpoint signatures
include the active controls; restart retains next_dt. Defaults disable
both new behaviors and retain old checkpoint signatures.

Regression tests use analytic affine swept flux, an intermediate collapse
case, 1/2 MPI rank nonlinear ALE, and a short conforming FSI trajectory
with restart and quality-triggered time cap. Production large-mesh
scaling, free-stream conservation and arbitrary high-order moving
geometry are separate qualification gates.
