# Transient fluid diagnostics recovered from 5d86e3f

## Time integration and stabilization

In b6653f6, fluid.stabilization_time_scale supplies positive seconds to the
temporal term of the SUPG/PSPG estimate for transient fluid. It excludes
fluid.stabilization_tau. The derivative, evaluation time and prescribed data
continue to follow the actual time grid. This control enters the restart
signature. The output-only fluid.checkpoint_interval counts accepted steps,
defaults to one and always saves the requested endpoint.

With -nonlinear_adaptive_pc and flexible GMRES, fd6ed81 supplies the accepted
step size, effective derivative interval, stage fraction and stabilization
interval to the existing factor reuse policy. A change forces a new PC.
The Jacobian and residual remain current. A restart rebuilds solver state.
Historical window options are not part of the current API.

Run the selected build with
`ctest --output-on-failure -R 'fluid_pressure_time|fluid_stabilization_time|fsi_stabilization_time|fluid_lu_reuse'`.
The variable-step BDF2 fixture checks PETSc numerical factorizations and field
differences against a fresh direct solve. Reuse depends on actual linear work.
No timing or convergence improvement is assumed.

## Field comparisons

The existing scripts/study_womersley.py remains the normal waveform entrypoint.
For accepted checkpoint phases use scripts/study_womersley_checkpoints.py
in an empty work directory. The mesh, executable and study definition remain
fixed when resuming. scripts/analyze_womersley.py checks ownership, coordinates,
clock, phase sampling and ghost agreement. scripts/compare_womersley.py
compares interpolated fields on nested red refinements of the same polygon.
Use NumPy, SciPy and h5py for this path. Run
`python -B tests/test_womersley_checkpoints.py` in that environment to exercise
all four cases. The affine patch and consistent mass checks include a negative
case outside the polygon.

scripts/analyze_svfsi_uniform_pressure.py additionally needs VTK for real output.
The local synthetic fixture checks the endpoint recurrence and detects incorrect
stage pressure. It does not establish a new reference solution. No original
production archives, old runner processes or global pass flags are imported.
