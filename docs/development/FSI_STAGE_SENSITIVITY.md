# Opt-in elastic FSI stage sensitivity reference

The new `solve_fsi_linearized` API provides a collective observer of accepted trial stages. It independently assembles the full exact reduced tangent and analytic columns for Young modulus, solid density and evaluated inlet pressure, using the existing physical kernels and the actual reduced trial/test projections. It includes the state tangent of RCR ports but holds their own parameters and history fixed. An evaluated pressure is not automatically the base pressure waveform derivative.

A residual evaluator is valid inside the callback only and allows state/parameter perturbations with the same frozen accepted history. All PETSc objects are borrowed and read-only. The observer must be collective and cannot retain references or mutate history. Its errors are fatal. The default solve path does not allocate the extra matrices/vectors. The reference interface is bounded by max_dofs and does not claim a production matrix-free transpose.

This is NOT a full transient adjoint: derivatives of previous accepted physical states, ALE/solid endpoint updates, RCR history, adaptive step schedules and parameter-dependent constraints/initial conditions are not supplied. Use only for frozen-stage checks and first-step gradients with parameter-independent initialization. Full history interfaces and checkpoint integration remain separate.
