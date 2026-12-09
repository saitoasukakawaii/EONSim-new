# FSI-QUAL-03 | Physics Block PC and outer Krylov experiments

Use the assembled physics Block PC and nodal Schur with right FGMRES as the `pipe_3D` control. Read the control from the original launch receipt and validate the executable hash. Preserve time integration, grid, initial state, rank layout, binding, thread count, checkpoint and output frequency. The original linear gate is `max(1e-12, 1e-8 ||b||₂)` on the official pipe. B416 and C409 use their existing fixed-window physical and original-coordinate protocols. See [the previous solver and physical validation](FSI_SCALABLE_10_VALIDATION.md).

## Single-factor screening

| Test | Control and proposed change | Evidence |
| --- | --- | --- |
| FGMRES workspace and restart | Inspect the actual restart and memory allocation. Test restart lengths 60 and 90 one at a time against the baseline, and test preallocation separately. | Number of iterations, restart work, peak RSS, main orthogonalization, whole-run time. |
| Block apply | Identify the velocity, pressure, structure and mesh subsolvers from the actual KSP tree. Change the named velocity GAMG coarse solve tolerance separately from PC reuse and from the outer solver. | Per-block setup and apply cost, coarse KSP work, same outer and nonlinear gates. |
| Schur approximation | Compare nodal, LSC, BFBt and PCD at the same outer criterion. Measure the structural response or the coupled added-mass recipe in separate experiments. Use paired states and actual pressure, structure and interface RHS vectors for frozen checks. | Setup/update cost, correction quality and full nonlinear trajectory. |
| PIPEFGMRES | Switch only the outer KSP. Compare visible waiting and actual reductions under identical binding. | PETSc operations and communication counts, explicit true residuals, accepted states. Report the observed node count. |
| Reuse and initial guess | Compare existing correction recycling and flexible deflation separately. Match each current Jacobian with newly evaluated recycle images. Measure construction, projections, initial residual and invalidation. Check HPDDM support from the actual build configuration before selecting a GCRO-DR experiment. | Original residual, candidate cost, counts and memory under identical failure budget. |
| Inner tolerance and Newton forcing | Measure coarse or inner KSP tolerance with fixed outer gate. In a distinct test, measure adaptive Newton forcing. | Physical acceptance and declared gate for each run. Separate fixed-gate performance from tolerance-changing runs. |

The [interleaved pipe driver](../research/data/fsi-qual-03/run_pipe_screen.py) runs one short pair per candidate as a screen or three or five pairs for repeated trials. Supply a control receipt from the candidate-capable build with a flat, unique solver option table. Both legs use the executable identified by that receipt. Untimed one-step probes check the effective outer KSP, restart, iteration budget, preconditioning side, norm and tolerances. The driver also checks unused candidate options, the reported predictor setting and the named nodal shell. Run the selected configurations over the fixed full window before reporting a performance result. Treat run order, settings, working-directory identity and exit code as part of the result. Check every accepted endpoint and its native fields before bringing its timings into a paired comparison.

## Local velocity inverse candidate

The candidate `-pc_plan_schur_approx nodal_local_velocity` uses the current nodal velocity inverse `H` already formed for the physics fluid Schur matrix `D − C H B`. It applies `H` as one PREONLY/SHELL subsolve and shares the updated matrix with the pressure approximation. The root and fluid parent KSPs and the velocity, inner and upper subsolves must use original coordinates without diagonal scaling. The outer operator and original-equation gate continue to apply. The existing `nodal` option remains the control.

The algebraic regression checks the local inverse against a cofactor calculation before and after numerical refresh while requiring the outer solution to satisfy the original assembled equations. A local MPI fixture exercised one, two and four ranks, as well as explicit inner and upper subsolvers and validation of conflicting overrides. Use the locked Release and the actual full-window test to assess convergence and net cost on the original grid.

## Same-correction step prediction

`-nonlinear_step_predict_newton N` selects one Newton correction to seed from the previous physical step. The option defaults to zero. With a matching step, layout, constraints and time coefficients, let `u` be the previous accepted linear correction and `c = J u` using the current assembled matrix. The trial is `u(cᵀb)/(cᵀc)`. Accept the trial only when a fresh original-residual evaluation lowers its norm below the zero-guess residual. Time-step retries and PC rebuilds invalidate the retained direction. This option requires the original-residual verifier and the effective analytic Jacobian callback with the current assembled operator. The solver checks these before the first KSP, including after creation of a new SNES workspace.

Run the predictor against the nodal control using the same binary, with the local velocity inverse disabled in both legs. Compare the number of attempts and accepted guesses, predictor work, outer iterations, PCApply, peak memory and the qualified end-to-end time. Unit checks cover changing Jacobians, blocked guesses, skipped steps, empty owners, context changes and a budgeted PC rebuild.

## Timing

Measure launcher-to-exit time and report the accepted-step loop separately. Retain PETSc events for residual and Jacobian assembly, operator application, PC setup and apply, outer orthogonalization and reductions, output and checkpoint work. Preserve event nesting. Maximal per-rank events and the process RSS maxima can occur on different ranks and at different times. Report each matched time pair and iteration count, the median paired ratio and the range. Use whole-window comparisons when deciding whether an option should become the default.
