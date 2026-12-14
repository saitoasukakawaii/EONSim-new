# MOPT-21/22: opt-in monolithic nonlinear mesh equations and quality rejection

Extend PR #155. Only conforming dual-domain elastic Tet4 FSI is enabled.
Set fsi.mesh_hyperelastic: {poisson: 0.25, weight_power: 0.3,
min_relative_volume: 1e-6, min_mean_ratio: 0}. Other mesh laws are exclusive.
The accepted mesh is frozen through all Newton iterations and retries of
one physical step. The increment is stage mesh displacement minus accepted
displacement. Artificial M94 energy integrates over accepted physical volume
with E=(V_reference/V_accepted)^weight_power. This is not the svFSI
reference-weighted linear mesh law. No extra mesh solve or artificial
physical interface force is introduced.

The mesh rows use the full 3x3 component graph. Existing test/trial maps
project interface derivatives, including the mesh-to-structure chain.
Assembled tangent, reduced P, direct Jv and compact cached Jv share the
same artificial material. Nonlinear mesh SIMD falls back to scalar exact
cached actions. Existing default mesh laws remain unchanged.

Stage and recovered endpoint geometry are checked before trial.commit().
Existing StepRejected and TimeStepper::reject reduce physical dt according
to the case's time_control. No failed candidate advances accepted state
or publishes checkpoint/output. No new step-growth policy. New physical
controls enter rank agreement and checkpoint signatures. Rigid/projected
domains and incompatible laws are rejected. Weak-form export remains
restricted to its validated linear mesh law.

Tests: local full tangent FD, assembled/direct/cached/batched action,
reduced P mesh blocks, tiny real 1/2 rank trajectories, restart, quality
rejection with an actual retry and incompatible law rejection. Source
candidate only; compiled evidence pending. No B80 production baseline rerun.
