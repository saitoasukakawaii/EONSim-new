# FSI-QUAL-02 | Native fixed-window verification

The validation targets are B416 and C409 at four and 20 steps. Reproduce each window from rest with the original physical deck and `dt = 0.03125 s`. Compare equal physical times and consistent field registration, pressure reference, units, RCR history and pressure surfaces. A cross-code time ratio requires both endpoints to be numerically qualified.

Pin svFSI and its vendored svFSILS to `7bdb74cdd517310d6bf32c0bb7d42072aeac8658`. Compare the upstream source with the observation build and the experimental mesh-RHS projection as separate versions. [Baseline and previous validation protocol](FSI_SCALABLE_10_VALIDATION.md).

## Original equations

Sum the sparse rank-local contributions into the global operator. Use each assembled RHS entry once, from its owner. Preserve the active component mask and the original units. Add the captured RCR rank-one term to the coupled fluid equation. The offline verifier solves the original sparse equation independently using a bordered factorization and evaluates the actual native return in the same coordinate system.

The mesh stopping criterion is `max(1e-23, 1e-10 ||b||₂)` in the original coordinates. The native coupled protocol uses `max(1e-23, 1e-3 ||b_scaled||₂)` with the scaled owner norm and includes the RCR action. Record the original coupled residual and the scaled residual with their respective RHS norms.

## Verification and build controls

- Use [frozen_reference.py](../research/data/fsi-qual-02/frozen_reference.py) on a complete capture supplied by the local evidence archive. Provide `MS` or `FS` and the captured correction slot as arguments. Use [test_frozen_reference.py](../research/data/fsi-qual-02/test_frozen_reference.py) to run manufactured mesh and RCR regression cases.
- Apply the [observation patch](../research/data/fsi-qual-02/observation-only.patch) to the pinned upstream source to capture the original equations. The [experimental patch](../research/data/fsi-qual-02/mesh-owner-only.patch) leaves the original tolerances and coupled restart budget unchanged. It copies the mesh RHS from the owner to shared replicas before entering FSILS, in the pinned B416 rank layout. Verify the projection with [check_projection.f90](../research/data/fsi-qual-02/check_projection.f90).
- Bind each run to the source, the linked svFSILS implementation, the native executable and the case manifest. Preserve the archived matrices, masks, RHS and actual returned vectors for the first failing corrections and distinguish a linear rejection from the first missing physical endpoint.
