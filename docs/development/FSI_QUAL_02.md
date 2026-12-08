# FSI-QUAL-02 | Native fixed-window verification

The validation targets are B416 and C409 at four and 20 steps. Reproduce each window from rest with the original physical deck and `dt = 0.03125 s`. Compare equal physical times and consistent field registration, pressure reference, units, RCR history and pressure surfaces. A cross-code time ratio requires both endpoints to be numerically qualified.

Pin svFSI and its vendored svFSILS to `7bdb74cdd517310d6bf32c0bb7d42072aeac8658`. Compare the upstream source with the observation build and the experimental mesh-RHS projection as separate versions. [Baseline and previous validation protocol](FSI_SCALABLE_10_VALIDATION.md).

## Original equations

Sum the sparse rank-local contributions into the global operator. Use each assembled RHS entry once, from its owner. Preserve the active component mask and the original units. Add the captured RCR rank-one term to the coupled fluid equation. The offline verifier solves the original sparse equation independently using a bordered factorization and evaluates the actual native return in the same coordinate system.

### Acceptance of a captured linear call

The B416 reader expects the registered 32-rank partition and one coupled RCR port. It checks one-based maps, CSR ranges and diagonal pointers, face node bounds and uniqueness before indexing. Each global node must have exactly one owner. The output retains the original-coordinate owner residual and bordered reference solution difference for both equations.

| Gate | Mesh (MS), RCS/CG | Coupled (FS), diagonal scaling/GMRES |
| --- | --- | --- |
| Native report | Require the returned success flag and `fNorm < max(1e-23, 1e-10 iNorm)`. The header norms are in native solver coordinates. | Require the returned success flag and `fNorm < max(1e-23, 1e-3 iNorm)`. Check the initial norm against the captured scaled owner RHS. |
| Explicit residual | On the free owner rows, require `‖b_F − K_FF x_F‖₂ ≤ max(1e-23, 1e-10 ‖b_F‖₂)`. | Require the explicitly reapplied scaled residual on owner rows to satisfy `‖r_s‖₂ ≤ max(1e-23, 1e-3 ‖b_s‖₂)`, including the RCR term. |
| Fixed components | Inspect the actual return on every replica before restricting to free rows. Any nonzero homogeneous fixed component fails. | Inspect the actual physical return on owner and replica fixed components. Report the maximum absolute violation, signed value, one-based global node and component, and zero-based rank. |

For FS, the reader checks the captured scaled blocks against the two native multiplications `(W K) W`, the RHS against `W b`, and the scaled face vector against `W v`. In each local sparse product it uses that rank's returned scaled iterate. It sums contributions into global rows, takes the RHS once per owner, and applies the shared port via the owner dot product. The separate `single_owner_scaled_residual` substitutes the owner's iterate on all copies. Differences between these norms can expose inconsistent ghost iterates. The bordered original-coordinate solve uses a single physical owner vector. The sign of the port basis requires a separate oriented-geometry check because reversing the entire basis preserves its outer product.

The native and explicit gates keep independent limits and results. A GMRES call with initial norm at or below the absolute threshold can return before setting its success flag in the pinned source. The receipt identifies this branch and retains the recorded flag. The reader reports the captured cycle budget for both supported GMRES configurations (20 or 24 cycles, restart 850). A passing call is evidence for that configuration and call only.

### Capture and replay

Apply the [full-window observation patch](../research/data/fsi-qual-02/observation-only.patch) to the pinned svFSI tree and rebuild svFSI with its vendored svFSILS. Use a fresh working directory for each run. The native application writes files for successive mesh and coupled solver calls and continues after each return. The suffix number is the linear call ordinal within its equation. The rank-zero `QUAL02_CALL` record binds its equation and ordinal to `cTS`, `cEq`, equation iteration, time and step size. The [frozen-MS observation patch](../research/data/fsi-qual-02/frozen-ms-observation.patch) is a separate alternative for MS calls 1 and 4. It finalizes MPI immediately after the fourth mesh solve. Use the full-window patch when the accepted physical endpoint is required.

| Per-rank stream | Contents relevant to the reader |
| --- | --- |
| MS `.raw`, `.controls`, `.returned` | Raw application CSR, constraint mask and RHS. Controls are three int32 values (solver, preconditioner, maximum iterations) and two real64 tolerances. The return header is int32 iterations, int32 success, real64 initial and final norms, followed by physical return and matrix. |
| Legacy MS `.raw`, `.returned` | The 20-byte return header contains iterations and both norms. Its success bit is unavailable. The reader labels control provenance as protocol and never infers success from the norm. |
| FS `.raw`, `.scaled`, `.returned` | Raw matrix and RHS, actual scaled CSR/blocks/RHS/weights and face vectors. The 32-byte return header contains iterations, success, initial and final norms and the logarithmic diagnostic, followed by the physical return. |
| FS `.iterate` | Exact GMRES return in native order before multiplication by the right scaling. Older captures with `.action` supply the same iterate in the first array. When only the physical return exists, the reader labels the reconstruction `returned/W` and uses it on nonzero-weight components. The division can introduce one more rounding step. |

All documented streams use little-endian int32 and real64. A consistent return header is required across ranks. A valid receipt uses `PASS` (exit 0) when both gates and the fixed components pass, `FAIL` (exit 1) for a demonstrated failure, or `INCOMPLETE` (exit 2) when the available checks pass but the legacy MS success bit is missing. Malformed or inconsistent input raises a reader error before a qualification receipt is issued.

Run the fixture and replay commands from the public data directory with Python 3.10+, NumPy and SciPy.

```sh
python test_frozen_reference.py -v
python frozen_reference.py "$CAPTURE_DIR" MS 1
python frozen_reference.py "$CAPTURE_DIR" FS 4
```

The Python fixture generates all streams in a temporary directory. It includes nonuniform scaling, a shared port, constrained components, inconsistent ghost returns and corrupted input. The [owner-only experiment](../research/data/fsi-qual-02/mesh-owner-only.patch) copies the mesh RHS from owners to shared replicas before FSILS on the pinned B416 layout. It preserves the original solver controls. Verify the projection with [check_projection.f90](../research/data/fsi-qual-02/check_projection.f90). Bind physical-window results to the linked executable, case and input manifests, accepted steps and actual endpoint.

### Native observation regression

The [Fortran fixture](../research/data/fsi-qual-02/test_observation.f90) runs five mesh and five coupled solves through the native application entry point on one or two MPI ranks. It includes a constrained component, a signed port and an iteration-limited mesh return. Its synthetic solver controls exercise the collector independently of the B416 reader's fixed qualification controls. Compare the complete returned `R`, `Val`, iteration counts, success flags and norms byte for byte between pristine and observed builds.

With a GNU Fortran MPI wrapper, set `BASE` and `OBS` to absolute paths of separate pristine and patched svFSI trees, and `DATA` to the absolute path of this PR's data directory. Run the two builds and comparisons in a fresh working directory.

```sh
mkdir build-base build-observe
(cd build-base && sh "$DATA/build_observation_fixture.sh" "$BASE" "$DATA/test_observation.f90")
(cd build-observe && sh "$DATA/build_observation_fixture.sh" "$OBS" "$DATA/test_observation.f90")
for n in 1 2; do
    mkdir "base-$n" "observe-$n"
    (cd "base-$n" && mpiexec -n "$n" ../build-base/test_observation)
    (cd "observe-$n" && mpiexec -n "$n" ../build-observe/test_observation)
    for file in "base-$n"/native-*.bin; do
        cmp "$file" "observe-$n/${file##*/}" || exit 1
    done
    test -s "observe-$n/ms-5-000.returned" && test -s "observe-$n/fs5-000.iterate" || exit 1
done
```
