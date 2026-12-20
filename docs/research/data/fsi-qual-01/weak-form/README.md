# Independent frozen-state proof for conforming pipe FSI

Use this verifier to rebuild the nonlinear weak form at a frozen Newton state, differentiate it along the actual returned correction, and check the original equation. It supports matching Tet4 fluid and wall meshes, Tri3 pressure faces, regular-Tet stabilization, nHK/M94, accepted-geometry ALE elasticity, pressure and backflow. Homogeneous fixed slots and conforming interface aliases are supported. Prescribed nonzero nodal values, nonconforming projection and RCR require separate implementations.

## Run

Use Python 3.11 or later and install `requirements.txt`. NumPy is required. SciPy is loaded only with `--assemble`, which independently builds a CSR matrix by differentiating each local basis direction. PETSc is unnecessary at verification runtime.

```sh
python verify.py --bundle INPUTS.npz --capture NEWTON.petsc --settings SETTINGS.json --output PRIVATE_RECEIPT.json --assemble
```

The capture is an uncompressed PETSc binary stream of four big-endian int32/real64 Vec objects in this order: **Newton state**, **KSP `b`**, **actual returned `δ`**, and **DUT operator applied to `δ`**. All four use the same free-row order in unscaled equation coordinates. The KSP right-hand side and the stage must describe the same linearization, before any line search. If compressed or archived, decode and verify the capture against its producer manifest before running the command.

## Canonical input bundle

Use one NumPy NPZ with the following arrays. Build it locally from the original mesh, physical checkpoints and solver row map. Verify their checksums and identity before conversion. All node, cell and root indices are zero-based.

| Array | Shape and contents |
| --- | --- |
| `xyz` | `(N,3)` reference node coordinates, registered across both domains |
| `fluid_tets`, `solid_tets` | `(F,4)` and `(S,4)` full-domain Tet4 connectivity, with each owned cell listed once |
| `pressure_faces`, `pressure_parent` | `(P,3)` exterior fluid triangles and `(P,)` their indices into `fluid_tets` |
| `free_row` | `(N,10)` signed integer root indices or `-1` for inactive/fixed slots |
| `previous` | `(N,10)` accepted predecessor state in physical slot order |
| `fluid_rate`, `solid_displacement`, `solid_acceleration`, `mesh_velocity`, `mesh_acceleration` | Five `(N,3)` accepted predecessor histories on the same nodes |

The ten slots are fluid velocity (3), pressure (1), ALE displacement (3), and solid velocity (3). At a conforming interface node, the fluid velocity and ALE displacement use the corresponding solid velocity root. The verifier applies the ALE displacement lift and removes its interface test row. Use the exact accepted predecessor, accepted step length and starting history for the frozen attempt. Checks on expected counts, node identity, coupled slots and exterior pressure faces guard the conversion. The source manifests must separately establish full original topology, face tags, row identities and time history.

## Settings

Give `SETTINGS.json` three JSON objects with numeric values supplied by the public case and the selected frozen state:

| Object | Required keys |
| --- | --- |
| `physics` | `dt`, `alpha_f`, `alpha_m`, `gamma`, `wall_beta_over_gamma`, `internal_ale_beta_over_gamma`, `density`, `viscosity`, `solid_density`, `solid_young`, `solid_poisson`, `mesh_young`, `mesh_poisson`, `pressure`, `backflow` |
| `protocol` | `residual_atol`, `residual_rtol`, `linear_atol`, `linear_rtol`, `action_atol`, `action_rtol`, `rhs_sign` |
| `expected_counts` | `points`, `fluid_tets`, `solid_tets`, `pressure_faces`, `free_rows` independently known for the intended mesh and constraints |

Set `rhs_sign` to `+1` if the exported right-hand side equals the nonlinear residual as defined here, or `-1` if it is its negative. The residual diagnostic is `R − rhs_sign × b`. Per-row tolerance is `residual_atol + residual_rtol × Σ|local weak-form contribution|`. The independent linear gate is `‖Jδ − b‖₂ ≤ max(linear_atol, linear_rtol × ‖b‖₂)`. The independent directional derivative and optional CSR are computed with complex-step differentiation of the same weak form. `independent_passed` records the outcome of the independent checks. A successful command also requires the fourth vector to agree with the independent direction within `max(action_atol, action_rtol × ‖Jδ‖₂)`. The verifier reports a nondifferentiable pressure-face state when there is exactly tangential nonzero transport in an enabled backflow term.

## Submission boundary

For the optional wall audit, append `--cofactor-wall`. This requires NumPy long double with more than 52 explicit mantissa bits. The wall reference gradients, velocity and displacement lifts, mass coefficient, inertia and M94 stress use extended precision. Subtracting a common displacement before taking the gradient removes the rigid translation. Cofactors retain the complex-step perturbation without a LAPACK downcast. The receipt identifies the mode as `wall_arithmetic=cofactor_longdouble`. Fluid, ALE, pressure faces, global storage and acceptance limits stay unchanged. The existing Python `extended_wall=True` comparison uses a different four-node gradient with an FP64 constitutive calculation. These two audits are mutually exclusive.

Run `python test_verify.py` to check CLI acceptance with a manufactured weak form and a deliberately changed fourth vector. Both cases use synthetic inputs generated in a temporary directory. Keep runtime bundles, captures, native archive adapters and generated receipts outside the repository. A receipt can contain artifact hashes, row identities and values derived from its input.
