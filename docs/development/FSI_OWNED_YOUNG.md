# Native rank-local Young material input (EOPT-94a)

`solve_fsi_with_owned_young(comm, mesh, config, field)` accepts one positive Young modulus for each locally owned solid Tet4 cell, identified by stable joined-mesh ID. Ranks with no solid cells pass an empty vector. Entries need not be sorted. Duplicate/missing/non-solid/nonowned IDs and nonfinite or nonpositive values are rejected collectively before nonlinear assembly. The caller must use a valid existing partition (each cell has one owner).

The native residual, assembled tangent, cached and uncached matrix-free actions use the shared per-cell material selector. Replicated `young_groups` are mutually exclusive with this input. No YAML format is added; this is a programmatic primal-only API. The existing derivative observer entry points are separate and must not be used to claim derivatives of this field. Weak-form export assuming a scalar E is rejected.

The accepted-state checkpoint signature includes the previous native physics signature plus exact local stable IDs and coefficient values in mesh order. Input row reordering does not change the signature. Changed material values on any rank reject native restart collectively. This is not partition-independent restart: native checkpoint shards still require the original mesh partition.

This removes the replicated material-coefficient configuration from the primal path, not from the existing parameter-column derivative path. Distributed residual parameter actions, their reverse scatter, endpoint parameter layout, optimization adapter and multi-node scaling are separate milestones. No change to the existing homogeneous and group solver signatures.
