# Native rank-local Young material input (EOPT-94a)

`solve_fsi_with_owned_young(comm, mesh, config, field)` accepts one positive Young modulus for each locally owned solid Tet4 cell, identified by stable joined-mesh ID. Ranks with no solid cells pass an empty vector. Entries need not be sorted. Duplicate/missing/non-solid/nonowned IDs and nonfinite or nonpositive values are rejected collectively before nonlinear assembly. The caller must use a valid existing partition (each cell has one owner).

The native residual, assembled tangent, cached and uncached matrix-free actions use the shared per-cell material selector. Replicated `young_groups` are mutually exclusive with this input. No YAML format is added; this is a programmatic primal API. A separate material-only derivative observer is described below. Weak-form export assuming a scalar E is rejected.

The accepted-state checkpoint signature includes the previous native physics signature plus exact local stable IDs and coefficient values in mesh order. Input row reordering does not change the signature. Changed material values on any rank reject native restart collectively. This is not partition-independent restart: native checkpoint shards still require the original mesh partition.

No change to the existing homogeneous and group solver signatures.

## Material-only history derivative actions (EOPT-94b/c)

The opt-in `solve_fsi_owned_young_history_actions` exposes the same accepted stage/history and state action as the existing fixed-schedule observer. Its parameter Vec contains one absolute Young modulus per owned solid cell, in local mesh-cell order, concatenated by MPI rank. `owned_young_parameters=true` and `local_parameter_cell_ids` specify this distinct layout. `parameter_names` is empty in this mode; never infer scalar-column indices. The three legacy scalar stage columns are not the material-field parameter operator.

For fixed Poisson ratio, the unit-modulus elastic stress residual gives the exact material partial, with the same reduced test projection as the primal residual. The shared local contribution operator implements forward and transpose through sparse gather and ADD_VALUES reverse scatter. It supports stored-local and regenerated contributions; regenerated mode retains no history derivative entry coefficients. The endpoint map has zero direct material derivative (G_p=0); history-mediated dependence is propagated through the state equation. All other physical coefficients, including any RCR coefficients, are fixed. Same-partition native replay only; no adaptive schedule differentiation, parameter-dependent initial history, or repartitioned parameter Vec compatibility. Actual cross-repository CI must validate the new path.

After MESH-35/36 neutral-state transfer integration: `fsi_import_state` and
`fsi_transfer_export` are rejected for owned Young fields and replicated
Young groups. The configuration-only neutral signature cannot certify
cell-ID-based materials on a different mesh. Derivative observers also reject
neutral imported initial histories, whose parameter dependence is not part of
the current fixed-schedule derivative contract. The same-partition native
checkpoint and explicit material-only stable-ID redistribution are unchanged.
