# Bounded heterogeneous wall material basis
The optional fsi.young_groups sequence maps absolute positive Young moduli to
disjoint sorted lists of stable **joined** Tet4 cell IDs. Unassigned solid
cells use fsi.young. The same cell coefficient is used by the residual,
assembled tangent, cached and uncached matrix-free actions and history
derivatives for all existing solid laws. The scalar E column excludes
overridden cells; history parameter columns append group E derivatives
after the existing RCR parameters. Unit-modulus material residual gives each
exact derivative, with actual test projection. Endpoint maps have no direct
group coefficient dependence. Native checkpoint signature includes the
material groups and exact 64-bit IDs. Invalid/non-solid/missing/duplicate
cells and rank-inconsistent definitions fail before solving. Homogeneous
checkpoint signatures are unchanged.

## Elastic inclusion overrides

Each group can also supply `density` in kg/m³, `poisson` in the open
interval (−1, 0.5) and `material` from `linear`, `neo_hookean` or `stvk`.
An omitted property inherits the corresponding wall value. The group
`value` is still required in Pa. Groups share nodes with the surrounding
solid. This models a bonded inclusion. The common fluid/solid interface
also includes the exposed inclusion faces.

```yaml
fsi:
  young_groups:
    - value: 75000
      density: 1050
      poisson: 0.42
      material: neo_hookean
      cells: [101, 102]
```

These values illustrate the input grammar. Recompute joined IDs after
remeshing. Compare all four overrides across ranks and include them in
restart signatures. Test the same mesh with one property changed at a time.
Exclude density overrides from the global solid-density derivative. The
history API still exposes a group derivative only for Young's modulus.

This first basis is replicated configuration metadata (max 4096 groups,
100000 mapped cells); derivative vectors and local contributions are
distributed. It is not a fully distributed millions-of-cell parameter input.
Use joined cell IDs, not raw separate Gmsh IDs. Weak-form CSV export that
assumes one E is rejected for heterogeneous inputs. The existing frozen
stage evaluator varies fallback E only, with group values held fixed.
