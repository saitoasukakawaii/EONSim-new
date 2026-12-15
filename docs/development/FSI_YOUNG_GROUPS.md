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

This first basis is replicated configuration metadata (max 4096 groups,
100000 mapped cells); derivative vectors and local contributions are
distributed. It is not a fully distributed millions-of-cell parameter input.
Use joined cell IDs, not raw separate Gmsh IDs. Weak-form CSV export that
assumes one E is rejected for heterogeneous inputs. The existing frozen
stage evaluator varies fallback E only, with group values held fixed.
