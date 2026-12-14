# MOPT-29: native mixed Tet4/Prism6 elliptic optimization candidate

The new C++ library entry is `meshopt::optimize_mixed` in
`eonsim/meshopt_mixed.hpp`. It operates on an already validated
conforming general3d Tet4/Prism6 partition and uses the existing
native PETSc field layout and LinearSystem. Both cell families must
exist globally; no conversion of the prism into three tetrahedra.

For each physical coordinate, assemble the frozen source Galerkin
operator with the actual element basis and physical gradients:
K_ab = integral(w grad(N_a)^T D grad(N_b) dX).
The optional constant SPD metric or locally ordered per-cell tensor
is explicit, and w=(mean cell volume/source cell volume)^weight_power.
The local vector system solves K delta = -K x. Exterior nodes and all
material-junction vertices have zero displacement. A single frozen
solve is followed by bounded damping. Constant conductivity on an
affine coordinate field is stationary and must not be reported as
resolved adaptation.

Use the existing whole-reference-cell interval geometry certificate.
For Prism6, compute the determinant's exact-in-reference polynomial
minimum at the three triangle corners and extrusion stationary points;
check integrated volume against quadrature. Its dimensionless quality is
min(det J)/(max tangential edge length squared * max lift length).
Tet4 uses mean ratio. Check each original cell's relative volume and
minimum determinant floors, all three prism lift lengths, global
per-material/per-family minimum and mean quality, regional volume,
frozen energy descent and exact fixed vertices. No claim of a
space-time prism Jacobian certificate or collision proof.

The MPI regression constructs a two-layer prism stack with a Tet4 cap
and noncontiguous imported IDs. Perturb the middle and top internal
section centers to (.35,.46,1) and (.42,.48,2). At the reference center
of each cell, form A=J_source J_centered_target^-1 and use D=A A^T/det(A)
with weight_power=0. An independent dense two-free-node calculation
using analytic reference gradients and four-point Duffy integration
gives the physical expected coordinates:
(.46811196478037387,.49129337829271247,1) and
(.5137677345285628,.503865353599096,2).
The test requires full nonzero motion, both cell-family quality minima
to improve, regional volume 7/3, energy descent, fixed coordinates,
layer bounds and the analytic coordinate comparison in 1 and 2 ranks.
It also tests stationary identity conductivity, infeasible quality
floor and collective invalid-SPD rejection.

The current candidate is a native library API, not a new CLI or
fully integrated EONMesh mixed workflow. It does not support tagged
internal surface records in read_gmsh3d, arbitrary hybrid topologies,
nonlinear mixed TMOP, coupled mixed FSI, conservative state transfer
or production performance qualification. Dedicated PETSc CI and
upstream integration must pass before release.
