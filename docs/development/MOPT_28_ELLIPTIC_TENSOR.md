# MOPT-28: frozen-reference anisotropic coordinate diffusion

The new static Tet4 method `elliptic-tensor` solves
`div_X(w D grad_X x_i)=0` for each coordinate on the accepted source
mesh. D is a constant or source-bound cell SPD tensor, and
w=(mean volume / source cell volume)^weight_power. Geometry, coefficients
and constraints are frozen during this solve. It is a Galerkin PDE, not the
directional edge graph used by metric-graph and not a nonlinear inverse map.
The operator is assembled using the existing distributed PETSc field layout.
The quadratic energy is evaluated in normalized coordinates and must not
increase on accepted trials. Physical cell orientation, relative volume,
minimum and mean quality and fixed external/material nodes remain guarded.
The frozen operator can be reused for subsequent constrained solves.
A uniform constant coefficient on an affine source may have no motion;
this is a valid stationary result, not proof of adaptation.

Example:

    mpiexec -n 2 eonsim-meshopt --input mesh.msh --output optimized.msh \
      --report result.json --method elliptic-tensor --metric-file metric.eonmetric \
      --weight-power 0 --iterations 3 --partition-dir new-parts

The manufactured contract constructs the pullback of an identity tensor
from a known regular target mesh, derives the exact free interior coordinate
without using production assembly, compares 1/2 ranks, and checks descent,
quality and fixed boundaries. This is not yet a curved/high-order PDE,
nonlinear multigrid, or a new FSI coupling model. The metric deck producer
and production validation are separate gates.
