# MOPT-27: planar tangent-constrained coordinate PDE (candidate)

The existing CAD-side constrained relocation supports true OCC curved-face
projection. The new native solver deliberately addresses a smaller
linear-constraint problem: a single complete coplanar exterior physical
patch on a Tet4 mesh.

    mpiexec -n 2 eonsim-meshopt --input mesh.msh --output moved.msh \
      --report report.json --method elliptic-tensor --slide-tag 3 \
      --metric-file metric.eonmetric --weight-power 0 --partition-dir new-parts

Root identifies the selected exterior Tri3 patch by physical tag, checks
coplanarity and nonmanifold edges, and locks all perimeter, multi-tag and
multi-material junction vertices. A node strictly inside the patch must
also have a single cyclic vertex link. Stable imported IDs distribute only
the local constraint modes to each partition (including ghosts); only
root needs the complete topology. The root-based setup uses bounded MPI
integer counts and is not a distributed CAD query.

Construct an orthogonal frame B=[t1,t2,n], with n the plane normal.
The scalar-times-identity diffusion matrix is invariant under this
constant component rotation. Assemble the frozen-source Galerkin
equations K delta = -K x in that basis. Constrain all three displacement
components at fixed nodes and the normal component at sliding nodes to
zero before PETSc solves. Interior same-material nodes remain free.
The conductivity may be a constant SPD tensor or a source-bound cell
metric deck. One frozen linear solve is followed by bounded damping.

Accept only candidates preserving fixed coordinates, normal displacement,
selected triangle orientation, per-material volume, positive Tet4
geometry along the whole straight path, minimum/mean physical quality,
the relative volume floor and nonincreasing normalized diffusion energy.
No accepted candidate is published on a failed input or numerical solve.
A stationary or quality-stalled result is a diagnostic, not a proof of
successful adaptation. Report the selected physical tag and the number
of eligible sliding nodes, not a fabricated moved-node count.

The independent rotated planar manufactured test derives an exact
centered coordinate from the SPD pullback of identity conductivity,
checks serial/two-rank agreement, fixed vertices, zero normal motion,
quality and volume, and rejects nonplanar, absent, feature-only and
material-junction-only tags. The legacy fixed-boundary method is unchanged.

Limitations: no arbitrary curved CAD projection inside PETSc, no curve
sliding, no moving FSI material interface, no global collision
certification or mixed/high-order PDE assembly. Curved CAD needs a
nonlinear constraint/retraction algorithm and independent geometry
qualification. Do not select an entire curved vessel wall by physical tag.
