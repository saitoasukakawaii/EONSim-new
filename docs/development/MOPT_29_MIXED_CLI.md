# MOPT-29: native mixed elliptic optimizer CLI

Install `eonsim-meshopt-mixed` with the other native mesh tools. Example:

    mpiexec -n 2 eonsim-meshopt-mixed --input hybrid.msh --output new-result \
      --metric-file metric.eonmetric --weight-power 0 --partition-dir new-parts

The input is a conforming first-order, face-connected Tet4/Prism6 mesh
with tagged exterior Tri3/Quad4 faces, in the native Gmsh import contract.
Do not include tagged internal interface triangles in the input. The
native topology/physical names/IDs are retained; geometrical entity tags
are normalized to physical tags in the ASCII MSH2.2 output. The new
directory contains optimized.msh and report.json, published only after
native reimport and identity checks. Output and staging paths must be
new and disjoint from the partition directory. Serial forbids the MPI
partition option. Native PETSc partition/assembly remains distributed;
root collects owned+ghost coordinates and verifies exactly one owner
and exact ghost coordinate agreement before output. Root I/O and bounded
MPI integer counts remain scalability limits.

The common metric reader now supports two explicit source-bound versions.
EONMETRIC 1 is unchanged for the legacy Tet4 path. EONMETRIC 2 is required
for general3d mixed Tet4/Prism6; a cell row carries an explicit width:

    EONMETRIC 2
    nodes N
    node_id x y z
    ...
    cells C
    cell_id physical_tag vertices vertex_ids[vertices] D[9]
    ...
    end

Every stable cell/node ID, source coordinate, vertex set and physical tag
must agree with the input; D is row-major SPD. Root scatters only owned
cell tensors. The constant diagonal flags are mutually exclusive with
the deck. Existing mixed solver controls protect both cell families,
regional volume, cell volume/Jacobian floors and prism lift lengths.
The receipt includes family/material metrics, normalized energy, step
fraction and actual rank count. Stationary/stalled are diagnostics, not
claims of resolved adaptation.

The dedicated CI runs the independent oblique-free-node mixed fixture
through the actual CLI on 1/2 ranks, checks reference coordinates, stable
IDs/labels, volume, nontrivial descent, identity-metric stationary behavior,
and rejection of bad version, coordinate, cell width, material, SPD and
quality floor. It also exercises legacy EONMETRIC 1. This is not yet a
mixed FSI solver, a general CAD constraint or a consistent Tet4 companion
bundle workflow. EONMesh must separately verify those exports and any
field transfer. Production performance is not qualified by these tests.
