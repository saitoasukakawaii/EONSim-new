# MOPT-17: native curved Hex geometry transport

Stacked on MOPT-01–15 core PR #140 at cc7cf4ff; this does not change the
existing Tet4 CLI or the FSI solver. The independent executable
eonsim-meshopt-hex provides serial Q2/Q3 geometry transport and optimization
using the shared NonlinearSystem and existing conforming tensor entity keys.

Example (requires a complete Hex8 corner mesh with Quad4 physical exterior):

    eonsim-meshopt-hex --topology cube.msh --degree 3 --initialize-only --output initial
    eonsim-meshopt-hex --topology initial/topology.msh --degree 3 \
        --geometry-in initial/geometry.eonhex --matrix-free 1 --output optimized

Output is a new directory containing topology.msh (the unchanged corner
topology), geometry.eonhex, and report.json. EONHEX 1 is a deterministic
ASCII native coordinate sidecar, not Gmsh's high-order MSH encoding. The
corner topology and its exact native Qp identity/order are authoritative:

    EONHEX 1
    degree 2
    nodes N
    id dim interior_cell vertex_ids[8] reduced_weights[8] x y z
    ... (N rows, native entity order)
    cells C
    source_cell_id physical_tag tensor_entity_ids[(p+1)^3]
    ... (C rows, native cell order)
    faces F
    source_face_id physical_tag face_entity_ids[(p+1)^2]
    ... (F rows, native face order)
    end

All IDs, keys, labels and ordered connectivity must match the native space.
The input geometry coordinates may be genuinely curved; they are not
regenerated from the corner topology. Read and write certify the Jacobian
on every closed reference cube, and never publish partial output. The
optimizer locks exterior and cross-material nodes. This transport does
not certify global injectivity or implement standard Gmsh high-order
ordering, curved geometry FSI, CAD sliding or distributed high-order solve.

CTest meshopt_hex_transport exercises initialization, perturbation, real
optimization, identity, second readback, fixed boundaries and corrupted
record rejection for Q2 and Q3. Source candidate only; compilation and
numerical qualification remain open. Keep the stacked branch separate
until PR #140 completes; retarget after upstream merge.
