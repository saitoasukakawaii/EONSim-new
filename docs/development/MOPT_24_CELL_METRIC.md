# MOPT-24: source-bound cell metric transport (candidate)

Use existing per-cell SPD APIs in the Tet4 metric graph, Huang MMPDE and
TMOP-Tet4. EONMETRIC 1 is an ASCII geometry-bound input deck:

    EONMETRIC 1
    nodes N
    node_id x y z
    ...
    cells C
    cell_id physical_tag vertex_id[4] M[9]
    ...
    end

Coordinates must reproduce the original mesh exactly, cell vertex sets
and physical labels must match, and every cell and node must appear once.
M is row-major symmetric positive definite. Record order is arbitrary.
Root validates once and scatters only owned-cell tensors by imported cell
ID (no globally replicated metric in the solve). Use the new option:

    mpiexec -n 2 eonsim-meshopt --input mesh.msh --output optimized.msh \
      --report report.json --method mmpde --metric-file metric.eonmetric \
      --partition-dir new-parts

Do not combine with constant metric flags. The metric is frozen over
optimization and intended for r-adaptation, not solution transfer or
certified PDE error. New CTest meshopt_cell_metric independently computes
the nonuniform graph centroid, checks serial/two-rank equivalence and
MMPDE descent, and rejects altered coordinates, cell IDs, vertex IDs and
indefinite tensors collectively. Core and EONMesh producer qualification
remain pending.
