# MOPT-33F/G: native PETSc velocity KKT reference backend

`eonsim-meshopt-kkt INPUT NEW_OUTPUT_DIRECTORY [--unscaled]` solves the
algebraic mass-minimal correction with equality constraints

    [ M  C^T ] [ delta  ] = [ 0 ]
    [ C   0  ] [ lambda ]   [ h ]

The producer is responsible for supplying a symmetric positive definite
consistent mass matrix and physically meaningful constraints. The reader
checks finite entries, exact symmetry and positive diagonal; it does not
certify SPD for arbitrary uploaded matrices. The default preconditioner is
a symmetric congruence scaling with mass diagonal and approximate Schur
diagonal diag(C diag(M)^(-1) C^T). PETSc MINRES with PCNONE solves the
scaled operator. The unscaled mode is an explicit comparison, not a fallback.
No multiplier-block regularization is introduced. A dependent constraint
row is permitted; inconsistent equality systems must fail the independent
original equation audit, even if the iterative solver reports convergence.

Version 1 plain ASCII deck: first line `EONKKT 1 n m nnzM nnzC`; then
nnzM lines of zero-based row column value (full symmetric M), nnzC lines
of zero-based row column value for C, and m RHS values. COO entries in
each block must be strictly sorted by (row,column), unique, finite, and
nonzero. n,m must be positive; total DOFs <=350000, each block <=5000000
entries. Both mass triangles are required. The output directory must not
exist; a successful run atomically publishes report.json with correction,
multipliers, original residual maxima, iterations, ranks and scaling mode.

MPI: root reads the bounded deck, broadcasts it, each rank preallocates
and inserts its owned AIJ rows. The solve itself is distributed, but the
input and solution are replicated. This is not a partitioned cross-mass
assembler, scalable mesh transport, or native FSI restart guarantee.
Original KKT feasibility and stationarity are recomputed from the unscaled
entries and gathered solution, with separate per-block roundoff bounds.
The Python EONMesh reference backend remains unchanged pending parity and
transport integration. No actual FSI continuation is claimed.

CTest meshopt_velocity_kkt exercises one/two ranks, redundant constraints,
a 1500-velocity-DOF scaled system, unscaled comparison, and rejection
of infeasible or malformed input; independently recomputes raw equations.
