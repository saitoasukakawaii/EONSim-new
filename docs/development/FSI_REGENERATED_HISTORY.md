# Regenerated history actions

The opt-in solve_fsi_history_recomputed_actions observer is a third backend of
the same accepted-history contribution generator. It discovers sparse input
and output indices once at the frozen stage (a set, not an entry-value list),
then regenerates analytic element/time-map/RCR contributions for each
MatMult/MatMultTranspose. The result is scattered back additively. The frozen
physical state, small parameter columns, communication indices, local
workspaces and assembled frozen P still reside in memory. There is no
persistent history coefficient matrix; local_entries is zero. Plan bytes
exclude PETSc internals and frozen state. This is on-demand analytic/forward-AD
kernel contraction, not a reverse-mode AD implementation. The existing
assembled and stored-local paths remain available for cross-checking.
No change to the default primal solve. All regenerated callbacks are local
until collective failure agreement, then reverse scatter.
