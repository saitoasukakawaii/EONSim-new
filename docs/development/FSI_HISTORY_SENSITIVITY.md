# Elastic FSI accepted-history derivatives (reference API)

For the opt-in `solve_fsi_history_linearized`, each accepted step exposes
R(q,H,p)=0 and H_next=G(q,H,p), together with R_H, R_p, G_q, G_H, G_p.
The augmented history includes all nodal physical slots, wall displacement,
generalized-alpha rates and older BDF2 states, plus per-outlet RCR capacitor,
older and rate. No derivatives of time-step selection/rejection or parameter-
dependent initial data are implied. A constant base pressure is required;
restart segments are allowed with matching native checkpoint signatures.
Current physical residual, accepted mesh elasticity, time coefficients,
stabilization and interface trial/test maps are differentiated, including
RCR stage elimination. The state shell contracts the local exact tangent
on demand with independent test/trial stencils (including transpose);
it does not read the assembled reference J. Element tangents are temporary.
The optional reference observer still assembles J and history matrices for
small-system audit, not production scalable storage or a matrix-free PC.
Default solve_fsi has no new observer allocations.
