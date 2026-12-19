# MOPT-23: distributed Q2/Q3 curved geometry optimization

Candidate extends the existing Hex optimizer to its already available
ScalarHexSpace owner/ghost numbering. The distributed form graph
preallocates all component couplings, including remotely contributed rows.
Only local Hex cells contribute to the residual and exact Matrix-free Jv;
the existing nonlinear solver still assembles a preconditioning matrix.

Check ghost geometry against its owner before solving. Route incident
material ranges to the entity owner (only shared entity records), then
synchronize the final lock mask. Exterior and true material interfaces are
fixed; artificial partition cuts are not fixed. Target density, energy,
quality, acceptance decisions and coordinate scale use global reductions.
Local certification rejection is agreed collectively before any subsequent
collective. Existing positive-Jacobian certificate remains mandatory.

New two-rank contract uses actual partition files and high-order entity
identities for Q2/Q3, single/multiple regions, assembled/exact action
paths, serial comparison and inconsistent ghost rejection. The native
EONHEX/Gmsh command-line transport remains serial; this is an MPI library
implementation. Actual compile, MPI tests and large-mesh performance
qualification are pending.
