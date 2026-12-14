# Conforming elastic FSI neutral-state import (MESH-35/36)
`-fsi_transfer_export -checkpoint DIR` adds a mesh-independent physics
identity to an accepted v3 checkpoint, encoded in two exactly representable
32-bit limbs. Existing native signatures and restore semantics are unchanged.
`-fsi_import_state DIR` reads an explicit EONMesh transfer v1 manifest and
rank-local HDF5 physical/history fields ordered on the target native partition.
The reader compares native IDs, coordinates, local connectivity, ownership,
cell and exterior face tags and the original physics identity. It rebuilds
reduced endpoint representatives on the native target layout, not from old
reduced indices; lifted mesh-interface displacement is not a velocity DOF.
Prescribed slots, conforming traces, positive deformed Tet4 and owner/ghost
fields are checked before advancing the clock. Native checkpoints written
after successful subsequent steps have new native signatures.

Initial scope: conforming dual-domain elastic Tet4, no RCR, no projection
constraints, no event-reset history, unchanged physical parameters and time
schedule. Supports BE and ordinary ready BDF2/generalized-alpha histories
subject to actual tests. No arbitrary nonnested remap, conserved discrete
momentum/energy or native restart equivalence on a different mesh claimed.
