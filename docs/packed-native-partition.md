# Native packed Tet4 partitions (MESH-40)

The `-partition DIRECTORY` reader now optionally accepts a collectively
written EONMesh `partition.h5` plus native `manifest.yaml`. The packed
schema contains int64 schema=[1,ranks], /data/<native field> and
/offsets/<native field> (rank-concatenated 1D arrays with int64 offsets).
Each rank independently opens the completed file and reads only its own
hyperslabs. This avoids a global mesh gather and an extra METIS prepare.
It is intentionally independent HDF5 read I/O, not a collective MPI read
inside the existing synchronized rank-local input stage. The producer
uses actual collective MPI-HDF5 writes and readback.

All usual native v2 shape, ownership, tag and CSR checks are retained;
packed slices additionally check exact numeric storage types and offset
extents. Reject ambiguous rank-file/packed layouts and non-Tet4 packed
metadata. Legacy rank_*.h5 and higher-order preparation stay unchanged.
Packed meshes have a separate layout fingerprint; do not reuse an old
native checkpoint signature. Initial qualification covers conforming
elastic FSI Tet4; native neutral restart integration remains separate.
