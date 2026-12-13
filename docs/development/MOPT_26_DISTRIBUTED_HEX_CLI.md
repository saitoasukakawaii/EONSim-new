# MOPT-26: distributed native high-order geometry CLI

Extend the MOPT-23 distributed Q2/Q3 Hex TMOP library to
`eonsim-meshopt-hex`. The default serial CLI and EONHEX 1 format
remain compatible. The JSON report now includes the actual MPI rank count.

Example on a shared filesystem with a compatible PETSc/MPI build:

    mpiexec -n 2 eonsim-meshopt-hex --topology strip.msh --degree 3 \
        --geometry-in geometry.eonhex --partition-dir new-parts \
        --matrix-free 1 --output new-result

The input must be a complete conforming Hex8 topology and, when provided,
a matching EONHEX sidecar. Only rank zero reads and certifies the complete
geometry and prepares fresh partitions with the requested degree. The
partition and output (including temporary output) paths must be new and
disjoint; rank count may not exceed the cell count. Local partitions contain
the existing exact high-order entity identities. The CLI gathers local stable
IDs, rejects duplicate or missing owners and unknown IDs, and scatters
coordinates to owners and ghosts. The library solves on local partition
spaces with the existing PETSc form graph, quality guards and boundary locks.

After the collective solve, root reconstructs the serial geometry from
unique owner records and checks all returned ghost coordinates exactly.
The existing writer independently re-certifies the complete curved mesh and
performs an exact native-format round trip before publication. Local
read/packing/identity/export errors are communicated collectively before
the next MPI operation. No failed candidate publishes an output bundle.
Partition artifacts may remain after a failed solve for diagnosis.
`--initialize-only` is deliberately serial; prepare curved input with a
serial initialization before an MPI run.

This is a root-based offline geometry exchange, not a distributed file
format. Root memory and MPI int-count bounds limit scalability; no full
global geometry is replicated on every solve rank. This does not change
the monolithic FSI geometry model or certify production scalability.

The new CTest `meshopt_hex_transport_mpi2` constructs its own multi-material
four-cell Hex8 fixture with noncontiguous IDs. It compares serial and
two-rank Q2/Q3 solutions (assembled and exact-action paths), checks exterior
and material-interface coordinates, stable IDs, connectivity, volume and
energy, serial readback, and collective rejection without output publication.
The old serial transport contract remains registered. A dedicated push
workflow builds the actual PETSc backend and runs both tests, retaining
raw CTest/build evidence. CI and independent production qualification are
required before merge; no accepted large FSI baseline is rerun.
