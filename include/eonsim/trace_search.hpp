#pragma once
/** @file Distributed reference trace search and serialized-support verification. */
#include "eonsim/reference_projection.hpp"
#include <mpi.h>
#include <cstdint>
namespace eonsim {
struct TraceSearchReport {
    std::uint64_t local_master_faces=0,local_slave_faces=0,local_rows=0;
    std::uint64_t candidate_requests=0,remote_requests=0,remote_donors=0;
};
/** Collective. Allgathers only six bounding-box numbers per rank, then exchanges
 * candidate point/face geometry with intersecting ranks by Alltoallv. Searches
 * owned master faces only; never gathers the complete interface on each rank.
 * Checks whole-face compatible coverage, opposite normals and canonical sparse
 * rows against the partition. Required remote donor nodes must already be ghosts.
 * Report counters are global sums except the three explicitly local inventories.
 */
TraceSearchReport validate_distributed_trace(MPI_Comm,const MeshPartition&,
    int slave_tag,int master_tag,double tolerance);
}
