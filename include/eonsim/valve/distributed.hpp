#pragma once
#include "eonsim/valve/solve.hpp"
#include <mpi.h>

namespace eonsim::valve {

struct ParallelStats {
    int owned=0, global=0, local_nodes=0, linear_iterations=0, graph_builds=0;
    double worst_linear_relative_residual=0;
};

// Collective on comm. The callback runs once on rank 0 after each accepted
// output interval with the global geometry and state. Other ranks keep their
// volume partitions and shared shell halo only. Options prefix: -valve_.
ParallelStats solve_distributed(MPI_Comm comm,const Parameters& p,int steps,
                                const Observer& output={});

} // namespace eonsim::valve
