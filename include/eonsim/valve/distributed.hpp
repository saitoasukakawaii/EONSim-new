#pragma once
#include "eonsim/valve/solve.hpp"
#include <mpi.h>

namespace eonsim::valve {

struct ParallelStats {
    int owned=0, global=0, local_nodes=0, linear_iterations=0, graph_builds=0, frames=0;
    double worst_linear_relative_residual=0;
};

using Monitor=std::function<void(int,double,const Diagnostics&)>;

// Collective on comm. Rank zero receives diagnostics every accepted interval.
// Only an explicit frame request gathers the global geometry and state, every
// stride intervals and at the final time. Options prefix: -valve_.
ParallelStats solve_distributed(MPI_Comm comm,const Parameters& p,int steps,
                                const Observer& output={},int stride=1,const Monitor& monitor={});

} // namespace eonsim::valve
