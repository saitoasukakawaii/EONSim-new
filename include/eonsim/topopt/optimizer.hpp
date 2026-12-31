#pragma once
#include "eonsim/solid.hpp"

namespace eonsim::topopt {

/// Iteration zero is the feasible uniform initial design. Compliance is in J.
/// max_change is the global infinity norm of the preceding design update.
struct Iteration {
    int iteration;
    double compliance, volume_fraction, max_change;
    bool converged;
};

struct Result {
    SolidResult solid;
    std::vector<Iteration> history;
};

/// Collective on comm. All ranks supply the same static linear solid case
/// with topology_optimization enabled. Returns the equilibrium, densities and
/// gradients at the SAME last evaluated design, including on iteration limit.
/// The history is replicated, cell fields are owned in original mesh order.
Result optimize(MPI_Comm comm, const MeshPartition& mesh, const Config& config);

} // namespace eonsim::topopt
