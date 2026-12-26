#pragma once

#include "eonsim/topopt/density.hpp"
#include <mpi.h>
#include <cstddef>
#include <vector>

namespace eonsim::topopt {

/// Fixed spatial exchange for a density filter. Constructor, expand and reduce
/// are collective on the borrowed communicator, including ranks with no design
/// cells. Rebuild after changing the partition, cell geometry, masks or radius.
class Halo {
public:
    Halo(MPI_Comm comm, const std::vector<Cell>& owned, double radius);

    /// Owned cells in input order followed by candidate design neighbors.
    const std::vector<Cell>& cells() const { return cells_; }

    /// E x copies the owner values to every local occurrence.
    std::vector<double> expand(const std::vector<double>& owned) const;

    /// E^T y adds all contributions to their owners. Apply after
    /// DensityFilter::pullback so that each physical row is counted once.
    std::vector<double> reduce(const std::vector<double>& all) const;

private:
    MPI_Comm comm_;
    std::size_t owned_;
    std::vector<Cell> cells_;
    std::vector<std::size_t> exports_;
    std::vector<int> send_, recv_, send_start_, recv_start_;
};

} // namespace eonsim::topopt
