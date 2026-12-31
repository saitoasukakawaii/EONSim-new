#pragma once
#include <mpi.h>
#include <vector>

namespace eonsim::flow3d {
struct Entry { int row,col; double value; };
struct Term { int row; double value; };
struct Update {
    std::vector<double> values; ///< Same order and multiplicity as requested.
    int iterations;
    double residual; ///< Global unscaled Euclidean norm of b - Ax.
};

/// Collective on comm. Sum overlapping element contributions by zero-based
/// global row and solve a nonsingular system (pressure gauge already fixed).
/// Inputs, including requested IDs, may be empty on any rank. n and the
/// absolute residual tolerance must agree on all ranks. Throws on failure.
Update distributed_solve(MPI_Comm comm,int n,const std::vector<Entry>& matrix,
                         const std::vector<Term>& rhs,const std::vector<int>& requested,
                         double tolerance);

/// Euclidean norm after summing duplicate terms on their owning ranks.
double assembled_norm(MPI_Comm comm,int n,const std::vector<Term>& rhs);
} // namespace eonsim::flow3d
