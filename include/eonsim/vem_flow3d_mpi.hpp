#pragma once
#include <mpi.h>
#include <functional>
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

/// Rank-local linear action. Input follows requested, including repeated IDs.
/// Return additive global rows. The callback must not issue MPI collectives.
using Action=std::function<std::vector<Term>(const std::vector<double>&)>;

/// Collective GMRES with distributed_solve's ownership and tolerance contract.
/// All ranks supply an action, even on an empty partition. If any rank supplies
/// scale, positive contributions must cover all rows. Use D A D with
/// D_i = 1/sqrt(sum(scale_i)), or identity if all scale lists are empty.
Update matrix_free_solve(MPI_Comm comm,int n,const Action& action,
                         const std::vector<Term>& rhs,const std::vector<int>& requested,
                         const std::vector<Term>& scale,double tolerance);

/// Euclidean norm after summing duplicate terms on their owning ranks.
double assembled_norm(MPI_Comm comm,int n,const std::vector<Term>& rhs);
} // namespace eonsim::flow3d
