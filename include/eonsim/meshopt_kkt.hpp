#pragma once
#include <petscksp.h>
#include <istream>
#include <vector>

namespace eonsim::meshopt {

/// Canonical zero-based COO, strictly increasing (row,column) pairs.
struct KktCoo {
    std::vector<PetscInt> row, column;
    std::vector<double> value;
};
struct VelocityKktProblem {
    PetscInt velocity_dofs=0, constraints=0;
    KktCoo mass, constraint;
    std::vector<double> rhs;
};
struct VelocityKktResult {
    std::vector<double> correction, multipliers;
    PetscInt iterations=0;
    double stationarity_max=0., feasibility_max=0.;
};

/// The producer must supply a symmetric positive definite mass matrix.
/// Strict syntax, finite data, symmetry and positive diagonals are validated.
VelocityKktProblem read_velocity_kkt(std::istream& input);

/// Collective reference transport: rank zero owns input; all ranks receive
/// the bounded deck, assemble owned AIJ rows, and solve a distributed MINRES
/// system. The original zero multiplier block is unchanged. Returns a
/// replicated audited solution; no distributed remap search is implied.
VelocityKktResult solve_velocity_kkt(MPI_Comm comm,
    VelocityKktProblem root_problem, bool schur_diagonal_scaling=true);

} // namespace eonsim::meshopt
