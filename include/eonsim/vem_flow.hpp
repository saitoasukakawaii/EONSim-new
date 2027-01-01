#pragma once
#include "eonsim/vem_flow_element.hpp"
#include "eonsim/vem_mesh.hpp"
#include <map>

namespace eonsim::vem_flow {

struct Triplet { std::size_t row, col; double value; };
/// Solve the reduced Newton system [A, -B^T; -B, 0] dx = -R.
/// Zero-based entries may repeat and must be summed. Return n finite values.
using LinearSolve = std::function<Vector(std::size_t, const std::vector<Triplet>&, const Vector&)>;

struct Problem {
    VemMesh mesh;
    double density=1, viscosity=1; ///< rho and dynamic viscosity, both positive
    bool convection=true; ///< false selects Stokes
    Field boundary; ///< prescribed velocity at all boundary vertices and edge midpoints
    Field force; ///< time-independent force per unit volume, default zero
    Field initial; ///< samples of a solenoidal initial field, internal moments zero, default rest
    double dt=0; ///< positive fixed backward Euler step, or zero for steady flow
    std::size_t steps=1, max_iterations=20;
    double tolerance=1e-10; ///< absolute limit on both free residual 2-norm and divergence L2 norm
};

struct Result {
    std::vector<VemPoint> velocity; ///< vertex velocities in mesh order
    std::map<VemEdge,VemPoint> midpoints; ///< edge midpoint velocities by sorted endpoint IDs
    std::vector<VemPoint> moments; ///< two internal velocity DoFs per cell
    std::vector<std::array<double,3>> pressure; ///< cell P1 coefficients as in Element, global mean zero
    Vector divergence; ///< cellwise L2 norm of div u_h, not div of the L2 projection
    std::size_t dofs=0, iterations=0; ///< total before constraints and cumulative Newton updates
    double residual=0, divergence_l2=0; ///< final true residual and global L2 norm of div u_h
};

/// Serial fixed-mesh solve. A steady problem takes one step. Transient problems
/// impose boundary values at t>0. Throws on incompatible net flux or failed solve.
Result solve(const Problem& problem, const LinearSolve& linear);

} // namespace eonsim::vem_flow
