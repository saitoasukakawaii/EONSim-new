#pragma once
#include "eonsim/vem_flow3d.hpp"

namespace eonsim::flow3d {
/// Coordinates are (x-center)/h. Velocity is the H1 projection, component
/// major in (1,X,Y,Z,X²,XY,XZ,Y²,YZ,Z²). Pressure and virtual divergence
/// use (1,X,Y,Z). The latter is not the divergence of the H1 projection.
struct QuadraticProjection {
    Point center{};
    double h=0;
    std::array<double,30> velocity{};
    std::array<double,4> pressure{},divergence{};
    Point velocity_at(Point x) const;
    double pressure_at(Point x) const;
    double divergence_at(Point x) const;
};

struct QuadraticResult : Result {
    /// Same order as local. CellState stores trace samples, pressure and
    /// divergence means, virtual velocity mean and projected center gradient.
    std::vector<QuadraticProjection> projections;
};

/// Collective on identical connected meshes. Steady Stokes only, with
/// convection=false, dt=0 and full prescribed velocity. The body force is
/// sampled at each cell centroid. Uses the full-gradient viscous form,
/// zero-mean P1 pressure and matrix-free GMRES. Step kinetic energy measures
/// the P2 projection. No transient, ALE, wall or reconstruction switches.
QuadraticResult solve_quadratic_stokes(MPI_Comm comm,const Problem& p);

/// Fixed, steady incompressible Navier-Stokes with convection=true.
/// The H1-projected advective form and projected load use degree-five
/// integration. Newton and its backtracking use the condensed saddle system.
QuadraticResult solve_quadratic_navier_stokes(MPI_Comm comm,const Problem& p);
} // namespace eonsim::flow3d
