#pragma once

#include "eonsim/vem_flow3d_element.hpp"
#include <cstddef>

namespace eonsim::flow3d {

/// Conforming P2 face traces and P1 virtual divergence. Coordinates X,Y,Z
/// are relative to the cell centroid and scaled by h. All arrays row-major.
struct Quadratic {
    std::size_t nv=0; ///< 3*nodes.size()+3 velocity DoFs
    double volume=0,h=0;
    Point center{};
    /// Original Element nodes, then one midpoint per undirected triangle
    /// edge. edges[j] indexes the two original nodes for midpoint j.
    std::vector<Point> nodes;
    std::vector<std::array<int,2>> edges;

    /// xyz at each node, then (h/volume) times the three integrals of
    /// X,Y,Z times div u. Pressure coefficients multiply (1,X,Y,Z).
    Vector B; ///< 4 x nv, integrals of pressure basis times div u
    Vector pressure_mass; ///< 4 x 4, integrals of pressure basis products
    Vector mean; ///< 3 x nv, cell mean of the virtual field
    /// H1 projection, 30 x nv, component-major, 1 X Y Z X² XY XZ Y² YZ Z².
    Vector projection;

    /// Unit-viscosity full-gradient form, without pressure. Uses factored
    /// polynomial consistency and kernel stabilization, no dense nv x nv block.
    Vector apply(const Vector& u) const;
    /// Unit-density mass of the H1-projected fields with stabilization on
    /// their virtual remainder. Exact on pairs of vector polynomials in P2.
    Vector mass(const Vector& u) const;
    /// Unit-viscosity stress form 2 (epsilon(u),epsilon(v)). Rigid motions
    /// are null modes. Includes the three internal test rows for recovery.
    Vector strain(const Vector& u) const;
    /// Evaluate the H1 projection of u at a physical point.
    Point value(const Vector& u,Point x) const;

private:
    enum class Form { Gradient, Mass, Strain };
    Vector action(const Vector& u,Form form) const;
    Vector samples; // Scalar trace samples followed by the 3 x 30 interior map.
    std::array<double,100> gram{}; // Scalar gradient Gram matrix.
    std::array<double,100> mass_gram{}; // Products up to degree four.
    Vector stress; // 24 x nv traction and volume moments after orthonormalization.
    friend struct MeshTransport2;
    friend Quadratic quadratic(const Element&);
};

/// Reuse a validated cell's oriented face fans. Rebuild on mesh motion.
Quadratic quadratic(const Element& e);
} // namespace eonsim::flow3d
