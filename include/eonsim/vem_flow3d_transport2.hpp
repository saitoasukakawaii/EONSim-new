#pragma once

#include "eonsim/vem_flow3d_quadratic.hpp"
#include <functional>

namespace eonsim::flow3d {

/// Quadratic transport on a fixed fan geometry. Pi denotes the H1 projector
/// in Quadratic. All three factors use Pi. Supply density separately.
struct Transport2 {
    /// Integral of (Pi u . grad) Pi v against each projected test.
    /// The self-advection derivative along w is advect(w,u)+advect(u,w).
    Vector advect(const Quadratic& q,const Vector& u,const Vector& v) const;
    /// For fixed velocity u return C(u)^T v in virtual DoF coordinates.
    Vector advect_transpose(const Quadratic& q,const Vector& u,const Vector& v) const;
    /// Integral of a physical body force against each projected test.
    /// Degree-five volume quadrature is exact for cubic force fields.
    Vector load(const Quadratic& q,const std::function<Point(Point)>& force) const;

private:
    Point center{},apex{};
    double h=0,volume=0;
    std::vector<Point> nodes;
    std::vector<std::array<int,3>> triangles;
    std::array<double,400> moments{}; // P2 test x P1 gradient x P2 velocity
    void check(const Quadratic& q) const;
    friend Transport2 transport2(const Element&);
};

/// Build once per geometry and reuse for the residual and Krylov actions.
Transport2 transport2(const Element& e);
} // namespace eonsim::flow3d
