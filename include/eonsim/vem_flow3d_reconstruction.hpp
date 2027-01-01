#pragma once
#include "eonsim/vem_flow3d_element.hpp"
#include <functional>

namespace eonsim::flow3d {
/// Local H(div) lifting of the virtual velocity on an oriented tetrahedral
/// fan. Each affine field is ordered apex, triangle[0], triangle[1], triangle[2].
/// The interior face fluxes are eliminated locally, with no new global DoFs.
struct Reconstruction {
    using Tet=std::array<Point,4>;
    std::vector<std::array<int,3>> triangles;
    Point apex{};

    /// Reproduce the P1 boundary normal trace and the cell's constant divergence.
    std::vector<Tet> apply(const Vector& u) const;
    /// Integral of f against each lifted basis function, exact for quadratic f.
    Vector load(const std::function<Point(Point)>& force) const;
    /// Accumulate (curl(Pi^grad u) x R(v), R(test)) without the density.
    void rotate(const Vector& u,const Vector& v,Vector& out) const;
    /// Append the derivative of rotate(u,u) along du.
    void tangent(const Vector& u,const Vector& du,Vector& out) const;
private:
    std::size_t n=0;
    std::vector<Tet> points;
    Vector volumes,curl,basis; // basis[(12*tet+3*vertex+component)*n+dof]
    void add_transpose(std::size_t t,const Tet& w,Vector& out) const;
    friend Reconstruction reconstruct(const Element&);
};

/// Build for the supplied physical geometry. Rebuild after any mesh motion.
Reconstruction reconstruct(const Element& e);
} // namespace eonsim::flow3d
