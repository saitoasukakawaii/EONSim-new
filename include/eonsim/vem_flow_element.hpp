#pragma once
#include "eonsim/vem.hpp"
#include <functional>

namespace eonsim::vem_flow {
using Vector = std::vector<double>;
using Field = std::function<VemPoint(VemPoint)>;

/// Enhanced k=2 polygonal velocity space, discontinuous P1 pressure.
/// For n vertices, velocity order is n vertices then n outgoing edge midpoints
/// (xy interleaved), then h/area times the two integrals of {X,Y} div u.
/// X,Y=(x-center)/h. Pressure coefficients multiply {1,X,Y}. Row-major arrays.
struct Element {
    std::size_t nv = 0;  ///< number of local velocity DoFs, 4*n+2
    VemPoint center{};   ///< area centroid
    double area=0, h=0;  ///< area and diameter
    Vector mass, stiffness; ///< nv x nv, unit density and unit dynamic viscosity
    Vector B; ///< 3 x nv, positive integral of pressure tests times divergence
    Vector pressure_mass; ///< 3 x 3 Gram matrix
    Vector velocity; ///< (2*6) x nv L2 projection, component-major, 1 X Y X² XY Y²
    Vector gradient; ///< (2*2*3) x nv L2 projection of gradient, component then derivative
    std::vector<VemPoint> quadrature; ///< physical integration points
    std::vector<VemPoint> local; ///< dimensionless points before physical translation
    Vector weights; ///< positive weights, sum equals area

    /// Add c(w;u,.) in skew form to an nv-vector, unit density.
    void advect(const Vector& w,const Vector& u,Vector& out) const;
    /// Add derivative of c(u;u,.) in direction du to an nv-vector, unit density.
    void tangent(const Vector& u,const Vector& du,Vector& out) const;
    /// Integrate body force against projected velocity tests.
    Vector load(const Field& force) const;
    /// Evaluate L2 projected velocity at physical point x.
    VemPoint value(const Vector& u,VemPoint x) const;
};

/// Vertices in either winding, geometry validated by vem_projection.
Element element(const std::vector<VemPoint>& polygon);
} // namespace eonsim::vem_flow
