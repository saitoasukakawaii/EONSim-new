#pragma once

#include "eonsim/vem_flow3d_transport2.hpp"

namespace eonsim::flow3d {

/// Mesh part of P2 ALE transport. Pair with M_old (u - u_old) / dt.
/// The two quadratics must use the same trace numbering, adv the new geometry.
/// No density factor is included. Boundary velocity is piecewise affine,
/// obtained from straight paths of the fan vertices over the time step.
struct MeshTransport2 {
    /// A u, where A + A^T = (M_now - M_old) / dt - F. Constants are in
    /// the nullspace. A agrees with projected advection by -w on P2 trials
    /// for rigid mesh translation. No dense virtual DoF matrix is formed.
    Vector apply(const Quadratic& old,const Quadratic& now,const Transport2& adv,
                 const Vector& u) const;
    /// u^T F u with F the time-averaged outward mesh flux mass form.
    double boundary(const Vector& u) const;

private:
    struct Triangle {
        std::array<std::size_t,6> ids;
        std::array<double,36> flux;
    };
    std::vector<Triangle> faces;
    Vector velocity;
    std::vector<Point> before,after;
    double step=0;
    Vector flux(const Vector& u) const;
    friend MeshTransport2 mesh_transport2(const Element&,const Element&,const Quadratic&,
                                         const Quadratic&,const Transport2&,double);
};

MeshTransport2 mesh_transport2(const Element& a0,const Element& a1,const Quadratic& q0,
                               const Quadratic& q1,const Transport2& adv,double dt);

} // namespace eonsim::flow3d
