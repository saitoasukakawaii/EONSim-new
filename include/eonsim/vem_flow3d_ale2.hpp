#pragma once

#include "eonsim/vem_flow3d_transport2.hpp"

namespace eonsim::flow3d {

/// Mesh part of P2 ALE transport. The histories must have matching trace
/// numbering. Each interval uses straight paths of the fan vertices. The
/// advection operator uses the new geometry. No density factor is included.
struct MeshTransport2 {
    /// A u, where A + A^T = D_t M - F. Constants are in
    /// the nullspace. A agrees with projected advection by -w on P2 trials
    /// for rigid mesh translation. No dense virtual DoF matrix is formed.
    /// Supply older for BDF2 only, from the same history as the factory.
    Vector apply(const Quadratic& old,const Quadratic& now,const Transport2& adv,
                 const Vector& u,const Quadratic* older=nullptr) const;
    /// u^T F u with F the scheme-weighted outward swept mesh flux mass form.
    double boundary(const Vector& u) const;

private:
    struct Triangle {
        std::array<std::size_t,6> ids;
        std::array<double,36> flux;
    };
    std::vector<Triangle> faces;
    Vector velocity;
    std::vector<Point> history,before,after;
    double step=0,previous=0,beta=0;
    Vector flux(const Vector& u) const;
    void prepare(const Element& a0,const Element& a1,const Quadratic& q0,
                 const Quadratic& q1,const Transport2& adv,const Element* am);
    friend MeshTransport2 mesh_transport2(const Element&,const Element&,const Quadratic&,
                                         const Quadratic&,const Transport2&,double);
    friend MeshTransport2 mesh_transport2_bdf(const Element&,const Element&,const Element&,
        const Quadratic&,const Quadratic&,const Quadratic&,const Transport2&,double,double);
};

/// Backward Euler. Pair with M_old (u - u_old) / dt.
MeshTransport2 mesh_transport2(const Element& a0,const Element& a1,const Quadratic& q0,
                               const Quadratic& q1,const Transport2& adv,double dt);

/// Three configurations in chronological order. For beta = dt/(dt+previous_dt),
/// D_t and F combine successive interval rates with weights 1+beta and -beta.
MeshTransport2 mesh_transport2_bdf(const Element& am,const Element& a0,const Element& a1,
                                   const Quadratic& qm,const Quadratic& q0,const Quadratic& q1,
                                   const Transport2& adv,double previous_dt,double dt);

} // namespace eonsim::flow3d
