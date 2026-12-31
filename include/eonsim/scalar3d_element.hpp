#pragma once
/** @file First-order volume/trace geometry and scalar basis; no MPI, PETSc or I/O. */
#include "eonsim/mesh.hpp"
#include "eonsim/host_device.hpp"
#include <cmath>
#include <stdexcept>

namespace eonsim {
struct CellTopology3D {
    int vertices=0,faces=0;
    std::array<Point,8> reference{};
    std::array<std::array<int,4>,6> face_nodes{}; ///< Outward cyclic ordering for positive geometry.
    std::array<int,6> face_vertices{};
};
const CellTopology3D& cell_topology3d(int vertices);

struct Scalar3DBasis {
    int dofs=0;
    std::array<double,8> value{};
    std::array<Point,8> gradient{};
};
/// Tet reference r,s,t>=0,r+s+t<=1; Prism r,s>=0,r+s<=1,0<=t<=1; Hex [0,1]^3.
/// Pyramid5 uses a collapsed [0,1]^3 chart: N_base=(1-t)Q4(r,s), N_apex=t.
/// At t=1 only the nodal value is unique. All physical gradients use t<1.
Scalar3DBasis tabulate_scalar3d(int vertices,const Point& reference);
struct Scalar3DPoint {
    Point position{};
    double weight=0;
    std::array<double,8> value{};
    std::array<Point,8> gradient{};
};
struct Scalar3DTracePoint : Scalar3DPoint { Point normal{}; };
EONSIM_HOST_DEVICE inline double volume_dot(const Point& a,const Point& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
namespace fe_detail {
// CUDA kernels report a nonfinite map through their per-batch status flag.
// The host validates the full cell before enqueue and retains diagnostics.
EONSIM_HOST_DEVICE inline double invalid_map(const char* message) {
#if defined(__CUDA_ARCH__)
    (void)message;
    return NAN;
#else
    throw std::runtime_error(message);
#endif
}
} // namespace fe_detail
/// Shared isoparametric map for scalar, vector and trace integration. The
/// optional Jacobian and inverse are written only for callers that use them.
template<std::size_t N>
EONSIM_HOST_DEVICE inline double map_volume_basis(const std::array<Point,N>& x,int vertices,const Scalar3DBasis& basis,
                               Scalar3DPoint& point,std::array<Point,3>* jacobian,
                               std::array<Point,3>* inverse) {
    if(vertices<1||vertices>static_cast<int>(N)||vertices!=basis.dofs)
        return fe_detail::invalid_map("Inconsistent volume basis size");
    const auto cross=[](const Point& a,const Point& b) -> Point {
        return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};
    };
    std::array<Point,3> j{};
    point.position=x[0];point.value=basis.value;
    for(int a=1;a<vertices;++a)for(int i=0;i<3;++i) {
        const double dx=x[a][i]-x[0][i];
        point.position[i]+=basis.value[a]*dx;
        for(int k=0;k<3;++k)j[i][k]+=basis.gradient[a][k]*dx;
    }
    const std::array<Point,3> cofactor{{cross(j[1],j[2]),cross(j[2],j[0]),cross(j[0],j[1])}};
    const double determinant=volume_dot(j[0],cofactor[0]);
    if(!(determinant>0)||!std::isfinite(determinant))
        return fe_detail::invalid_map("Scalar 3D Jacobian must be positive and finite");
    for(int a=0;a<vertices;++a)for(int i=0;i<3;++i) {
        point.gradient[a][i]=volume_dot(cofactor[i],basis.gradient[a])/determinant;
        if(!std::isfinite(point.gradient[a][i]))return fe_detail::invalid_map("Non-finite scalar 3D gradient");
    }
    for(double value:point.position)if(!std::isfinite(value))
        return fe_detail::invalid_map("Non-finite scalar 3D mapped point");
    if(jacobian)*jacobian=j;
    if(inverse)for(int r=0;r<3;++r)for(int i=0;i<3;++i)(*inverse)[r][i]=cofactor[i][r]/determinant;
    return determinant;
}
struct Scalar3DQuadrature {
    int dofs=0;
    std::array<Scalar3DPoint,64> points{};
};
struct Scalar3DTraceQuadrature {
    int dofs=0;
    std::array<Scalar3DTracePoint,16> points{};
};
/** Validate finite coordinates and certify positive Jacobian on the closed
 * reference cell using edge triple products with a roundoff bound, followed
 * by bounded interval subdivision when needed. Unresolved near-singular
 * maps are rejected; finite quadrature samples alone are not a certificate.
 * Pyramid5 certifies det(J)/(1-t)^2 over the closed base, including the
 * directional limits at the apex, without inverting the singular top chart.
 */
void validate_scalar3d_geometry(const std::array<Point,8>& coordinates,int vertices);
/** A shared first-order scalar rule for each volume topology. All four shapes
 * use 64 points, including the Duffy rule for polynomial sources on Tet4.
 * Map one point at a time after certifying the cell with validate_scalar3d_geometry.
 * The coordinates must remain unchanged. The point is valid only in the callback.
 */
template<class Topology> class Scalar3DVolumeRule {
    struct Entry { Scalar3DBasis basis; double weight; };
    std::array<Entry,64> points_;
    Scalar3DVolumeRule();
public:
    static constexpr int nodes=FiniteElement<Topology,1,3>::nodes;
    static const Scalar3DVolumeRule& get() {
        static const Scalar3DVolumeRule rule;
        return rule;
    }
    template<class Work>
    void visit_validated(const std::array<Point,8>& x,Work&& work) const {
        Scalar3DPoint point;
        double det=0;
        if constexpr(Topology::affine)
            det=map_volume_basis(x,nodes,points_.front().basis,point,nullptr,nullptr);
        for(const auto& ref:points_) {
            if constexpr(Topology::affine) {
                // P1 gradients and det(J) are constant. Keep the original
                // coordinate accumulation order for spatial source functions.
                point.position=x[0];point.value=ref.basis.value;
                for(int a=1;a<nodes;++a)for(int i=0;i<3;++i)
                    point.position[i]+=point.value[a]*(x[a][i]-x[0][i]);
                for(double value:point.position)if(!std::isfinite(value))
                    throw std::runtime_error("Non-finite scalar 3D mapped point");
            } else det=map_volume_basis(x,nodes,ref.basis,point,nullptr,nullptr);
            point.weight=ref.weight*det;
            if(!(point.weight>0)||!std::isfinite(point.weight))
                throw std::runtime_error("Scalar 3D integration weight must be positive and finite");
            work(static_cast<const Scalar3DPoint&>(point));
        }
    }
};
/// Gauss-4 tensor/Duffy integration with physical gradients at each point.
Scalar3DQuadrature make_scalar3d_quadrature(const std::array<Point,8>& coordinates,int vertices);
/// Restriction of the actual adjacent cell basis, including physical gradients.
Scalar3DTraceQuadrature make_scalar3d_trace_quadrature(const std::array<Point,8>& coordinates,
                                                     int vertices,int local_face);
} // namespace eonsim
