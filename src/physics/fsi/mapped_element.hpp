#pragma once
/** @file Mapped first-order ALE cells. Local kernels only, no solver calls.
 * Reference and accepted-step operators are immutable during Newton.
 * Trial layout is node-major [u,p,d_m], with velocity and displacement
 * having three components each. The caller owns all output buffers.
 */
#include "mapped_law.hpp"
#include "eonsim/action_lanes.hpp"
#include "eonsim/solid_element.hpp"
#include "eonsim/volume_view.hpp"
#include <memory>

namespace eonsim::fsi_detail {
template<class Work> decltype(auto) on_mapped_volume(int vertices,Work&& work) {
    switch(vertices) {
    case 5:return work(Pyramid5Topology{});
    case 6:return work(Prism6Topology{});
    case 8:return work(Hex8Topology{});
    default:throw std::invalid_argument("Expected a mapped FSI cell");
    }
}

template<class T> struct MappedFlow {
    using Layout=CoupledLayout<T,false>;
    using State=typename Layout::template State<double>;
    using Vector=NodalLayout<T,3>;
    using VectorState=typename Vector::template State<double>;
    struct Elasticity {
        VectorState accepted{};
        typename Vector::template Matrix<double> stiffness{};
    };
    VolumeGeometry<T> reference;
    std::array<double,T::nodes*T::nodes> laplace{};
    std::unique_ptr<Elasticity> elasticity;
    FluidParameters fluid;
    std::array<Point,T::nodes> old_velocity{},old_mesh{};
    std::array<double,T::nodes> inverse_mesh_dt{};
    double metric_dt=0,grad_div_dt=0,pressure=0,backflow=0;
    unsigned pressure_faces=0,backflow_faces=0; // Bits in cell_topology3d face order.
    bool vms=false,high_order=false;
    MappedFlow(const std::array<Point,T::nodes>& x,const Space3::Tensor<double>& diffusion,
               double mean_volume,double power,bool high);
    void prepare_elasticity(const VectorState& accepted,double poisson);
};

struct PacketTensors {
    using L=ActionLanes;
    using V=std::array<L,3>;
    using M=std::array<V,3>;
};
template<class T> struct PacketGeometry : PacketTensors {
    struct Basis { L shape; V g; M h; };
    std::array<Basis,T::nodes> basis;
};
// Q1 tensor coordinates replace eight shapes, gradients and Hessians.
// Curvature and the three symmetric operators implement the full physical
// Hessian pullback on non-affine cells.
template<> struct PacketGeometry<Hex8Topology> : PacketTensors {
    V xi;
    M inverse,curvature;
    struct Symmetric { V diagonal,off; }; // off = yz,zx,xy
    std::array<Symmetric,3> viscous;
};

// SIMD over integration points of one mapped element. The last packet
// is value-initialized and unused lanes have zero weight. No test/trial pairs.
template<class T> struct MappedActionPacket : PacketGeometry<T> {
    using L=ActionLanes;
    using V=PacketTensors::V;
    using M=PacketTensors::M;
    M grad,metric;
    std::array<M,3> viscous_map;
    V pressure_gradient,relative,subscale;
    std::array<L,4> mass;
    std::array<V,3> stress;
    L weight,tau,grad_div,tau_b,log_tau,log_div,two_inverse_trace,subscale_slope;
    static std::size_t count(bool high) {
        return (MappedActionPoint<T>::count(high)+L::width-1)/L::width;
    }
};
template<class T>
void prepare_mapped_packets(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                            MappedActionPacket<T>* packets);
template<class T>
void apply_mapped_packets(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                          int stride,double* result,const typename MappedFlow<T>::State& direction,
                          const MappedActionPacket<T>* packets);

/// Complete a packed 4n by 7n contribution in the full coupled cell.
template<class T>
void finish_mapped_volume(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                          int stride,double* result,double* tangent,const double* flow,const double* jac);
template<class T>
void prepare_mapped_action(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                           MappedActionPoint<T>* points);
template<class T>
void apply_mapped_action(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                         int stride,double* result,const typename MappedFlow<T>::State& direction,
                         const MappedActionPoint<T>* points);

/** Accumulate physical residual and optional consistent row-major tangent.
 * stride = 7 for a fluid-only cell, 10 for the shared logical piston mesh.
 * A supplied direction requests Jv instead, with no dense tangent allocation.
 */
template<class T>
void mapped_flow_element(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                         int stride,double* result,double* tangent,
                         const typename MappedFlow<T>::State* direction=nullptr);
/// Assemble only the retained operator blocks of a reduced matrix-free PC.
template<class T>
void mapped_flow_preconditioner(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                                int stride,double* result,double* tangent);
template<class T>
void mapped_flow_difference(const MappedFlow<T>& data,const typename MappedFlow<T>::State& state,
                            int stride,double* tangent);

/// Geometry at a current or reference face, with derivatives of the vector
/// area from the same parent map. Local indices follow the outward cycle.
struct SurfaceSample {
    std::array<double,4> value{},dr{},ds{};
    Point r{},s{},area{};
    double weight=0;
    double measure() const { return std::sqrt(volume_dot(area,area)); }
    Point area_derivative(int b,int k) const {
        Point d{};
        const int i=(k+1)%3,j=(k+2)%3;
        d[i]=ds[b]*r[j]-dr[b]*s[j];
        d[j]=dr[b]*s[i]-ds[b]*r[i];
        return d;
    }
};

template<bool Cubic=false,class Coordinates,class Work>
void surface_rule(int count,const Coordinates& x,Work&& work) {
    const auto sample=[&](SurfaceSample q) {
        for(int b=1;b<count;++b)for(int k=0;k<3;++k) {
            q.r[k]+=q.dr[b]*(x[b][k]-x[0][k]);
            q.s[k]+=q.ds[b]*(x[b][k]-x[0][k]);
        }
        for(int i=0;i<3;++i) {
            const int j=(i+1)%3,k=(i+2)%3;
            q.area[i]=q.r[j]*q.s[k]-q.r[k]*q.s[j];
        }
        const auto square=volume_dot(q.area,q.area);
        if(!(square>0.)||!std::isfinite(square))throw std::runtime_error("Invalid FSI trace area");
        work(q);
    };
    if(count==3) {
        for(const auto& point:SimplexGauss<Tri3Topology,Cubic?16:3>::points) {
            SurfaceSample q;
            std::copy_n(point.shape.begin(),3,q.value.begin());
            q.dr={-1,1,0,0}; q.ds={-1,0,1,0};
            q.weight=.5*point.weight;
            sample(q);
        }
    } else if(count==4) {
        using Line=GaussLegendre<3>;
        for(int i=0;i<3;++i)for(int j=0;j<3;++j) {
            const double r=Line::points[i],s=Line::points[j];
            SurfaceSample q;
            q.value={(1-r)*(1-s),r*(1-s),r*s,(1-r)*s};
            q.dr={s-1,1-s,s,-s};q.ds={r-1,-r,r,1-r};
            q.weight=Line::weights[i]*Line::weights[j];
            sample(q);
        }
    } else throw std::logic_error("Expected Tri3 or Quad4");
}
} // namespace eonsim::fsi_detail
