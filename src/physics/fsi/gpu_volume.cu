#include <cuda_runtime.h>
#include "gpu_volume_kernels.hpp"
#include "volume_laws.hpp"
#include "mapped_law.hpp"
#include <new>

namespace eonsim::fsi_detail {
namespace {
constexpr int block=128,warp=32;
static_assert(Tet4Ale::dofs<=warp);

template<class S>
__device__ auto volume(const VolumeInput& input,const SimplexGeometry<Tet4Topology,S>& geometry,
                       const Tet4Flow::State<S>& state,const Tet4Topology::Nodal<Space3::Vector<S>>& velocity) {
    if(input.residual_vms) return residual_vms(input,geometry,state,velocity,input.old);
    if(input.regular_metric_dt>0)
        return regular_residual(input,geometry,state,velocity,nullptr,input.old);
    return fluid_residual(geometry,input.fluid,state,input.old,velocity);
}

__global__ void evaluate(int count,const VolumeInput* cells,VolumeResidual* out,int* failure) {
    const int cell=blockIdx.x*blockDim.x+threadIdx.x;
    if(cell>=count) return;
    const auto& input=cells[cell];
    const auto r=volume(input,input.geometry,input.state,input.velocity);
    for(int i=0;i<Tet4Flow::dofs;++i) {
        if(!isfinite(r[i])) atomicExch(failure,1);
        out[cell][i]=r[i];
    }
}

// One warp per element. A lane carries one directional derivative, including
// the current volume, basis gradients, nodal mesh velocity and stabilization.
// Adjacent lanes write adjacent columns in the original Tet4Ale ordering.
__global__ void differentiate(int count,const VolumeInput* cells,VolumeResidual* out,
                              VolumeTangent* tangent,int* failure) {
    const int index=blockIdx.x*blockDim.x+threadIdx.x;
    const int cell=index/warp,col=index%warp;
    if(cell>=count||col>=Tet4Ale::dofs) return;
    using D=Dual<1>;
    const auto& input=cells[cell];
    const auto& g=input.geometry;
    const int a=Tet4Ale::node(col),component=Tet4Ale::component(col);
    const int axis=component-Tet4Ale::mesh_offset;
    SimplexGeometry<Tet4Topology,D> geometry{};
    Tet4Flow::State<D> state{};
    Tet4Topology::Nodal<Space3::Vector<D>> velocity{};
    geometry.volume.value=g.volume;
    if(axis>=0) geometry.volume.derivative[0]=g.volume*g.gradients[a][axis];
    for(int b=0;b<4;++b) {
        for(int i=0;i<4;++i) {
            const int row=Tet4Flow::dof(b,i);
            state[row].value=input.state[row];
            state[row].derivative[0]=(a==b&&component==i)?1.:0.;
        }
        for(int i=0;i<3;++i) {
            auto& gradient=geometry.gradients[b][i];
            gradient.value=g.gradients[b][i];
            if(axis>=0) gradient.derivative[0]=-g.gradients[b][axis]*g.gradients[a][i];
            velocity[b][i].value=input.velocity[b][i];
            if(input.fluid.convection&&a==b&&axis==i)
                velocity[b][i].derivative[0]=1./input.mesh_dt[b];
        }
    }
    const auto r=volume(input,geometry,state,velocity);
    for(int i=0;i<Tet4Flow::dofs;++i) {
        if(!isfinite(r[i].value)||!isfinite(r[i].derivative[0])) atomicExch(failure,1);
        if(!col) out[cell][i]=r[i].value;
        tangent[cell][i][col]=r[i].derivative[0];
    }
}

// Two warps own one cell. The first lanes map different quadrature points
// into a bounded shared tile. All lanes then consume them in rule order.
// One lane accumulates each tangent column. No atomics on numerical data.
constexpr int tile_points=8;
template<class T> struct SharedSample {
    MappedActionPoint<T> point;
    mapped_law::Flux<double> flux;
};

template<class T>
__device__ void mapped_cell(const MappedVolumeInput& input,const fe_detail::ReferencePoint* table,
                            double* residual,double* tangent,int* failure) {
    constexpr int n=T::nodes,rows=4*n,cols=7*n;
    static_assert(cols<=64&&sizeof(SharedSample<T>)<=sizeof(SharedSample<Hex8Topology>));
    static_assert(alignof(SharedSample<T>)<=alignof(double));
    extern __shared__ double scratch[];
    auto* tile=reinterpret_cast<SharedSample<T>*>(scratch);
    const int lane=threadIdx.x;
    double value=0.,column[rows]{};
    const auto* rule=table+input.rule_start;
    for(int begin=0;begin<input.rule_size;begin+=tile_points) {
        const int length=min(tile_points,input.rule_size-begin);
        if(lane<length) {
            auto& sample=*new(tile+lane) SharedSample<T>{};
            auto& point=sample.point;
            const auto& ref=rule[begin+lane];
            fe_detail::MappedPoint q{};
            q.reference=&ref;
            point.weight=ref.weight*map_volume_basis(input.x,n,ref.basis,q,nullptr,&q.inverse);
            for(int a=0;a<n;++a)point.gradient[a]=q.gradient[a];
            mapped_law::sample_point<T>(input,input.state,input.x,q,point.fields,
                                        point.hessian,point.velocity_hessian,point.pressure_gradient);
            mapped_law::Coefficients coefficients;
            sample.flux=mapped_law::point_response(input,point.fields,coefficients);
        }
        __syncthreads();
        for(int k=0;k<length;++k) {
            const auto& point=tile[k].point;
            const auto& shape=rule[begin+k].basis.value;
            if(lane<rows) {
                const auto& flux=tile[k].flux;
                value+=point.weight*(shape[lane/4]*flux.m[lane%4]+volume_dot(point.gradient[lane/4],flux.stress[lane%4]));
            }
            if(tangent&&lane<cols)
                mapped_law::direction_at_point<T>(input,shape,point.gradient,point.weight,point.hessian,
                    point.velocity_hessian,point.pressure_gradient,point.fields,4,column,nullptr,lane);
        }
        __syncthreads();
    }
    if(lane<rows) {
        if(!isfinite(value))atomicExch(failure,1);
        residual[input.residual_start+lane]=value;
    }
    if(tangent&&lane<cols)for(int row=0;row<rows;++row) {
        if(!isfinite(column[row]))atomicExch(failure,1);
        tangent[input.tangent_start+row*cols+lane]=column[row];
    }
}

__global__ void mapped_kernel(const MappedVolumeInput* cells,const fe_detail::ReferencePoint* table,
                              double* residual,double* tangent,int* failure) {
    const auto& input=cells[blockIdx.x];
    switch(input.nodes) {
    case 5: mapped_cell<Pyramid5Topology>(input,table,residual,tangent,failure);break;
    case 6: mapped_cell<Prism6Topology>(input,table,residual,tangent,failure);break;
    case 8: mapped_cell<Hex8Topology>(input,table,residual,tangent,failure);break;
    default:atomicExch(failure,1);
    }
}
} // namespace

cudaError_t launch_mapped_volumes(cudaStream_t stream,int count,const MappedVolumeInput* cells,
                                  const fe_detail::ReferencePoint* table,double* residual,double* tangent,int* failure) {
    if(!count)return cudaSuccess;
    constexpr auto bytes=tile_points*sizeof(SharedSample<Hex8Topology>);
    mapped_kernel<<<count,64,bytes,stream>>>(cells,table,residual,tangent,failure);
    return cudaGetLastError();
}

cudaError_t launch_volumes(cudaStream_t stream,int count,const VolumeInput* cells,
                           VolumeResidual* residual,VolumeTangent* tangent,int* failure) {
    if(!count) return cudaSuccess;
    if(tangent) differentiate<<<(count*warp+block-1)/block,block,0,stream>>>(count,cells,residual,tangent,failure);
    else evaluate<<<(count+block-1)/block,block,0,stream>>>(count,cells,residual,failure);
    return cudaGetLastError();
}
} // namespace eonsim::fsi_detail
