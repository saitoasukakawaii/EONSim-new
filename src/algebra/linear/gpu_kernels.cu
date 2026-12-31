#include "gpu_kernels.hpp"
#include <cuda_runtime.h>

namespace eonsim::gpu {
namespace {
constexpr int block=256;
int grid(int n) { return 1+(n-1)/block; }

__global__ void pack(int count,const int* source,const double* x,double* send) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<count) send[i]=x[source[i]];
}

__global__ void accumulate(int count,const int* rows,const int* offsets,const int* columns,
                           const double* values,const double* halo,double* y) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=count) return;
    const int row=rows[i];
    double sum=0.;
    for(int j=offsets[row];j<offsets[row+1];++j) sum+=values[j]*halo[columns[j]];
    y[row]+=sum;
}

__global__ void apply_diagonal(int n,const double* d,const double* x,double* y) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<n) y[i]=d[i]*x[i];
}

__global__ void update_direction(int n,const double* z,CgDots dots,double previous,double* p) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    const double rho=dots.reductions?dots.reductions[0]:dots.rho;
    if(i<n) p[i]=z[i]+(rho/previous)*p[i];
}

__global__ void update_solution(int n,const double* p,const double* ap,CgDots dots,double* x,double* r) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    const double rho=dots.reductions?dots.reductions[0]:dots.rho;
    const double curvature=dots.reductions?dots.reductions[1]:dots.curvature;
    // Keep the last accepted iterate on breakdown. The host sets the exact
    // PETSc reason after reading both reductions and the norm together.
    if(!(rho>0.)||!(curvature>0.)||!isfinite(rho)||!isfinite(curvature)) return;
    const double alpha=rho/curvature;
    if(!isfinite(alpha)) return;
    if(i<n) {
        x[i]+=alpha*p[i];
        r[i]-=alpha*ap[i];
    }
}
} // namespace

cudaError_t gather(cudaStream_t stream,int count,const int* source,const double* x,double* send) {
    if(count) pack<<<grid(count),block,0,stream>>>(count,source,x,send);
    return cudaGetLastError();
}
cudaError_t add_halo(cudaStream_t stream,int count,const int* rows,const int* offsets,
                     const int* columns,const double* values,const double* halo,double* y) {
    if(count) accumulate<<<grid(count),block,0,stream>>>(count,rows,offsets,columns,values,halo,y);
    return cudaGetLastError();
}
cudaError_t diagonal(cudaStream_t stream,int n,const double* d,const double* x,double* y) {
    if(n) apply_diagonal<<<grid(n),block,0,stream>>>(n,d,x,y);
    return cudaGetLastError();
}
cudaError_t direction(cudaStream_t stream,int n,const double* z,CgDots dots,double previous,double* p) {
    if(n) update_direction<<<grid(n),block,0,stream>>>(n,z,dots,previous,p);
    return cudaGetLastError();
}
cudaError_t cg_update(cudaStream_t stream,int n,const double* p,const double* ap,CgDots dots,double* x,double* r) {
    if(n) update_solution<<<grid(n),block,0,stream>>>(n,p,ap,dots,x,r);
    return cudaGetLastError();
}
} // namespace eonsim::gpu
