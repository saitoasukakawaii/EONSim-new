#pragma once
#include <cuda_runtime_api.h>

namespace eonsim::gpu {
// All arguments are device pointers. Launch on the solver's private stream.
// Inputs and outputs are local owned entries, except the compact halo gather.
cudaError_t gather(cudaStream_t stream,int count,const int* source,const double* x,double* send);
cudaError_t add_halo(cudaStream_t stream,int count,const int* rows,const int* offsets,
                     const int* columns,const double* values,const double* halo,double* y);
cudaError_t diagonal(cudaStream_t stream,int n,const double* d,const double* x,double* y);
// In a single-rank solve reductions points to {r'z, p'Ap, ||r||} on the
// device. In MPI the reduced scalars are passed by value.
struct CgDots {
    const double* reductions=nullptr;
    double rho=0.,curvature=0.;
};
cudaError_t direction(cudaStream_t stream,int n,const double* z,CgDots dots,double previous,double* p);
cudaError_t cg_update(cudaStream_t stream,int n,const double* p,const double* ap,CgDots dots,double* x,double* r);
} // namespace eonsim::gpu
