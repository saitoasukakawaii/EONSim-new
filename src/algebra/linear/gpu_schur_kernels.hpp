#pragma once
#include <cuda_runtime_api.h>

namespace eonsim::gpu {
struct CsrView {
    const int *row=nullptr,*col=nullptr;
    const double* value=nullptr;
};

// The selected row list and the inverse scatter have no repeated entries.
// Missing CSR blocks have a null row pointer. Halo columns use receive order.
cudaError_t split_residual(cudaStream_t,int,const int*,const double*,CsrView,const double*,CsrView,const double*,double*);
cudaError_t split_scatter(cudaStream_t,int,const int*,const double*,double*);
cudaError_t split_difference(cudaStream_t,int,const double*,double*,const int* index=nullptr);
cudaError_t split_add(cudaStream_t,int,const double*,double*);
cudaError_t split_extend(cudaStream_t,int,const int*,const double*,const double*,double*);
cudaError_t smooth_start(cudaStream_t,int,const double*,const double*,const double*,const double*,double*,double);
cudaError_t smooth_finish(cudaStream_t,int,const double*,const double*,const double*,const double*,double*,double,double);

// GAMG's last active grid is small. An entire restarted GMRES basis fits in
// one thread block. Matrix entries are column-major, with no leading padding.
inline constexpr int coarse_limit=128;
cudaError_t coarse_solve(cudaStream_t,int,const double*,const double*,const double*,double*);

// Three consecutive scalar rows with an identical sparsity pattern. Rows
// sharing one dependency level are independent, in either solve direction.
struct Triple { int row,begin,stride,diagonal; };
struct Levels { int count,blocks; const int* offset; const Triple* triples; };
cudaError_t triangular_solve(cudaStream_t,Levels,bool,const int*,const double*,const double*,double*);
} // namespace eonsim::gpu
