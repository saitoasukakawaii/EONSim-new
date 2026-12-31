#pragma once
#include "gpu_sell_layout.hpp"
#include <cuda_runtime_api.h>

namespace eonsim::gpu {
// offset counts scalar slots. order[packed] and inverse[original] are
// inverse row maps. Lengths exclude padding and follow packed row order.
struct SellView {
    const int *offset=nullptr,*order=nullptr,*inverse=nullptr,*length=nullptr,*col=nullptr;
    const double* value=nullptr;
    const SellRange* ranges=nullptr; // compact unshared slices
    const std::uint16_t* narrow=nullptr;
    const SellGroup* groups=nullptr; // replaces both ranges and offset when sharing
    const std::uint8_t* lane=nullptr;
};
cudaError_t sell_product(cudaStream_t,int rows,int height,SellView,const double*,double*,bool add);
cudaError_t sell_residual(cudaStream_t,int count,int height,const int* index,const double* rhs,
                          SellView,const double*,SellView,const double* halo,double* out);
} // namespace eonsim::gpu
