#pragma once
#include "eonsim/scalar_hex_element.hpp"
#include <cuda_runtime_api.h>

namespace eonsim::hex_detail {
// Cell DoFs precede trace DoFs. Negative slots are eliminated Dirichlet
// columns. The metric is stored component-major inside each 64-point cell.
struct DeviceBatch {
    int owned;
    const int* nodes;
    const double *metric,*robin,*input,*ghost;
    double* contributions;
};
cudaError_t apply_hex(cudaStream_t stream,const HexBasis& basis,int cells,int traces,DeviceBatch batch);
// One reduction per owned or ghost row. A non-null fixed mask restores
// identity rows after all remote contributions have arrived.
cudaError_t reduce_hex(cudaStream_t stream,int count,const int* offsets,const int* sources,
    const double* contributions,double* rows,const unsigned char* fixed=nullptr,const double* x=nullptr);
} // namespace eonsim::hex_detail
