#pragma once
#include "gpu_volume_data.hpp"
#include "eonsim/volume_fe.hpp"
#include <cuda_runtime_api.h>

namespace eonsim::fsi_detail {
// All pointers are device-local. A null tangent requests only the primal.
// failure is a zero-initialized integer shared by the batch.
cudaError_t launch_volumes(cudaStream_t stream,int count,const VolumeInput* cells,
                           VolumeResidual* residual,VolumeTangent* tangent,int* failure);
cudaError_t launch_mapped_volumes(cudaStream_t stream,int count,const MappedVolumeInput* cells,
                                  const fe_detail::ReferencePoint* table,double* residual,double* tangent,int* failure);
} // namespace eonsim::fsi_detail
