#pragma once
// Pure arithmetic shared by CPU and optional CUDA kernels.
#if defined(__CUDACC__)
#define EONSIM_HOST_DEVICE __host__ __device__
#else
#define EONSIM_HOST_DEVICE
#endif
