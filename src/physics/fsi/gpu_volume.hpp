#pragma once
#include "gpu_volume_data.hpp"
#include "eonsim/fsi_element.hpp"
#include <memory>

namespace eonsim::fsi_detail {
void pack_volume(const FsiElementData& data,const Tet4Ale::State<double>& state,VolumeInput& out);
void finish_volume(const FsiElementData& data,const Tet4Ale::State<double>& state,const VolumeResult& volume,
                   Tet4Ale::State<double>& residual,Tet4Ale::Matrix<double>* tangent);

// Two bounded staging slots. A submitted slot cannot be repacked or read
// until wait succeeds. Result views expire when that slot is repacked.
class GpuVolumeBatch {
    struct Storage;
    int device;
    std::unique_ptr<Storage> buffers;
public:
    static constexpr std::size_t batch_size=2048;
    GpuVolumeBatch(int device,std::size_t cells);
    GpuVolumeBatch(const GpuVolumeBatch&)=delete;
    ~GpuVolumeBatch();
    void begin(int slot);
    void push(int slot,const FsiElementData& data,const Tet4Ale::State<double>& state);
    std::size_t submit(int slot,bool tangent);
    void wait(int slot);
    VolumeResult result(int slot,std::size_t index) const;
    std::size_t device_bytes() const;
};
} // namespace eonsim::fsi_detail
