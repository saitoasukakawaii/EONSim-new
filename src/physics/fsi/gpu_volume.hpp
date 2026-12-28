#pragma once
#include "gpu_volume_data.hpp"
#include "eonsim/fsi_element.hpp"
#include <memory>

namespace eonsim::fsi_detail {
template<class T> struct MappedFlow;
struct GpuVolumeCounters {
    std::size_t cells=0,mapped=0,launches=0,upload=0,download=0;
};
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
    GpuVolumeBatch(int device,std::size_t tetrahedra,const std::array<std::size_t,9>& mapped={},bool high=false);
    GpuVolumeBatch(const GpuVolumeBatch&)=delete;
    ~GpuVolumeBatch();
    void begin(int slot);
    void push(int slot,const FsiElementData& data,const Tet4Ale::State<double>& state);
    template<class T> void push(int slot,const MappedFlow<T>& data,const typename MappedFlow<T>::State& state);
    std::size_t submit(int slot,bool tangent,GpuVolumeCounters* totals=nullptr);
    void wait(int slot);
    VolumeResult result(int slot,std::size_t index,bool mapped=false) const;
    std::size_t device_bytes() const;
};
} // namespace eonsim::fsi_detail
