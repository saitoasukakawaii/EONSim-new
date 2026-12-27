#include "gpu_volume.hpp"
#include "gpu_volume_kernels.hpp"
#include "../../core/gpu_memory.hpp"
#include <algorithm>
#include <array>
#include <type_traits>

namespace eonsim::fsi_detail {
namespace {
// Keep host buffers page-locked for overlap, with ordinary C++ object lifetime.
template<class T> struct Staging {
    static_assert(std::is_trivially_destructible_v<T>&&std::is_nothrow_default_constructible_v<T>);
    T* host=nullptr;
    gpu::Buffer<T> device;
    Staging()=default;
    Staging(const Staging&)=delete;
    ~Staging() { if(host) (void)cudaFreeHost(host); }
    void allocate(std::size_t n) {
        if(host||!n) return;
        device.reserve(n);
        gpu::check(cudaMallocHost(reinterpret_cast<void**>(&host),n*sizeof(T)),"cudaMallocHost(FSI)");
        std::uninitialized_default_construct_n(host,n);
    }
    void download(gpu::Stream& stream,std::size_t n) {
        stream.download(host,device.data(),n);
    }
};

struct Slot {
    gpu::Stream stream;
    Staging<VolumeInput> input;
    Staging<VolumeResidual> residual;
    Staging<VolumeTangent> jacobian;
    Staging<int> failure;
    std::size_t count=0;
    enum class Phase { idle, packing, pending, ready };
    Phase phase=Phase::idle;
    bool tangent=false;
    ~Slot() { if(phase==Phase::pending) (void)cudaStreamSynchronize(stream.queue); }
};
}

struct GpuVolumeBatch::Storage {
    std::size_t capacity;
    std::array<Slot,2> slots;
};

GpuVolumeBatch::GpuVolumeBatch(int id,std::size_t cells):device(id) {
    gpu::DeviceScope selected(device);
    buffers=std::make_unique<Storage>();
    buffers->capacity=std::min(batch_size,cells);
}

GpuVolumeBatch::~GpuVolumeBatch() {
    try {
        gpu::DeviceScope selected(device);
        buffers.reset();
    } catch(...) { buffers.reset(); }
}

void GpuVolumeBatch::begin(int slot) {
    // A rejected geometry can leave the other tile in flight. It owns all
    // referenced storage, so drain it before reusing the slot on retry.
    wait(slot);
    auto& s=buffers->slots.at(slot);
    s.phase=Slot::Phase::idle;
    s.count=0;
    if(!s.failure.host) {
        gpu::DeviceScope selected(device);
        s.input.allocate(buffers->capacity);
        s.residual.allocate(buffers->capacity);
        s.failure.allocate(1);
    }
    s.phase=Slot::Phase::packing;
}

void GpuVolumeBatch::push(int slot,const FsiElementData& data,const Tet4Ale::State<double>& x) {
    auto& s=buffers->slots.at(slot);
    if(s.phase!=Slot::Phase::packing||s.count>=buffers->capacity)
        throw std::logic_error("Invalid CUDA FSI batch size or lifetime");
    pack_volume(data,x,s.input.host[s.count]);
    ++s.count;
}

std::size_t GpuVolumeBatch::submit(int slot,bool tangent) {
    auto& s=buffers->slots.at(slot);
    if(s.phase!=Slot::Phase::packing) throw std::logic_error("CUDA FSI batch is not being packed");
    s.phase=Slot::Phase::idle;
    if(!s.count) return 0;
    gpu::DeviceScope selected(device);
    if(tangent) s.jacobian.allocate(buffers->capacity);
    s.tangent=tangent;
    try {
        gpu::check(cudaMemsetAsync(s.failure.device.data(),0,sizeof(int),s.stream.queue),"CUDA FSI reset");
        s.stream.upload(s.input.device.data(),s.input.host,s.count);
        gpu::check(launch_volumes(s.stream.queue,static_cast<int>(s.count),s.input.device.data(),
            s.residual.device.data(),tangent?s.jacobian.device.data():nullptr,s.failure.device.data()),"CUDA FSI volume");
        s.residual.download(s.stream,s.count);
        if(tangent) s.jacobian.download(s.stream,s.count);
        s.failure.download(s.stream,1);
        s.phase=Slot::Phase::pending;
    } catch(...) {
        // A partial enqueue may still refer to pinned memory, but has no
        // valid completion flag for wait() to inspect on a later retry.
        (void)cudaStreamSynchronize(s.stream.queue);
        s.count=0;
        throw;
    }
    return s.count;
}

void GpuVolumeBatch::wait(int slot) {
    auto& s=buffers->slots.at(slot);
    if(s.phase!=Slot::Phase::pending) return;
    gpu::DeviceScope selected(device);
    s.stream.wait();
    s.phase=Slot::Phase::idle;
    if(*s.failure.host) {
        s.count=0;
        throw std::runtime_error("Nonfinite CUDA FSI volume residual or tangent");
    }
    s.phase=Slot::Phase::ready;
}

VolumeResult GpuVolumeBatch::result(int slot,std::size_t index) const {
    const auto& s=buffers->slots.at(slot);
    if(s.phase!=Slot::Phase::ready||index>=s.count) throw std::logic_error("CUDA FSI result is unavailable");
    return {s.residual.host+index,s.tangent?s.jacobian.host+index:nullptr};
}

std::size_t GpuVolumeBatch::device_bytes() const {
    std::size_t bytes=0;
    for(const auto& s:buffers->slots) bytes+=s.input.device.bytes()+s.residual.device.bytes()+
        s.jacobian.device.bytes()+s.failure.device.bytes();
    return bytes;
}
} // namespace eonsim::fsi_detail
