#include "gpu_volume.hpp"
#include "gpu_volume_kernels.hpp"
#include "mapped_element.hpp"
#include "eonsim/time_step.hpp"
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
    Staging<MappedVolumeInput> mapped;
    Staging<double> mapped_residual,mapped_tangent;
    Staging<int> failure;
    std::size_t mapped_count=0,residual_size=0,tangent_size=0;
    std::size_t count=0;
    enum class Phase { idle, packing, pending, ready };
    Phase phase=Phase::idle;
    bool tangent=false;
    ~Slot() { if(phase==Phase::pending) (void)cudaStreamSynchronize(stream.queue); }
};
}

struct GpuVolumeBatch::Storage {
    std::size_t capacity=0,mapped_capacity=0;
    std::array<int,9> rule_start{},rule_size{};
    gpu::Buffer<fe_detail::ReferencePoint> rules;
    std::array<Slot,2> slots;
};

GpuVolumeBatch::GpuVolumeBatch(int id,std::size_t tetrahedra,const std::array<std::size_t,9>& mapped,
                               bool high):device(id) {
    gpu::DeviceScope selected(device);
    buffers=std::make_unique<Storage>();
    buffers->capacity=std::min(batch_size,tetrahedra);
    std::vector<fe_detail::ReferencePoint> table;
    for(int n:{5,6,8})if(mapped[n])on_mapped_volume(n,[&](auto tag) {
        using T=decltype(tag);
        const auto append=[&](const auto& rule) {
            buffers->rule_start[n]=static_cast<int>(table.size());
            buffers->rule_size[n]=static_cast<int>(rule.size());
            table.insert(table.end(),rule.begin(),rule.end());
        };
        if(high)append(fe_detail::reference_rule<T>());
        else append(fe_detail::reference_rule<T,true>());
        buffers->mapped_capacity=std::min(batch_size,buffers->mapped_capacity+mapped[n]);
    });
    if(!table.empty()) {
        buffers->rules.reserve(table.size());
        gpu::check(cudaMemcpy(buffers->rules.data(),table.data(),buffers->rules.bytes(),cudaMemcpyHostToDevice),
                   "Upload mapped FSI reference table");
    }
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
    s.count=s.mapped_count=s.residual_size=s.tangent_size=0;
    if(!s.failure.host) {
        gpu::DeviceScope selected(device);
        s.input.allocate(buffers->capacity);
        s.residual.allocate(buffers->capacity);
        s.mapped.allocate(buffers->mapped_capacity);
        s.mapped_residual.allocate(32*buffers->mapped_capacity);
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

template<class T>
void GpuVolumeBatch::push(int slot,const MappedFlow<T>& data,const typename MappedFlow<T>::State& state) {
    auto& s=buffers->slots.at(slot);
    constexpr int n=T::nodes;
    if(s.phase!=Slot::Phase::packing||s.mapped_count>=buffers->mapped_capacity||
       buffers->rule_size[n]!=static_cast<int>(MappedActionPoint<T>::count(data.high_order)))
        throw std::logic_error("Invalid mapped CUDA FSI batch or integration rule");
    auto x=data.reference.coordinates;
    for(int a=0;a<n;++a)for(int i=0;i<3;++i)x[a][i]+=state[7*a+4+i];
    try {validate_volume_geometry<T>(x);}
    catch(const std::runtime_error& e) {throw StepRejected(std::string("Invalid trial ALE map: ")+e.what());}
    auto& out=s.mapped.host[s.mapped_count++];
    out.fluid=data.fluid;out.metric_dt=data.metric_dt;out.grad_div_dt=data.grad_div_dt;out.vms=data.vms;
    out.nodes=n;out.rule_start=buffers->rule_start[n];out.rule_size=buffers->rule_size[n];
    out.residual_start=static_cast<int>(s.residual_size);
    out.tangent_start=static_cast<int>(s.tangent_size);
    std::copy_n(x.begin(),n,out.x.begin());
    std::copy_n(state.begin(),7*n,out.state.begin());
    std::copy_n(data.old_velocity.begin(),n,out.old_velocity.begin());
    std::copy_n(data.old_mesh.begin(),n,out.old_mesh.begin());
    std::copy_n(data.inverse_mesh_dt.begin(),n,out.inverse_mesh_dt.begin());
    s.residual_size+=4*n;
    s.tangent_size+=4*n*7*n;
}
#define EONSIM_CUDA_MAPPED(T) template void GpuVolumeBatch::push<T>(int,const MappedFlow<T>&,const MappedFlow<T>::State&);
EONSIM_CUDA_MAPPED(Pyramid5Topology)
EONSIM_CUDA_MAPPED(Prism6Topology)
EONSIM_CUDA_MAPPED(Hex8Topology)
#undef EONSIM_CUDA_MAPPED

std::size_t GpuVolumeBatch::submit(int slot,bool tangent,GpuVolumeCounters* totals) {
    auto& s=buffers->slots.at(slot);
    if(s.phase!=Slot::Phase::packing) throw std::logic_error("CUDA FSI batch is not being packed");
    s.phase=Slot::Phase::idle;
    if(!s.count&&!s.mapped_count) return 0;
    gpu::DeviceScope selected(device);
    if(tangent&&s.count) s.jacobian.allocate(buffers->capacity);
    if(tangent&&s.mapped_count) s.mapped_tangent.allocate(32*56*buffers->mapped_capacity);
    s.tangent=tangent;
    const auto up=s.stream.h2d,down=s.stream.d2h;
    try {
        gpu::check(cudaMemsetAsync(s.failure.device.data(),0,sizeof(int),s.stream.queue),"CUDA FSI reset");
        if(s.count) {
            s.stream.upload(s.input.device.data(),s.input.host,s.count);
            gpu::check(launch_volumes(s.stream.queue,static_cast<int>(s.count),s.input.device.data(),
                s.residual.device.data(),tangent?s.jacobian.device.data():nullptr,s.failure.device.data()),"CUDA FSI volume");
            s.residual.download(s.stream,s.count);
            if(tangent) s.jacobian.download(s.stream,s.count);
        }
        if(s.mapped_count) {
            s.stream.upload(s.mapped.device.data(),s.mapped.host,s.mapped_count);
            gpu::check(launch_mapped_volumes(s.stream.queue,static_cast<int>(s.mapped_count),s.mapped.device.data(),
                buffers->rules.data(),s.mapped_residual.device.data(),tangent?s.mapped_tangent.device.data():nullptr,
                s.failure.device.data()),"CUDA mapped FSI volume");
            s.mapped_residual.download(s.stream,s.residual_size);
            if(tangent)s.mapped_tangent.download(s.stream,s.tangent_size);
        }
        s.failure.download(s.stream,1);
        s.phase=Slot::Phase::pending;
    } catch(...) {
        // A partial enqueue may still refer to pinned memory, but has no
        // valid completion flag for wait() to inspect on a later retry.
        (void)cudaStreamSynchronize(s.stream.queue);
        s.count=0;
        throw;
    }
    if(totals) {
        totals->cells+=s.count+s.mapped_count;
        totals->mapped+=s.mapped_count;
        totals->launches+=(s.count>0)+(s.mapped_count>0);
        totals->upload+=s.stream.h2d-up;
        totals->download+=s.stream.d2h-down;
    }
    return s.count+s.mapped_count;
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

VolumeResult GpuVolumeBatch::result(int slot,std::size_t index,bool mapped) const {
    const auto& s=buffers->slots.at(slot);
    if(s.phase!=Slot::Phase::ready||index>=(mapped?s.mapped_count:s.count))
        throw std::logic_error("CUDA FSI result is unavailable");
    if(mapped) {
        const auto& in=s.mapped.host[index];
        return {nullptr,nullptr,s.mapped_residual.host+in.residual_start,
                s.tangent?s.mapped_tangent.host+in.tangent_start:nullptr};
    }
    return {s.residual.host+index,s.tangent?s.jacobian.host+index:nullptr};
}

std::size_t GpuVolumeBatch::device_bytes() const {
    std::size_t bytes=buffers->rules.bytes();
    for(const auto& s:buffers->slots) bytes+=s.input.device.bytes()+s.residual.device.bytes()+
        s.jacobian.device.bytes()+s.failure.device.bytes()+s.mapped.device.bytes()+
        s.mapped_residual.device.bytes()+s.mapped_tangent.device.bytes();
    return bytes;
}
} // namespace eonsim::fsi_detail
