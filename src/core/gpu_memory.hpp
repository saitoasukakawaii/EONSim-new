#pragma once
#include <cuda_runtime_api.h>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace eonsim::gpu {
inline void check(cudaError_t error,const char* operation) {
    if(error!=cudaSuccess)
        throw std::runtime_error(std::string(operation)+": "+cudaGetErrorString(error));
}

// A session may share a host thread with other CUDA users. Its resources and
// work always belong to the selected device. Restore the caller's selection.
class DeviceScope {
    int prior=-1;
public:
    explicit DeviceScope(int device) {
        int current;
        check(cudaGetDevice(&current),"cudaGetDevice");
        if(current!=device) {
            check(cudaSetDevice(device),"cudaSetDevice");
            prior=current;
        }
    }
    ~DeviceScope() { if(prior>=0) (void)cudaSetDevice(prior); }
    DeviceScope(const DeviceScope&)=delete;
};

template<class T,auto destroy>
struct Handle {
    T value=nullptr;
    Handle()=default;
    Handle(const Handle&)=delete;
    ~Handle() { if(value) (void)destroy(value); }
    operator T() const { return value; }
};

template<class T>
class Buffer {
    T* ptr=nullptr;
    std::size_t size_=0;
public:
    Buffer()=default;
    Buffer(const Buffer&)=delete;
    ~Buffer() { if(ptr) (void)cudaFree(ptr); }
    T* data() const { return ptr; }
    std::size_t bytes() const { return sizeof(T)*size_; }
    void reserve(std::size_t count) {
        if(count<=size_) return;
        if(count>std::numeric_limits<std::size_t>::max()/sizeof(T))
            throw std::length_error("CUDA buffer size overflow");
        if(ptr) check(cudaFree(std::exchange(ptr,nullptr)),"cudaFree");
        size_=0;
        check(cudaMalloc(reinterpret_cast<void**>(&ptr),count*sizeof(T)),"cudaMalloc");
        size_=count;
    }
};

struct Stream {
    Handle<cudaStream_t,cudaStreamDestroy> queue;
    std::size_t h2d=0,d2h=0;
    Stream() {
        check(cudaStreamCreateWithFlags(&queue.value,cudaStreamNonBlocking),"cudaStreamCreateWithFlags");
    }
    void wait() const { check(cudaStreamSynchronize(queue),"cudaStreamSynchronize"); }
    // Only host memory retained by the caller until wait() may be borrowed.
    template<class T> void upload(T* dst,const T* src,std::size_t n) {
        if(!n) return;
        check(cudaMemcpyAsync(dst,src,n*sizeof(T),cudaMemcpyHostToDevice,queue),"CUDA upload");
        h2d+=n*sizeof(T);
    }
    template<class T> void download(T* dst,const T* src,std::size_t n) {
        if(!n) return;
        check(cudaMemcpyAsync(dst,src,n*sizeof(T),cudaMemcpyDeviceToHost,queue),"CUDA download");
        d2h+=n*sizeof(T);
    }
    void copy(double* dst,const double* src,std::size_t n) const {
        if(n) check(cudaMemcpyAsync(dst,src,n*sizeof(double),cudaMemcpyDeviceToDevice,queue),"CUDA copy");
    }
    void zero(double* dst,std::size_t n) const {
        if(n) check(cudaMemsetAsync(dst,0,n*sizeof(double),queue),"cudaMemsetAsync");
    }
};
} // namespace eonsim::gpu
