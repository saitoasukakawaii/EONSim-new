#pragma once
#include "../../core/gpu_device.hpp"
#include "../../core/gpu_memory.hpp"
#include "../../core/collective_stage.hpp"
#include "eonsim/linear_system.hpp"

namespace eonsim::gpu {
struct SparseStorage {
    std::size_t nnz=0,slots=0,permuted=0,blocks=0;
    std::size_t narrow_slots=0,column_bytes=0,column_slots=0,shared_blocks=0;
    SparseStorage& operator+=(const SparseStorage& v) {
        nnz+=v.nnz;
        slots+=v.slots;
        permuted+=v.permuted;
        blocks+=v.blocks;
        narrow_slots+=v.narrow_slots;
        column_bytes+=v.column_bytes;
        column_slots+=v.column_slots;
        shared_blocks+=v.shared_blocks;
        return *this;
    }
};

// Never enter the next halo exchange or reduction with an unreported local
// allocation/launch failure. On a single rank these boundaries are free.
struct Team {
    MPI_Comm comm;
    int size=1;
    const SellOptions sell;
    explicit Team(MPI_Comm c,SellOptions layout={}):comm(c),sell(layout) {
        collective::check(comm,MPI_Comm_size(comm,&size));
    }
    template<class F> void local(const char* stage,F&& f) const {
        if(size==1) f();
        else collective::local_stage(comm,stage,std::forward<F>(f));
    }
};

// Descriptors and device memory are scoped to this KSP and its stream.
// prepare() is collective. apply() consumes and produces only owned vectors.
class DeviceOperator {
protected:
    const Team& team;
    Stream& stream;
    DeviceOperator(const Team& t,Stream& s):team(t),stream(s) {}
public:
    virtual ~DeviceOperator()=default;
    virtual void prepare(Mat matrix,Vec prototype)=0;
    virtual void apply(double* x,double* y)=0;
    virtual std::size_t bytes() const=0;
    virtual const char* name() const=0;
    bool rebuilt=false,refreshed=false;
    PetscInt products=0;
    std::size_t halo_bytes=0;
};
} // namespace eonsim::gpu
