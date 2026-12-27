#pragma once
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <petscsf.h>
#include <limits>

namespace eonsim::nonlinear_detail {
// 1=history 2=verified residual 4=SIMD 8=persistent halo 16=lower sweep
// 32=owner COO 64=load probes 128=AMG smoother 256=ICC 512=adaptive SIMD 1024=cell runs
// 2048=AIJ/Arnoldi slabs 4096=COO spans 8192=Compact transfers 16384=ICC traversal
// 32768=Arnoldi update with measured norm and normalized basis copy
inline PetscInt fsi_kernels() {
    PetscInt mask=0;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_fsi_accel",&mask,nullptr));
    return mask;
}
inline PetscInt collective_kernels(MPI_Comm comm) {
    const auto k=fsi_kernels();
    PetscInt pair[]={k,~k};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,pair,2,MPIU_INT,MPI_MAX,comm));
    if(pair[0]!=~pair[1]||k<0||k>65535) throw std::runtime_error("Invalid collective FSI kernel selection");
    return k;
}

// Fine-grid correction for a retained PC. The hierarchy stays untouched.
// A zero diagonal yields no update in that component (VecReciprocal).
struct FineJacobi {
    PetscOwner<Vec,VecDestroy> weight;
    bool active=false;
    void update(Mat a,Vec prototype) {
        if(!weight.get()) EONSIM_PETSC(VecDuplicate(prototype,weight.put()));
        EONSIM_PETSC(MatGetDiagonal(a,weight.get()));
        EONSIM_PETSC(VecReciprocal(weight.get()));
        EONSIM_PETSC(VecScale(weight.get(),.5));
        active=true;
    }
    PetscErrorCode correct(Mat a,Vec rhs,Vec x,Vec tmp) const {
        if(!active) return PETSC_SUCCESS;
        PetscCall(MatMult(a,x,tmp));
        PetscCall(VecAYPX(tmp,-1.,rhs));
        PetscCall(VecPointwiseMult(tmp,tmp,weight.get()));
        PetscCall(VecAXPY(x,1.,tmp));
        return PETSC_SUCCESS;
    }
};

// Fixed MPI endpoints and stable buffers, including ranks with only incoming
// traffic. Use a private communicator so simultaneous PCs never share tags.
struct FixedExchange {
    MPI_Comm channel=MPI_COMM_NULL;
    std::vector<MPI_Request> requests,reverse_requests;
    std::vector<PetscInt> source;
    std::vector<PetscScalar> send,recv;
    FixedExchange()=default;
    FixedExchange(const FixedExchange&)=delete;
    ~FixedExchange() {
        for(auto& r:requests) if(r!=MPI_REQUEST_NULL) MPI_Request_free(&r);
        for(auto& r:reverse_requests) if(r!=MPI_REQUEST_NULL) MPI_Request_free(&r);
        if(channel!=MPI_COMM_NULL) MPI_Comm_free(&channel);
    }
    // Return the permutation from original ghost index to grouped receive index.
    [[nodiscard]] std::vector<PetscInt> build(MPI_Comm comm,const std::vector<PetscSFNode>& nodes,
                                               bool bidirectional=false) {
        collective::check(comm,MPI_Comm_dup(comm,&channel));
        int n;
        collective::check(comm,MPI_Comm_size(comm,&n));
        std::vector<int> in,out,si,so;
        collective::local_stage(comm,"Fixed exchange layout",[&] {
            if(nodes.size()>std::numeric_limits<int>::max()) throw std::length_error("Halo exceeds MPI count range");
            in.resize(n); out.resize(n); si.resize(n+1); so.resize(n+1);
            for(auto v:nodes) {
                if(v.rank<0||v.rank>=n) throw std::runtime_error("Invalid halo owner rank");
                ++in[v.rank];
            }
        });
        collective::check(comm,MPI_Alltoall(in.data(),1,MPI_INT,out.data(),1,MPI_INT,comm));
        std::vector<PetscInt> perm,ids;
        collective::local_stage(comm,"Fixed exchange buffers",[&] {
            for(int r=0;r<n;++r) {
                if(out[r]>std::numeric_limits<int>::max()-so[r]) throw std::length_error("Halo exceeds MPI displacement range");
                si[r+1]=si[r]+in[r];
                so[r+1]=so[r]+out[r];
            }
            auto next=si;
            perm.resize(nodes.size()); ids.resize(nodes.size());
            for(std::size_t i=0;i<nodes.size();++i) {
                perm[i]=next[nodes[i].rank]++;
                ids[perm[i]]=nodes[i].index;
            }
            source.resize(so.back());
            send.resize(source.size());
            recv.resize(nodes.size());
            requests.reserve(2u*n);
            if(bidirectional) reverse_requests.reserve(2u*n);
        });
        collective::check(comm,MPI_Alltoallv(ids.data(),in.data(),si.data(),MPIU_INT,
            source.data(),out.data(),so.data(),MPIU_INT,comm));
        for(int r=0;r<n;++r) {
            if(in[r]) {
                requests.push_back(MPI_REQUEST_NULL);
                collective::check(comm,MPI_Recv_init(recv.data()+si[r],in[r],MPIU_SCALAR,r,0,channel,&requests.back()));
                if(bidirectional) {
                    reverse_requests.push_back(MPI_REQUEST_NULL);
                    collective::check(comm,MPI_Send_init(recv.data()+si[r],in[r],MPIU_SCALAR,r,1,channel,&reverse_requests.back()));
                }
            }
            if(out[r]) {
                requests.push_back(MPI_REQUEST_NULL);
                collective::check(comm,MPI_Send_init(send.data()+so[r],out[r],MPIU_SCALAR,r,0,channel,&requests.back()));
                if(bidirectional) {
                    reverse_requests.push_back(MPI_REQUEST_NULL);
                    collective::check(comm,MPI_Recv_init(send.data()+so[r],out[r],MPIU_SCALAR,r,1,channel,&reverse_requests.back()));
                }
            }
        }
        return perm;
    }
    void start(const PetscScalar* x) {
        for(std::size_t i=0;i<source.size();++i) send[i]=x[source[i]];
        start_packed();
    }
    // The GPU path scatters directly into the stable host send buffer.
    void start_packed() {
        if(!requests.empty()) collective::check(channel,MPI_Startall(requests.size(),requests.data()));
    }
    void finish() {
        if(!requests.empty()) collective::check(channel,MPI_Waitall(requests.size(),requests.data(),MPI_STATUSES_IGNORE));
    }
    // Partial assembly returns summed ghost rows to their owners. Each
    // owner consumes one entry per requesting peer, in stable rank order.
    void reverse_packed() {
        if(reverse_requests.empty()) return;
        collective::check(channel,MPI_Startall(reverse_requests.size(),reverse_requests.data()));
        collective::check(channel,MPI_Waitall(reverse_requests.size(),reverse_requests.data(),MPI_STATUSES_IGNORE));
    }
};
}
