#pragma once
#include "eonsim/pc_plan.hpp"
#include "../../core/collective_stage.hpp"
#include <petscsf.h>
#include "../linear/fsi_kernels.hpp"
#include <numeric>
#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <unordered_map>

namespace eonsim::nonlinear_detail {

// Route the producer's unreduced COO slots once. Slots 0..3 are (u,p)^2.
// Slots 4..11 are the other eight blocks of (fluid,solid,mesh)^2, row major.
// In particular the two rectangular couplings of any field are independent.
struct NativeFsiCoo {
    using Matrix=PetscOwner<Mat,MatDestroy>;
    using Leaf=PcSchurUpdates::Leaf;
    struct Plan {
        Mat matrix=nullptr;
        std::vector<std::uint32_t> slot,zero,unit;
        std::uint64_t version=0;
    };
    std::array<Plan,16> plans;
    struct Routed {
        std::vector<std::uint32_t> local,remote;
        std::vector<PetscScalar> buffer;
    } routed[16];
    struct Coord { PetscInt block,row,col; };
    bool grouped=false;
    MPI_Comm group_comm=MPI_COMM_NULL;
    std::vector<int> sends,recvs,spos,rpos;
    std::vector<std::uint32_t> send_slot;
    std::vector<PetscScalar> outgoing,incoming;
    // Rows and columns travel only during graph creation. At publication all
    // sixteen fields use one value exchange, with owner-local copies overlapped.
    template<class Lookup>
    void route(MPI_Comm comm,PetscLayout layout,const std::vector<PetscInt>& rows,
               const std::vector<PetscInt>& cols,PetscInt lo,PetscInt hi,
               const Lookup& address,std::vector<Coord>& received) {
        group_comm=comm;
        int size;
        collective::check(comm,MPI_Comm_size(comm,&size));
        sends.resize(size); recvs.resize(size); spos.resize(size+1); rpos.resize(size+1);
        auto owner=[&](PetscInt row) {
            PetscMPIInt rank;
            EONSIM_PETSC(PetscLayoutFindOwner(layout,row,&rank));
            return rank;
        };
        for(auto row:rows) if(row<lo||row>=hi) ++sends[owner(row)];
        collective::check(comm,MPI_Alltoall(sends.data(),1,MPI_INT,recvs.data(),1,MPI_INT,comm));
        long long sum=std::accumulate(recvs.begin(),recvs.end(),0LL);
        int bad=sum>std::numeric_limits<int>::max();
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) throw std::runtime_error("M5 receive count overflow");
        std::partial_sum(sends.begin(),sends.end(),spos.begin()+1);
        std::partial_sum(recvs.begin(),recvs.end(),rpos.begin()+1);
        auto next=spos;
        std::vector<Coord> coords(spos.back());
        send_slot.resize(coords.size());
        outgoing.resize(coords.size());
        incoming.resize(sum);
        received.resize(sum);
        std::size_t base=0;
        for(int k=0;k<16;++k) {
            const auto& ids=plans[k].slot;
            auto& loc=routed[k].local;
            for(std::size_t j=0;j<ids.size();++j) {
                auto id=ids[j];
                auto row=rows[id];
                if(row>=lo&&row<hi) loc.push_back(j);
                else {
                    const auto at=next[owner(row)]++;
                    send_slot[at]=base+j;
                    coords[at]={k,address(row).inner,address(cols[id]).inner};
                }
            }
            base+=ids.size();
        }
        static_assert(sizeof(Coord)==3*sizeof(PetscInt));
        MPI_Datatype triple;
        collective::check(comm,MPI_Type_contiguous(3,MPIU_INT,&triple));
        collective::check(comm,MPI_Type_commit(&triple));
        collective::check(comm,MPI_Alltoallv(coords.data(),sends.data(),spos.data(),triple,
            received.data(),recvs.data(),rpos.data(),triple,comm));
        collective::check(comm,MPI_Type_free(&triple));
        for(std::size_t i=0;i<received.size();++i) routed[received[i].block].remote.push_back(i);
        for(auto& r:routed) r.buffer.resize(r.local.size()+r.remote.size());
    }
    void exchange() {
        const auto start=report?MPI_Wtime():0.;
        for(int k=0;k<16;++k) {
            for(auto i:plans[k].zero) direct[offset[k]+i]=0.;
            for(auto i:plans[k].unit) direct[offset[k]+i]=1.;
        }
        for(std::size_t j=0;j<send_slot.size();++j) outgoing[j]=direct[send_slot[j]];
        MPI_Request request;
        collective::check(group_comm,MPI_Ialltoallv(outgoing.data(),sends.data(),spos.data(),MPIU_SCALAR,
            incoming.data(),recvs.data(),rpos.data(),MPIU_SCALAR,group_comm,&request));
        for(int k=0;k<16;++k) {
            auto& r=routed[k];
            for(std::size_t i=0;i<r.local.size();++i) r.buffer[i]=direct[offset[k]+r.local[i]];
        }
        collective::check(group_comm,MPI_Wait(&request,MPI_STATUS_IGNORE));
        for(auto& r:routed)
            for(std::size_t i=0;i<r.remote.size();++i) r.buffer[r.local.size()+i]=incoming[r.remote[i]];
        if(report) gather_seconds+=MPI_Wtime()-start;
    }
    // In M5 the element scatter writes into contiguous leaf slices directly.
    PetscScalar* direct=nullptr;
    std::size_t offset[16]{};
    std::vector<PetscScalar> scratch;
    const std::vector<PetscScalar>* values=nullptr;
    std::uint64_t version=0;
    unsigned mask=0;
    std::size_t bytes=0;
    double graph_seconds=0,gather_seconds=0,insert_seconds=0;
    bool report=false;

    // A pressure port or a projected trace may occur on a producer rank
    // with no owned unknowns of that field. Ask the owners for both levels
    // of indices, including the constraint mask, without replicating the map.
    struct Address {
        PetscInt field=-1,inner=-1,outer=-1,fixed=0;
    };

    void init(Mat root,const PcBlock& tree,const std::vector<PetscInt>& rows,
              const std::vector<PetscInt>& cols,const std::vector<PetscScalar>& coefficients,
              const std::vector<PetscInt>& constraints,Matrix* outer,Matrix* inner,
              std::vector<std::uint32_t>* permutation=nullptr) {
        const bool flat=permutation!=nullptr;
        const auto start=MPI_Wtime();
        const auto comm=PetscObjectComm((PetscObject)root);
        grouped=flat&&(collective_kernels(comm)&32);
        PetscInt lo,hi;
        EONSIM_PETSC(MatGetOwnershipRange(root,&lo,&hi));
        const auto owned=std::size_t(hi-lo);
        using Index=std::uint32_t;
        int bad=rows.size()!=cols.size()||rows.size()!=coefficients.size()||rows.size()<owned||
            rows.size()>std::numeric_limits<Index>::max()||(grouped&&rows.size()>std::numeric_limits<int>::max())||tree.begin!=lo;
        const auto& fluid=tree.child("fluid");
        const PcBlock* fields[]={&fluid.child("velocity"),&fluid.child("pressure"),&tree.child("solid"),&tree.child("mesh")};
        std::vector<Address> local;
        collective::local_stage(comm,"FSI MatNest owned addresses",[&] { local.resize(owned); });
        for(int k=0;k<4;++k) {
            const auto& f=*fields[k];
            if(f.root_rows.size()!=f.parent_rows.size()) { bad=1; continue; }
            for(std::size_t i=0;i<f.root_rows.size();++i) {
                const auto row=f.root_rows[i];
                if(row<lo||row>=hi||local[row-lo].field!=-1) { bad=1; continue; }
                const PetscInt index=f.begin+static_cast<PetscInt>(i);
                const auto top=k<2?f.parent_rows[i]:index;
                if(k<2&&(top<fluid.begin||std::size_t(top-fluid.begin)>=fluid.root_rows.size()||
                         fluid.root_rows[top-fluid.begin]!=row)) bad=1;
                local[row-lo]={k,index,top,0};
            }
        }
        for(const auto& entry:local) bad|=entry.field<0;
        for(auto row:constraints) {
            if(row<lo||row>=hi) bad=1;
            else local[row-lo].fixed=1;
        }
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
        if(bad) throw std::runtime_error("Native MatNest needs -fsi_coo at graph creation, a complete FSI layout and 32-bit local slots");
        values=&coefficients;
        std::unordered_map<PetscInt,std::size_t> lookup;
        std::vector<PetscInt> remote;
        auto request=[&](PetscInt id) {
            if((id<lo||id>=hi)&&lookup.emplace(id,remote.size()).second) remote.push_back(id);
        };
        std::vector<Address> ghost;
        std::vector<PetscInt> send,recv;
        collective::local_stage(comm,"FSI MatNest ghost addresses",[&] {
            for(auto id:rows) request(id);
            for(auto id:cols) request(id);
            ghost.resize(remote.size());
            send.resize(owned);
            recv.resize(remote.size());
        });
        PetscOwner<PetscSF,PetscSFDestroy> sf;
        PetscLayout layout;
        EONSIM_PETSC(MatGetLayouts(root,&layout,nullptr));
        EONSIM_PETSC(PetscSFCreate(comm,sf.put()));
        EONSIM_PETSC(PetscSFSetGraphLayout(sf.get(),layout,static_cast<PetscInt>(remote.size()),
                                           nullptr,PETSC_COPY_VALUES,remote.data()));
        for(auto member:{&Address::field,&Address::inner,&Address::outer,&Address::fixed}) {
            for(std::size_t k=0;k<owned;++k) send[k]=local[k].*member;
            EONSIM_PETSC(PetscSFBcastBegin(sf.get(),MPIU_INT,send.data(),recv.data(),MPI_REPLACE));
            EONSIM_PETSC(PetscSFBcastEnd(sf.get(),MPIU_INT,send.data(),recv.data(),MPI_REPLACE));
            for(std::size_t k=0;k<ghost.size();++k) ghost[k].*member=recv[k];
        }
        auto address=[&](PetscInt id)->const Address& {
            return id>=lo&&id<hi?local[id-lo]:ghost[lookup.at(id)];
        };
        // Keep only producer indices across all plans. PETSc may permute
        // coordinates during preallocation, so fill one reusable pair per leaf.
        std::vector<PetscInt> ii,jj;
        collective::local_stage(comm,"FSI MatNest slot routing",[&] {
            for(std::size_t k=0;k<rows.size();++k) {
                const auto& a=address(rows[k]);
                const auto& b=address(cols[k]);
                const auto top=[](PetscInt field) { return field<2?0:field-1; };
                const auto index=flat?4*a.field+b.field:a.field<2&&b.field<2?2*a.field+b.field:3+3*top(a.field)+top(b.field);
                auto& plan=plans[index];
                // Reproduce MatZeroRows, not MatZeroRowsColumns. Only the
                // owner's appended diagonal contributes a one after reduction.
                if(a.fixed) (k>=rows.size()-owned?plan.unit:plan.zero).push_back(static_cast<Index>(plan.slot.size()));
                plan.slot.push_back(static_cast<Index>(k));
            }
            std::size_t largest=0;
            for(const auto& plan:plans) largest=std::max(largest,plan.slot.size());
            ii.resize(largest);
            jj.resize(largest);
            if(flat) permutation->resize(rows.size());
            else scratch.resize(largest);
        });
        std::size_t base=0;
        std::vector<Coord> received;
        if(grouped) route(comm,layout,rows,cols,lo,hi,address,received);
        for(int k=0;k<(flat?16:12);++k) {
            auto& plan=plans[k];
            for(std::size_t i=0;i<plan.slot.size();++i) {
                const auto slot=plan.slot[i];
                const auto& a=address(rows[slot]);
                const auto& b=address(cols[slot]);
                ii[i]=flat||k<4?a.inner:a.outer;
                jj[i]=flat||k<4?b.inner:b.outer;
                if(flat) (*permutation)[slot]=static_cast<Index>(base+i);
            }
            auto& block=flat?outer[k]:k<4?inner[k]:outer[k-3];
            const auto& group=k<4?fluid:tree;
            const auto& r=flat?*fields[k/4]:group.split(k<4?k/2:(k-3)/3);
            const auto& c=flat?*fields[k%4]:group.split(k<4?k%2:(k-3)%3);
            EONSIM_PETSC(MatCreate(comm,block.put()));
            plan.matrix=block.get();
            EONSIM_PETSC(MatSetSizes(plan.matrix,r.root_rows.size(),c.root_rows.size(),r.global,c.global));
            EONSIM_PETSC(MatSetType(plan.matrix,MATAIJ));
            std::size_t entries=plan.slot.size();
            if(grouped) {
                auto& t=routed[k];
                entries=t.buffer.size();
                if(entries>ii.size()) { ii.resize(entries); jj.resize(entries); }
                std::size_t j=0;
                for(auto i:t.local) { ii[j]=ii[i]; jj[j]=jj[i]; ++j; }
                for(auto i:t.remote) { ii[j]=received[i].row; jj[j]=received[i].col; ++j; }
                EONSIM_PETSC(MatSetOption(plan.matrix,MAT_NO_OFF_PROC_ENTRIES,PETSC_TRUE));
            }
            EONSIM_PETSC(MatSetPreallocationCOO(plan.matrix,static_cast<PetscCount>(entries),ii.data(),jj.data()));
            EONSIM_PETSC(MatSetOption(plan.matrix,MAT_NEW_NONZERO_LOCATION_ERR,PETSC_TRUE));
            if(flat) {
                offset[k]=base;
                base+=plan.slot.size();
                std::vector<Index>().swap(plan.slot);
            }
            bytes+=(plan.slot.capacity()+plan.unit.capacity()+plan.zero.capacity())*sizeof(Index);
        }
        bytes+=scratch.capacity()*sizeof(PetscScalar)+(rows.capacity()+cols.capacity())*sizeof(PetscInt);
        graph_seconds=MPI_Wtime()-start;
    }

    void next() {
        ++version;
        mask=0;
        gather_seconds=insert_seconds=0.;
        if(grouped) exchange();
    }

    Mat publish(int k) {
        auto& plan=plans[k];
        if(plan.version==version) return plan.matrix;
        const auto start=report?MPI_Wtime():0.;
        auto* target=direct?direct+offset[k]:scratch.data();
        if(!direct) {
            const auto* data=values->data();
            for(std::size_t i=0;i<plan.slot.size();++i) target[i]=data[plan.slot[i]];
        }
        if(grouped) target=routed[k].buffer.data();
        else {
            for(auto i:plan.zero) target[i]=0.;
            for(auto i:plan.unit) target[i]=1.;
        }
        const auto gathered=report?MPI_Wtime():0.;
        EONSIM_PETSC(MatSetValuesCOO(plan.matrix,target,INSERT_VALUES));
        plan.version=version;
        mask|=1u<<k;
        if(report) {
            gather_seconds+=gathered-start;
            insert_seconds+=MPI_Wtime()-gathered;
        }
        return plan.matrix;
    }

    Mat get(Leaf field) {
        // Structure and ALE diagonal slots in the 3x3 root are 4 and 8.
        return publish(field==Leaf::Solid?7:field==Leaf::Mesh?11:static_cast<int>(field));
    }
};
}
