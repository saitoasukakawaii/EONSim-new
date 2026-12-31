#pragma once
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <petscsf.h>
#include "nest_product.hpp"
#include <algorithm>

namespace eonsim::nonlinear_detail {
// A row of D contains the most recent verified Newton corrections.
// Only the halo graph and scratch storage survive an application. Never
// retain pointers into a Jacobian across assembly, even with a fixed graph.
template<int width> class ColumnProduct {
public:
    ColumnProduct()=default;
    ColumnProduct(const ColumnProduct&)=delete;
    ColumnProduct& operator=(const ColumnProduct&)=delete;
    ~ColumnProduct() {
        halo={};
        if(row_type!=MPI_DATATYPE_NULL) MPI_Type_free(&row_type);
    }

    // False on unsupported matrices/layouts: the caller must use MatMult.
    bool apply(Mat a,const Vec* directions,const Vec* images);
private:
    using Row=std::array<PetscScalar,width>;
    static_assert(sizeof(Row)==width*sizeof(PetscScalar));
    struct Csr {
        Mat block=nullptr;
        PetscInt rows=0;
        const PetscInt *offsets=nullptr,*columns=nullptr;
        const PetscScalar* values=nullptr;
        PetscBool available=PETSC_FALSE;
        bool open(Mat a) {
            block=a;
            EONSIM_PETSC(MatGetRowIJ(a,0,PETSC_FALSE,PETSC_FALSE,&rows,&offsets,&columns,&available));
            if(available) EONSIM_PETSC(MatSeqAIJGetArrayRead(a,&values));
            return available;
        }
        ~Csr() {
            if(available) {
                (void)MatSeqAIJRestoreArrayRead(block,&values);
                (void)MatRestoreRowIJ(block,0,PETSC_FALSE,PETSC_FALSE,&rows,&offsets,&columns,&available);
            }
        }
        template<bool Add>
        void multiply(const Row* x,Row* y) const noexcept {
            for(PetscInt i=0;i<rows;++i) {
                const auto begin=offsets[i],end=offsets[i+1];
                if(Add&&begin==end) continue;
                Row sum{};
                // Match MPIAIJ's MatMultAdd: start from the owned product
                // before adding remote entries, not from another zero.
                if constexpr(Add) sum=y[i];
                for(PetscInt p=begin;p<end;++p) {
                    const auto& d=x[columns[p]];
                    for(int k=0;k<width;++k) sum[k]+=values[p]*d[k];
                }
                y[i]=sum;
            }
        }
    };
    MPI_Datatype row_type=MPI_DATATYPE_NULL;
    PetscOwner<PetscSF,PetscSFDestroy> halo;
    PetscObjectId matrix_id=0;
    std::vector<PetscInt> ghosts;
    std::vector<Row> owned,remote,product;
};

template<int width> inline bool ColumnProduct<width>::apply(Mat a,const Vec* directions,const Vec* images) {
    if(auto* split=NestProduct::find(a)) {
        // M5 packs at most six scalars per row. Preserve the vectorized
        // four-column panel and its checked exchange for both halves of H4+P4.
        if constexpr(width==8) {
            split->apply<4>(directions,images,true);
            split->apply<4>(directions+4,images+4,true);
        } else split->apply<width>(directions,images,true);
        return true;
    }
    const auto object=reinterpret_cast<PetscObject>(a);
    const auto comm=PetscObjectComm(object);
    PetscBool seq=PETSC_FALSE,mpi=PETSC_FALSE,assembled=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(object,MATSEQAIJ,&seq));
    EONSIM_PETSC(PetscObjectTypeCompare(object,MATMPIAIJ,&mpi));
    EONSIM_PETSC(MatAssembled(a,&assembled));
    PetscInt start=0,end=0,first=0,last=0;
    bool supported=assembled&&(seq||mpi);
    if(supported) {
        EONSIM_PETSC(MatGetOwnershipRange(a,&start,&end));
        EONSIM_PETSC(MatGetOwnershipRangeColumn(a,&first,&last));
        const auto matches=[&](Vec v) {
            PetscInt lo=0,hi=0;
            PetscBool cpu=PETSC_FALSE;
            EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(v),mpi?VECMPI:VECSEQ,&cpu));
            EONSIM_PETSC(VecGetOwnershipRange(v,&lo,&hi));
            return cpu&&lo==start&&hi==end;
        };
        supported=start==first&&end==last;
        for(int k=0;k<width&&supported;++k) supported=matches(directions[k])&&matches(images[k]);
    }
    Mat diagonal=a,off=nullptr;
    const PetscInt* columns=nullptr;
    PetscInt count=0;
    if(supported&&mpi) {
        EONSIM_PETSC(MatMPIAIJGetSeqAIJ(a,&diagonal,&off,&columns));
        EONSIM_PETSC(MatGetLocalSize(off,nullptr,&count));
    }
    Csr local,other;
    const auto n=static_cast<std::size_t>(end-start);
    const auto ng=static_cast<std::size_t>(count);
    supported=supported&&local.open(diagonal)&&local.rows==end-start&&
        (!mpi||((!count||columns)&&other.open(off)&&other.rows==end-start));
    PetscObjectId id=0;
    EONSIM_PETSC(PetscObjectGetId(object,&id));
    // Ghost order can change even if the number of remote columns is fixed.
    // One collective decides both eligibility and whether all ranks rebuild.
    constexpr int fallback=1,rebuild=2;
    int decision=0,request=0;
    if(!supported) request=fallback;
    else if(id!=matrix_id||owned.size()!=n||(mpi&&(!halo.get()||ng!=ghosts.size()||
            (ng&&!std::equal(ghosts.begin(),ghosts.end(),columns))))) request=rebuild;
    collective::check(comm,MPI_Allreduce(&request,&decision,1,MPI_INT,MPI_BOR,comm));
    if(decision&fallback) return false;
    if(decision&rebuild) {
        collective::local_stage(comm,"H4 packed product",[&] {
            owned.resize(n);
            product.resize(n);
            remote.resize(ng);
            ghosts.resize(ng);
            if(ng) std::copy_n(columns,ng,ghosts.begin());
        });
        halo={};
        if(mpi) {
            if(row_type==MPI_DATATYPE_NULL) {
                collective::check(comm,MPI_Type_contiguous(width,MPIU_SCALAR,&row_type));
                collective::check(comm,MPI_Type_commit(&row_type));
            }
            PetscLayout layout=nullptr;
            EONSIM_PETSC(MatGetLayouts(a,nullptr,&layout));
            EONSIM_PETSC(PetscSFCreate(comm,halo.put()));
            EONSIM_PETSC(PetscSFSetGraphLayout(halo.get(),layout,count,nullptr,PETSC_COPY_VALUES,columns));
        }
        matrix_id=id;
    }
    for(int k=0;k<width;++k) {
        const PetscScalar* d=nullptr;
        EONSIM_PETSC(VecGetArrayRead(directions[k],&d));
        for(std::size_t i=0;i<n;++i) owned[i][k]=d[i];
        EONSIM_PETSC(VecRestoreArrayRead(directions[k],&d));
    }
    // The local loop cannot throw or enter MPI while the broadcast is active.
    if(mpi) EONSIM_PETSC(PetscSFBcastBegin(halo.get(),row_type,owned.data(),remote.data(),MPI_REPLACE));
    local.template multiply<false>(owned.data(),product.data());
    if(mpi) {
        EONSIM_PETSC(PetscSFBcastEnd(halo.get(),row_type,owned.data(),remote.data(),MPI_REPLACE));
        other.template multiply<true>(remote.data(),product.data());
    }
    for(int k=0;k<width;++k) {
        PetscScalar* out=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(images[k],&out));
        for(std::size_t i=0;i<n;++i) out[i]=product[i][k];
        EONSIM_PETSC(VecRestoreArrayWrite(images[k],&out));
    }
    return true;
}
class HistoryProduct {
    ColumnProduct<1> h1;
    ColumnProduct<2> h2;
    ColumnProduct<3> h3;
    ColumnProduct<4> h4;
    ColumnProduct<5> h5;
    ColumnProduct<6> h6;
    ColumnProduct<8> h8;
public:
    static constexpr int width=4;
    bool apply(Mat a,const Vec* x,const Vec* y,int n=width) {
        switch(n) {
            case 1: return h1.apply(a,x,y);
            case 2: return h2.apply(a,x,y);
            case 3: return h3.apply(a,x,y);
            case 4: return h4.apply(a,x,y);
            case 5: return h5.apply(a,x,y);
            case 6: return h6.apply(a,x,y);
            case 8: return h8.apply(a,x,y);
            default: return false;
        }
    }
};
}
