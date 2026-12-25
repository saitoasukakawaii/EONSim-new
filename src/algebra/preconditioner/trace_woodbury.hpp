#pragma once
#include "pc_internal.hpp"
#include <petscblaslapack.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace eonsim::pc_detail {
// H = H_base + T U^T, D = C T, V = B^T U.  The pressure RHS loses
// D U^T wall at the same time as the pressure matrix loses D V^T.
// Only the k-by-k factor is replicated. Q is the current pressure PC.
struct TraceWoodbury {
    static constexpr int cap=12;
    int dim=0;
    bool prepared=false;
    PetscReal condition=0.;

    Vec basis(int i) const {return columns[i].u.get();}
    Vec difference(int i) const {return columns[i].t.get();}

    void reset(MPI_Comm communicator) {
        comm=communicator;
        columns={};
        dim=0;
        prepared=false;
        condition=0.;
        shifts={};
        force_failed=false;
    }

    void add(Mat b,Mat c,Vec u,Vec t) {
        PetscInt m,n,r,s,nu,nt;
        EONSIM_PETSC(MatGetLocalSize(b,&m,&n));
        EONSIM_PETSC(MatGetLocalSize(c,&r,&s));
        EONSIM_PETSC(VecGetLocalSize(u,&nu));
        EONSIM_PETSC(VecGetLocalSize(t,&nt));
        common_check(comm,dim<cap&&m==s&&n==r&&m==nu&&m==nt,"invalid trace correction layout");
        auto& col=columns[dim];
        EONSIM_PETSC(VecDuplicate(u,col.u.put()));
        EONSIM_PETSC(VecDuplicate(t,col.t.put()));
        EONSIM_PETSC(VecCopy(u,col.u.get()));
        EONSIM_PETSC(VecCopy(t,col.t.get()));
        EONSIM_PETSC(MatCreateVecs(b,col.v.put(),nullptr));
        EONSIM_PETSC(MatCreateVecs(c,nullptr,col.d.put()));
        EONSIM_PETSC(VecDuplicate(col.d.get(),col.qd.put()));
        EONSIM_PETSC(MatMultTranspose(b,u,col.v.get()));
        EONSIM_PETSC(MatMult(c,t,col.d.get()));
        ++dim;
        prepared=false;
    }

    void finish() {
        // The first physical pressure solve after a PC refresh sets up Q.
        // Do not sample it during construction of the Schur approximation.
        prepared=false;
        condition=0.;
        shifts={};
        force_failed=false;
    }

    // Never diverge on a local array error. Vote with the pressure moments
    // in correct() before any rank advances to another application of Q.
    PetscErrorCode force(Vec wall) {
        force_failed=false;
        for(int i=0;i<dim;++i)
            if(dot(basis(i),wall,shifts[i],nullptr)) force_failed=true;
        return PETSC_SUCCESS;
    }

    PetscErrorCode correct(PC pc,Vec y,bool optional_shared=false) {
        PetscFunctionBeginUser;
        if(!dim) PetscFunctionReturn(PETSC_SUCCESS);
        // y = Q b_base. Add QD (I - V^T QD)^-1 (V^T y - U^T wall).
        PetscScalar delta[cap]{};
        PetscReal bound=0.;
        const auto error=moments(pc,y,force_failed,shifts.data(),delta,bound);
        shifts={};
        force_failed=false;
        PetscCall(error);
        if(!prepared) {
            PetscCall(prepare(pc,optional_shared));
            if(!dim) PetscFunctionReturn(PETSC_SUCCESS); // y is still Q b_base
        }
        PetscCall(solve(delta));
        Vec images[cap]{};
        for(int i=0;i<dim;++i) {
            images[i]=columns[i].qd.get();
            bound+=std::abs(delta[i])*columns[i].bound;
        }
        PetscCheck(std::isfinite(bound),comm,PETSC_ERR_FP,"Nonfinite trace correction bound");
        PetscCall(VecMAXPY(y,dim,delta,images));
        PetscFunctionReturn(PETSC_SUCCESS);
    }

private:
    using Vector=PetscOwner<Vec,VecDestroy>;
    struct Column {
        Vector u,t,v,d,qd;
        PetscReal bound=0.;
    };
    MPI_Comm comm=MPI_COMM_NULL;
    std::array<Column,cap> columns;
    std::array<PetscScalar,cap> shifts{};
    bool force_failed=false;
    PetscScalar lu[cap*cap]{};
    PetscBLASInt pivots[cap]{};

    // The optional norm bounds the final vector update without a second
    // collective. Compute it while visiting the first column of V.
    static PetscErrorCode dot(Vec a,Vec b,PetscScalar& value,PetscReal* bound) {
        PetscInt n=0,m=0;
        if(VecGetLocalSize(a,&n)||VecGetLocalSize(b,&m)||n!=m) return PETSC_ERR_ARG_SIZ;
        const PetscScalar *x=nullptr,*y=nullptr;
        auto status=VecGetArrayRead(a,&x);
        if(status) return status;
        status=VecGetArrayRead(b,&y);
        if(!status) {
            PetscScalar sum=0.;
            if(bound) {
                PetscReal norm=0.;
#ifdef _OPENMP
#pragma omp simd reduction(+:sum,norm)
#endif
                for(PetscInt i=0;i<n;++i) {
                    sum+=x[i]*y[i];
                    norm+=std::abs(y[i]);
                }
                *bound=norm;
            } else {
#ifdef _OPENMP
#pragma omp simd reduction(+:sum)
#endif
                for(PetscInt i=0;i<n;++i) sum+=x[i]*y[i];
            }
            value=sum;
            status=VecRestoreArrayRead(b,&y);
        }
        const auto restore=VecRestoreArrayRead(a,&x);
        return status?status:restore;
    }

    PetscErrorCode moments(PC pc,Vec y,bool failed,const PetscScalar* shift,PetscScalar* result,
                           PetscReal& bound) const {
        PetscFunctionBeginUser;
        PCFailedReason failure=PC_NOERROR;
        PetscScalar local[cap+2]{},global[cap+2]{};
        if(failed||PCGetFailedReason(pc,&failure)||failure!=PC_NOERROR) local[dim+1]=1.;
        else for(int i=0;i<dim;++i) {
            if(dot(columns[i].v.get(),y,local[i],i?nullptr:&local[dim])) local[dim+1]=1.;
            if(shift) local[i]-=shift[i];
        }
        PetscCallMPI(MPI_Allreduce(local,global,dim+2,MPIU_SCALAR,MPI_SUM,comm));
        PetscCheck(global[dim+1]==0.,comm,PETSC_ERR_LIB,"Failed pressure PC or invalid trace vectors");
        for(int i=0;i<=dim;++i)
            PetscCheck(std::isfinite(global[i]),comm,PETSC_ERR_FP,"Nonfinite trace pressure projection");
        std::copy_n(global,dim,result);
        bound=global[dim];
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode solve(PetscScalar* x) const {
        PetscFunctionBeginUser;
        const PetscBLASInt k=dim,one=1;
        PetscBLASInt info=0;
        LAPACKgetrs_("N",&k,&one,lu,&k,pivots,x,&k,&info);
        PetscCheck(!info,comm,PETSC_ERR_LIB,"Pressure Woodbury solve failed");
        for(int i=0;i<dim;++i)
            PetscCheck(std::isfinite(x[i]),comm,PETSC_ERR_FP,"Nonfinite pressure Woodbury coefficient");
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode prepare(PC pc,bool optional_shared) {
        PetscFunctionBeginUser;
        PetscReal norm=0.,inverse=0.;
        for(int j=0;j<dim;++j) {
            auto& col=columns[j];
            const auto status=PCApply(pc,col.d.get(),col.qd.get());
            auto* a=lu+j*dim;
            // Include the failure vote before starting the next PCApply.
            PetscCall(moments(pc,col.qd.get(),status!=PETSC_SUCCESS,nullptr,a,col.bound));
            PetscReal sum=0.;
            for(int i=0;i<dim;++i) {
                a[i]=(i==j?1.:0.)-a[i];
                sum+=std::abs(a[i]);
            }
            norm=std::max(norm,sum);
        }
        const PetscBLASInt k=dim;
        PetscBLASInt info=0;
        LAPACKgetrf_(&k,&k,lu,&k,pivots,&info);
        PetscCheck(info>=0,comm,PETSC_ERR_LIB,"Invalid pressure Woodbury factorization");
        bool valid=!info;
        for(int j=0;valid&&j<dim;++j) {
            PetscScalar unit[cap]{};
            unit[j]=1.;
            const PetscBLASInt one=1;
            LAPACKgetrs_("N",&k,&one,lu,&k,pivots,unit,&k,&info);
            PetscCheck(!info,comm,PETSC_ERR_LIB,"Pressure Woodbury inverse estimate failed");
            PetscReal sum=0.;
            for(int i=0;i<dim;++i) sum+=std::abs(unit[i]);
            valid=std::isfinite(sum);
            inverse=std::max(inverse,sum);
        }
        // Also reject near cancellation of I in every column, which
        // a relative condition number alone would miss even for k=1.
        condition=norm*inverse;
        valid=valid&&condition>0.&&std::max(norm,1.)*inverse <
              1./std::sqrt(std::numeric_limits<PetscReal>::epsilon());
        if(optional_shared) {
            // Reject only the optional shared projection, never a failed Q.
            // The wall moment has not yet been applied to the pressure RHS.
            int ok=valid,all=0;
            PetscCallMPI(MPI_Allreduce(&ok,&all,1,MPI_INT,MPI_MIN,comm));
            if(!all) {
                PetscCall(PetscPrintf(comm,"trace_shared rank=0 fallback=unstable_projection requested=%d\n",dim));
                dim=0;
                PetscFunctionReturn(PETSC_SUCCESS);
            }
        } else PetscCheck(valid,comm,PETSC_ERR_MAT_LU_ZRPVT,"Unstable pressure Woodbury matrix");
        prepared=true;
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};
} // namespace eonsim::pc_detail
