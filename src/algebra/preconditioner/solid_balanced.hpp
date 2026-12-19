#pragma once
// Private PETSc shell for the solid principal block. No full-system vectors,
// rank indicators or persistent pointers into the caller's matrix storage.
#include "pc_internal.hpp"
#include "../fsi_profile.hpp"
#include <limits>
#include <petscblaslapack.h>
#include <algorithm>
#include <array>
#include <cmath>

namespace eonsim::pc_detail::balanced {
constexpr int cap=BalancedOptions::cap;
using Vector=PetscOwner<Vec,VecDestroy>;
// Eight independent compensated streams break the scalar dependency chain.
// Do not enable reassociation or fast-math. Include the pending correction
// when reducing the lanes, including for very short owner ranges.
inline PetscScalar compensated_dot(const PetscScalar* q,const PetscScalar* x,PetscInt n) {
    constexpr int lanes=8;
    PetscScalar sums[lanes]{},lost[lanes]{};
    PetscInt i=0;
    for(;i<=n-lanes;i+=lanes) {
#ifdef _OPENMP
#pragma omp simd
#endif
        for(int t=0;t<lanes;++t) {
            const PetscScalar term=q[i+t]*x[i+t]-lost[t],next=sums[t]+term;
            lost[t]=(next-sums[t])-term;
            sums[t]=next;
        }
    }
    // The executable requires real double PETSc scalars.
    long double total=0;
    for(int t=0;t<lanes;++t) total+=static_cast<long double>(sums[t])-lost[t];
    for(;i<n;++i) total+=static_cast<long double>(q[i])*x[i];
    return static_cast<PetscScalar>(total);
}
struct State {
    PetscLogEvent build_event=-1,base_event=-1,local_event=-1,reduce_event=-1,update_event=-1;
    PetscInt closed=0;
    BalancedOptions options;
    bool report=false,ready=false;
    PetscInt generation=0,rows=0,global=0,begin=0;
    PetscOwner<PC,PCDestroy> base;
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> seeds;
    Vector work;
    std::array<Vector,cap> extra,left,image;
    // z borrows the initial modes from seeds and all subsequent ones from extra.
    // image holds AZ in direct mode, and (I-QA)BAZ in packed mode.
    Vec z[cap]{},l[cap]{},r[cap]{};
    PetscScalar lu[cap*cap]{};
    PetscBLASInt pivots[cap]{},dim=0;
    PetscReal condition=0.;

    PetscErrorCode solve(PetscScalar* rhs,PetscBLASInt columns) {
        PetscFunctionBeginUser;
        PetscBLASInt info=0;
        LAPACKgetrs_("N",&dim,&columns,lu,&dim,pivots,rhs,&dim,&info);
        PetscCheck(!info,PETSC_COMM_SELF,PETSC_ERR_LIB,"Balanced solid coarse solve failed");
        for(int i=0;i<dim*columns;++i)
            PetscCheck(!PetscIsInfOrNanScalar(rhs[i]),PETSC_COMM_SELF,PETSC_ERR_FP,
                       "Nonfinite balanced solid coefficient");
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode factor(MPI_Comm comm) {
        PetscFunctionBeginUser;
        // E=Z^T A Z, L=A^T Z. Neither A nor the base PC has to be symmetric.
        // Batch E and L^T BAZ together. Each rank factors the same small E.
        PetscScalar coupling[cap*cap]{};
        for(int j=0;j<dim;++j) {
            PetscCall(VecMDotBegin(z[j],dim,l,lu+j*dim));
            if(options.packed) PetscCall(VecMDotBegin(r[j],dim,l,coupling+j*dim));
        }
        for(int j=0;j<dim;++j) {
            PetscCall(VecMDotEnd(z[j],dim,l,lu+j*dim));
            if(options.packed) PetscCall(VecMDotEnd(r[j],dim,l,coupling+j*dim));
        }
        PetscReal norm=0.,response=0.;
        for(int j=0;j<dim;++j) {
            PetscReal sum=0.;
            for(int i=0;i<dim;++i) sum+=PetscAbsScalar(lu[i+j*dim]);
            PetscCheck(!PetscIsInfOrNanReal(sum),comm,PETSC_ERR_FP,"Nonfinite solid coarse matrix");
            norm=PetscMax(norm,sum);
        }
        PetscBLASInt info=0;
        LAPACKgetrf_(&dim,&dim,lu,&dim,pivots,&info);
        PetscCheck(!info,comm,PETSC_ERR_MAT_LU_ZRPVT,"Singular solid coarse matrix");
        for(int j=0;j<dim;++j) {
            PetscScalar column[cap]{};
            column[j]=1.;
            PetscCall(solve(column,1));
            PetscReal sum=0.;
            for(int i=0;i<dim;++i) sum+=PetscAbsScalar(column[i]);
            response=PetscMax(response,sum);
        }
        condition=norm*response;
        PetscCheck(condition>0. && condition<=1.e10,comm,PETSC_ERR_MAT_LU_ZRPVT,
                   "Unusable balanced solid coarse condition number %g",double(condition));
        if(options.packed) {
            PetscCall(solve(coupling,dim));
            for(int i=0;i<dim*dim;++i) coupling[i]=-coupling[i];
            for(int j=0;j<dim;++j) PetscCall(VecMAXPY(r[j],dim,coupling+j*dim,z));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // Batch reductions horizontally across the at most six trial directions.
    // Begin/End calls stay in identical order on all ranks, including empty ones.
    PetscErrorCode project_out(Vec* v,PetscInt width,PetscInt first,PetscInt count) {
        PetscFunctionBeginUser;
        PetscScalar coefficients[6][cap];
        for(int pass=0;count && pass<2;++pass) {
            for(PetscInt j=0;j<width;++j) if(v[j])
                PetscCall(VecMDotBegin(v[j],count,z+first,coefficients[j]));
            for(PetscInt j=0;j<width;++j) if(v[j])
                PetscCall(VecMDotEnd(v[j],count,z+first,coefficients[j]));
            for(PetscInt j=0;j<width;++j) if(v[j]) {
                for(PetscInt i=0;i<count;++i) coefficients[j][i]=-coefficients[j][i];
                PetscCall(VecMAXPY(v[j],count,coefficients[j],z+first));
            }
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // Seed with the constrained rigid subspace. At each level retain the
    // largest independent components of (I-BA)Z outside the accepted span.
    // Pivot by the remaining norm so a small cap cannot favor the first axis.
    PetscErrorCode build(Mat a,MPI_Comm comm) {
        PetscFunctionBeginUser;
        PetscInt n=0;
        const Vec* rigid=nullptr;
        PetscCall(MatNullSpaceGetVecs(seeds.get(),nullptr,&n,&rigid));
        const PetscInt limit=PetscMin(options.limit,global-1);
        PetscCheck(n>0 && n<=6 && n<=limit,comm,PETSC_ERR_ARG_SIZ,
                   "Balanced solid cap must fit all independent rigid modes and leave a proper subspace");
        for(PetscInt j=0;j<n;++j) z[j]=rigid[j];
        dim=static_cast<PetscBLASInt>(n);
        closed=0;
        std::array<Vector,6> trial;
        PetscInt first=0;
        for(PetscInt level=0;first<dim;++level) {
            const PetscInt stop=dim;
            const bool expand=level<options.degree && stop<limit;
            const PetscInt width=stop-first;
            Vec candidates[6]{};
            PetscReal threshold[6]{};
            for(PetscInt j=first;j<stop;++j) {
                if(!left[j].get()) PetscCall(VecDuplicate(work.get(),left[j].put()));
                if(!image[j].get()) PetscCall(VecDuplicate(work.get(),image[j].put()));
                l[j]=left[j].get();
                r[j]=image[j].get();
                PetscCall(MatMultTranspose(a,z[j],l[j]));
                Vec az=options.packed?work.get():r[j];
                Vec f=options.packed?r[j]:work.get();
                PetscCall(MatMult(a,z[j],az));
                if(options.packed||expand) PetscCall(PCApply(base.get(),az,f));
                if(!expand) continue;
                const PetscInt slot=j-first;
                if(!trial[slot].get()) PetscCall(VecDuplicate(work.get(),trial[slot].put()));
                candidates[slot]=trial[slot].get();
                PetscCall(VecWAXPY(candidates[slot],-1.,f,z[j]));
            }
            if(!expand) break;
            for(PetscInt j=0;j<width;++j) PetscCall(VecNormBegin(candidates[j],NORM_2,&threshold[j]));
            for(PetscInt j=0;j<width;++j) {
                PetscCall(VecNormEnd(candidates[j],NORM_2,&threshold[j]));
                PetscCheck(!PetscIsInfOrNanReal(threshold[j]),comm,PETSC_ERR_FP,"Invalid solid error mode");
                threshold[j]=1.e-12*PetscMax(1.,threshold[j]);
            }
            PetscCall(project_out(candidates,width,0,stop));
            while(dim<limit && dim-stop<width) {
                PetscInt pivot=-1;
                PetscReal largest=0.,length[6]{};
                for(PetscInt t=0;t<width;++t) if(candidates[t])
                    PetscCall(VecNormBegin(candidates[t],NORM_2,&length[t]));
                for(PetscInt t=0;t<width;++t) if(candidates[t]) {
                    PetscCall(VecNormEnd(candidates[t],NORM_2,&length[t]));
                    PetscCheck(!PetscIsInfOrNanReal(length[t]),comm,PETSC_ERR_FP,"Invalid projected error mode");
                    if(length[t]>threshold[t] && length[t]>largest) { pivot=t; largest=length[t]; }
                }
                if(pivot<0) break;
                if(!extra[dim].get()) PetscCall(VecDuplicate(work.get(),extra[dim].put()));
                z[dim]=extra[dim].get();
                PetscCall(VecCopy(candidates[pivot],z[dim]));
                candidates[pivot]=nullptr;
                PetscCall(VecScale(z[dim],1./largest));
                ++dim;
                if(dim<limit && dim-stop<width) PetscCall(project_out(candidates,width,dim-1,1));
            }
            // If and only if the complete error block was admitted, B A Z_j
            // belongs to span(Z) for this prefix. A partial last level,
            // a pivot rejection or a rank loss cannot extend the prefix.
            if(options.compact&&first==closed&&dim-stop==width) closed=stop;
            first=stop;
        }
        PetscCall(factor(comm));
        // R_j=(I-QA)BAZ_j must vanish for the closed prefix. Check the
        // actual columns after each refresh. Keep the whole suffix from
        // the first uncertain column. No tolerance is applied to live modes.
        if(closed) {
            PetscReal norms[cap]{};
            for(PetscInt j=0;j<closed;++j) PetscCall(VecNormBegin(r[j],NORM_2,&norms[j]));
            for(PetscInt j=0;j<closed;++j) PetscCall(VecNormEnd(r[j],NORM_2,&norms[j]));
            for(PetscInt j=0;j<closed;++j) {
                PetscCheck(!PetscIsInfOrNanReal(norms[j]),comm,PETSC_ERR_FP,"Invalid balanced residual column");
                if(norms[j]>64*std::numeric_limits<PetscReal>::epsilon()) { closed=j; break; }
            }
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // One reduction for both families of moments, with failure agreement.
    // Use owned entries only. Keep the cancellation in m-t in double precision.
    PetscErrorCode moments(MPI_Comm comm,Vec b,Vec y,PetscScalar* sums) {
        PetscFunctionBeginUser;
        const int count=b?2*dim:dim;
        PetscScalar local[2*cap+1]{};
        PCFailedReason failure=PC_NOERROR;
        if(PCGetFailedReason(base.get(),&failure)||failure!=PC_NOERROR) local[count]=1.;
        auto accumulate=[&](Vec v,Vec* columns,int offset) {
            const PetscScalar* x=nullptr;
            PetscInt n=0;
            if(VecGetLocalSize(v,&n)||n!=rows||VecGetArrayRead(v,&x)) { local[count]=1.; return; }
            for(int j=0;j<dim;++j) {
                const PetscScalar* q=nullptr;
                if(VecGetArrayRead(columns[j],&q)) { local[count]=1.; break; }
                if(options.compact) local[offset+j]=compensated_dot(q,x,n);
                else {
                    PetscScalar sum=0.,lost=0.;
                    for(PetscInt i=0;i<n;++i) {
                        const auto term=q[i]*x[i]-lost,next=sum+term;
                        lost=(next-sum)-term;
                        sum=next;
                    }
                    local[offset+j]=sum;
                }
                if(VecRestoreArrayRead(columns[j],&q)) local[count]=1.;
            }
            if(VecRestoreArrayRead(v,&x)) local[count]=1.;
        };
        PetscCall(profile_fsi_operation(local_event,[&]() -> PetscErrorCode {
            if(b) accumulate(b,z,0);
            accumulate(y,l,b?dim:0);
            return PETSC_SUCCESS;
        }));
        PetscCall(profile_fsi_operation(reduce_event,[&]() -> PetscErrorCode {
            PetscCallMPI(MPI_Allreduce(local,sums,count+1,MPIU_SCALAR,MPI_SUM,comm));
            return PETSC_SUCCESS;
        }));
        PetscCheck(sums[count]==0.,comm,PETSC_ERR_LIB,"Failed balanced solid base PC or moment read");
        for(int i=0;i<count;++i)
            PetscCheck(!PetscIsInfOrNanScalar(sums[i]),comm,PETSC_ERR_FP,"Invalid solid moment");
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};

inline PetscErrorCode destroy(PC pc) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    delete state;
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline PetscErrorCode setup(PC pc) {
    PetscFunctionBeginUser;
    const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(pc));
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    s->ready=false;
    Mat a=nullptr;
    PetscCall(PCGetOperators(pc,nullptr,&a));
    PetscInt begin,end,n,m,cols;
    PetscCall(MatGetOwnershipRange(a,&begin,&end));
    PetscCall(MatGetSize(a,&m,&n));
    PetscCall(MatGetLocalSize(a,nullptr,&cols));
    int bad=begin!=s->begin||end-begin!=s->rows||cols!=s->rows||n!=s->global||m!=n;
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
    PetscCheck(!bad,comm,PETSC_ERR_ARG_SIZ,"Balanced solid layout changed, rebuild the plan");
    PetscCall(PCSetOperators(s->base.get(),a,a));
    PetscCall(PCSetReusePreconditioner(s->base.get(),PETSC_FALSE));
    PetscCall(PCSetUp(s->base.get()));
    PetscCall(profile_fsi_operation(s->build_event,[&] { return s->build(a,comm); }));
    s->ready=true;
    ++s->generation;
    if(s->report) PetscCall(PetscPrintf(comm,"solid_balanced setup=%" PetscInt_FMT
        " base=%s packed=%d modes=%d cap=%" PetscInt_FMT " degree=%" PetscInt_FMT
        " cond1=%.6g compact=%d closed=%" PetscInt_FMT "\n",s->generation,
        s->options.hpddm?"hpddm":s->options.asm_cholesky?"asm_cholesky":s->options.asm_lu?"asm_lu":
        s->options.hypre?"boomeramg":"jacobi",int(s->options.packed),int(s->dim),
        s->options.limit,s->options.degree,double(s->condition),int(s->options.compact),s->closed));
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline PetscErrorCode apply(PC pc,Vec rhs,Vec x) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(pc));
    PetscCheck(s->ready,comm,PETSC_ERR_ARG_WRONGSTATE,"Missing current balanced solid factors");
    PetscScalar sums[2*cap+1]{},coeff[2*cap]{};
    const int k=s->dim;
    if(s->options.packed) {
        // y=Bb, m=Z^T b, t=L^T y, x=y+Z E^-1(m-t)-R E^-1 m.
        PetscCall(profile_fsi_operation(s->base_event,[&] { return PCApply(s->base.get(),rhs,x); }));
        PetscCall(s->moments(comm,rhs,x,sums));
        PetscCall(profile_fsi_operation(s->update_event,[&]() -> PetscErrorCode {
            for(int j=0;j<k;++j) {
                coeff[j]=sums[j]-sums[k+j];
                coeff[k+j]=-sums[j];
            }
            // E can couple all columns. Truncate only after both full solves.
            PetscCall(s->solve(coeff,2));
            Vec basis[2*cap];
            for(int j=0;j<k;++j) basis[j]=s->z[j];
            int count=k;
            for(int j=s->closed;j<k;++j) {
                basis[count]=s->r[j];
                coeff[count++]=coeff[k+j];
            }
            return VecMAXPY(x,count,coeff,basis);
        }));
    } else {
        // Direct composition also works for an RHS-dependent base action.
        PetscCall(VecMDot(rhs,k,s->z,coeff));
        PetscCall(s->solve(coeff,1));
        for(int j=0;j<k;++j) coeff[j]=-coeff[j];
        PetscCall(VecCopy(rhs,s->work.get()));
        PetscCall(VecMAXPY(s->work.get(),k,coeff,s->r));
        PetscCall(PCApply(s->base.get(),s->work.get(),x));
        PetscCall(s->moments(comm,nullptr,x,sums));
        PetscCall(s->solve(sums,1));
        for(int j=0;j<k;++j) coeff[j]=-coeff[j]-sums[j];
        PetscCall(VecMAXPY(x,k,coeff,s->z));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace eonsim::pc_detail::balanced
