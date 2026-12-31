#pragma once
#include "pc_internal.hpp"
#include <petscblaslapack.h>
#include <algorithm>
#include <array>
#include <cmath>

namespace eonsim::pc_detail {
// All ages count accepted linearizations within the current parent PC
// generation. A forced parent rebuild always supersedes the local schedules.
struct RefreshPolicy {
    PetscInt pressure=0,solid=0,mesh=0,rank=0,limit=0,velocity=0;
    PetscReal tolerance=0;
    PetscBool report=PETSC_FALSE,share=PETSC_FALSE,errors=PETSC_FALSE;
    PetscBool output_monitor=PETSC_FALSE,live_audit=PETSC_FALSE;
    bool enabled() const { return pressure||solid||mesh||velocity; }
    void read(MPI_Comm comm) {
        bool ok=true;
        auto integer=[&](const char* key,PetscInt& value) {
            ok&=!PetscOptionsGetInt(nullptr,nullptr,key,&value,nullptr);
            ok&=value>=0;
        };
        integer("-eon_velocity_refresh_interval",velocity);
        integer("-eon_pressure_refresh_interval",pressure);
        integer("-eon_solid_refresh_interval",solid);
        integer("-eon_ale_refresh_interval",mesh);
        integer("-eon_pressure_delta_rank",rank);
        integer("-eon_pressure_max_age",limit);
        ok&=!PetscOptionsGetReal(nullptr,nullptr,"-eon_pressure_refresh_tolerance",&tolerance,nullptr);
        ok&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_refresh_report",&report,nullptr);
        ok&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_trace_share_solid_basis",&share,nullptr);
        ok&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_pressure_error_report",&errors,nullptr);
        ok&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_pressure_output_monitor",&output_monitor,nullptr);
        ok&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_pressure_live_audit",&live_audit,nullptr);
        ok&=(!output_monitor||(pressure&&tolerance>0.&&!rank))&&(!live_audit||(errors&&!rank&&!share));
        ok&=rank<=8&&std::isfinite(tolerance)&&tolerance>=0.&&
            (pressure||(!rank&&!limit&&!tolerance))&&(!limit||limit>=pressure);
        const double local[]={double(pressure),double(solid),double(mesh),double(rank),
                              double(limit),ok?tolerance:-1.,double(report),double(share),double(errors),double(velocity),double(output_monitor),double(live_audit)};
        constexpr int entries=sizeof(local)/sizeof(local[0]);
        double lo[entries],hi[entries];
        EONSIM_PETSC(MPI_Allreduce(local,lo,entries,MPI_DOUBLE,MPI_MIN,comm));
        EONSIM_PETSC(MPI_Allreduce(local,hi,entries,MPI_DOUBLE,MPI_MAX,comm));
        if(lo[5]<0.||!std::equal(lo,lo+entries,hi))
            throw std::runtime_error("inconsistent refresh options: nonnegative intervals, tolerance >= 0, "
                "pressure rank 0..8 and max age 0 or >= pressure interval; rank/tolerance/age require pressure interval; "
                "output monitoring needs positive tolerance and zero delta rank; live audit needs errors without low rank");
    }
};

// Actual pressure solution histories span Z. The first load in each Newton
// correction is reserved for monitoring; the second solution enters training.
// Approximate the new matrix by P_old + U Z^T, U=(P_live-P_old)Z.
// Only the projected correction uses a replicated, pivoted dense factor.
struct SchurDelta {
    using Vector=PetscOwner<Vec,VecDestroy>;
    static constexpr int cap=8;
    RefreshPolicy policy;
    KSP pressure=nullptr; // borrowed only while the owning split is active
    int dim=0,count=0,next=0,seen=0;
    bool used_monitor=false;
    Vector monitor;
    std::array<Vector,cap> samples,z,u,w;
    PetscScalar lu[cap*cap]{};
    PetscBLASInt piv[cap]{};
    PetscReal rcond=0.;
    void allocate(Mat p) {
        if(!policy.pressure||monitor.get()) return;
        EONSIM_PETSC(MatCreateVecs(p,monitor.put(),nullptr));
        for(int i=0;i<policy.rank;++i)
            for(auto* a:{&samples[i],&z[i],&u[i],&w[i]})
                EONSIM_PETSC(VecDuplicate(monitor.get(),a->put()));
    }
    PetscErrorCode apply(Vec rhs,Vec y) {
        PetscFunctionBeginUser;
        // Sample the actual pressure direction before history updates.
        if(!seen) PetscCall(VecCopy(policy.output_monitor?y:rhs,monitor.get()));
        if(dim) {
            Vec basis[cap],images[cap];
            for(int j=0;j<dim;++j) {basis[j]=z[j].get();images[j]=w[j].get();}
            PetscScalar delta[cap];
            PetscCall(VecMDot(y,dim,basis,delta));
            PetscBLASInt n=dim,one=1,info=0;
            PetscCallBLAS("LAPACKgetrs",LAPACKgetrs_("N",&n,&one,lu,&n,piv,delta,&n,&info));
            PetscCheck(!info,PetscObjectComm((PetscObject)y),PETSC_ERR_LIB,"pressure delta solve failed");
            for(int j=0;j<dim;++j) delta[j]=-delta[j];
            PetscCall(VecMAXPY(y,dim,delta,images));
        }
        if(seen==1&&policy.rank) {
            PetscCall(VecCopy(y,samples[next].get()));
            next=(next+1)%policy.rank;
            count=std::min<int>(count+1,policy.rank);
        }
        ++seen;
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    void action(Vec q,Vec y) const {
        if(!dim) return;
        Vec basis[cap],images[cap];
        PetscScalar a[cap];
        for(int i=0;i<dim;++i) {basis[i]=z[i].get();images[i]=u[i].get();}
        EONSIM_PETSC(VecMDot(q,dim,basis,a));
        EONSIM_PETSC(VecMAXPY(y,dim,a,images));
    }
    template<class Difference>
    bool fit(PC pc,Difference difference) {
        dim=0;
        rcond=0.;
        Vec basis[cap];
        for(int j=0;j<count;++j) {
            Vec q=z[dim].get();
            EONSIM_PETSC(VecCopy(samples[(next+policy.rank-1-j)%policy.rank].get(),q));
            PetscReal before,after;
            EONSIM_PETSC(VecNorm(q,NORM_2,&before));
            if(!(before>1.e-30&&std::isfinite(before))) continue;
            for(int pass=0;dim&&pass<2;++pass) {
                PetscScalar coeff[cap];
                EONSIM_PETSC(VecMDot(q,dim,basis,coeff));
                for(int i=0;i<dim;++i) coeff[i]=-coeff[i];
                EONSIM_PETSC(VecMAXPY(q,dim,coeff,basis));
            }
            EONSIM_PETSC(VecNorm(q,NORM_2,&after));
            if(!(after>1.e-8*before&&std::isfinite(after))) continue;
            EONSIM_PETSC(VecScale(q,1./after));
            basis[dim++]=q;
        }
        if(!dim) return false;
        for(int j=0;j<dim;++j) {
            difference(basis[j],u[j].get());
            const auto status=PCApply(pc,u[j].get(),w[j].get());
            PCFailedReason fail=PC_NOERROR;
            const auto check=PCGetFailedReason(pc,&fail);
            common_check(PetscObjectComm((PetscObject)pc),!status&&!check&&fail==PC_NOERROR,
                         "pressure update PCApply failed");
            EONSIM_PETSC(VecMDot(w[j].get(),dim,basis,lu+dim*j));
            lu[dim*j+j]+=1.;
        }
        PetscReal norm=0.;
        for(int j=0;j<dim;++j) {
            PetscReal sum=0.;
            for(int i=0;i<dim;++i) sum+=PetscAbsScalar(lu[dim*j+i]);
            if(!std::isfinite(sum)) return false;
            norm=std::max(norm,sum);
        }
        PetscBLASInt n=dim,info=0;
        LAPACKgetrf_(&n,&n,lu,&n,piv,&info);
        if(info||norm<1.e-8) return false;
        // A few tiny triangular solves estimate the inverse one-norm without
        // retaining an inverse. Reject large absolute as well as relative gain.
        PetscReal gain=0.;
        for(int i=0;i<dim;++i) {
            PetscScalar e[cap]{};
            e[i]=1.;
            PetscBLASInt one=1;
            LAPACKgetrs_("N",&n,&one,lu,&n,piv,e,&n,&info);
            PetscReal sum=0.;
            for(int j=0;j<dim;++j) sum+=PetscAbsScalar(e[j]);
            if(info||!std::isfinite(sum)) return false;
            gain=std::max(gain,sum);
        }
        rcond=1./(norm*gain);
        return std::isfinite(rcond)&&rcond>=1.e-8&&gain<1.e8;
    }
};
} // namespace eonsim::pc_detail
