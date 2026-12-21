#pragma once
#include "pc_internal.hpp"
#include "gcro_seed.hpp"
#include <petscblaslapack.h>
#include <algorithm>
#include <sstream>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>

namespace eonsim::pc_detail::frozen_space {
inline constexpr char key[]="EONSimFrozenHarmonicSpace";
inline constexpr PetscInt capacity=16;

#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
using Vector=PetscOwner<Vec,VecDestroy>;
struct Basis {
    Vector u[capacity],c[capacity];
    Vec directions[capacity]{},images[capacity]{};

    PetscErrorCode allocate(Vec prototype,PetscInt n) {
        PetscFunctionBeginUser;
        for(PetscInt i=0;i<n;++i) {
            PetscCall(VecDuplicate(prototype,u[i].put()));
            PetscCall(VecDuplicate(prototype,c[i].put()));
            directions[i]=u[i].get();
            images[i]=c[i].get();
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    // Append the candidate already in directions[n]. Keep A*U=C by
    // transforming the directions and their images with the same coefficients.
    PetscErrorCode append(Mat a,PetscInt& n) {
        PetscFunctionBeginUser;
        Vec z=directions[n],w=images[n];
        PetscCall(MatMult(a,z,w));
        PetscReal original=0;
        PetscCall(VecNorm(w,NORM_2,&original));
        if(!std::isfinite(original)||original<=std::numeric_limits<double>::min())
            PetscFunctionReturn(PETSC_SUCCESS);
        PetscReal norm=original;
        if(n) {
            for(int pass=0;pass<2;++pass) {
                PetscScalar h[capacity];
                PetscCall(VecMDot(w,n,images,h));
                for(PetscInt j=0;j<n;++j) h[j]=-h[j];
                PetscCall(VecMAXPY(w,n,h,images));
                PetscCall(VecMAXPY(z,n,h,directions));
            }
            PetscCall(VecNorm(w,NORM_2,&norm));
        }
        if(std::isfinite(norm)&&norm>std::sqrt(PETSC_MACHINE_EPSILON)*original&&
           norm>std::numeric_limits<double>::min()) {
            PetscCall(VecScale(w,1./norm));
            PetscCall(VecScale(z,1./norm));
            ++n;
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};

// Harmonic condition C^T(C y - theta U y)=0, with C^T C=I.
// The largest |mu| in C^T U gives the smallest |theta|=1/|mu|.
// Real and imaginary parts of a conjugate pair are kept together.
inline int select(double* h,int n,int limit,double* y) {
    const PetscBLASInt size=n,one=1,lwork=8*capacity;
    PetscBLASInt info=0;
    double wr[capacity],wi[capacity],right[capacity*capacity],left,work[lwork];
    for(int j=0;j<n*n;++j) if(!std::isfinite(h[j])) return 0;
    LAPACKgeev_("N","V",&size,h,&size,wr,wi,&left,&one,right,&size,work,&lwork,&info);
    if(info) return 0;
    int order[capacity],count=0;
    for(int j=0;j<n;++j) {
        if(!std::isfinite(wr[j])||!std::isfinite(wi[j])) return 0;
        if(wi[j]>=0.) order[count++]=j;
    }
    auto magnitude=[&](int j){return std::hypot(wr[j],wi[j]);};
    std::sort(order,order+count,[&](int a,int b){return magnitude(a)>magnitude(b);});
    int used=0;
    for(int i=0;i<count&&used<limit;++i) {
        const int j=order[i],width=wi[j]==0.?1:2;
        if(used+width>limit||j+width>n||magnitude(j)<=std::numeric_limits<double>::min()) continue;
        for(int k=0;k<width;++k) {
            std::copy_n(right+n*(j+k),n,y+n*used);
            ++used;
        }
    }
    return used;
}

struct State {
    PetscOwner<PC,PCDestroy> base;
    Basis samples,coarse;
    Vector residual;
    PetscInt limit=0,budget=0,attempts=0,collected=0,active=0,builds=0,projections=0;
    bool enabled=false,report=false,fused=false;
#if defined(PETSC_HAVE_HPDDM)
    std::unique_ptr<GcroSeed> seed;
#endif

    // Fold any local moment-read failure into the same reduction. Local
    // storage is the owned part of a FieldSplit vector, including empty ranks.
    PetscErrorCode fused_apply(PC pc,Vec rhs,Vec x) {
        PetscFunctionBeginUser;
        const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(pc));
        double local[capacity+1]{},global[capacity+1];
        const double* b=nullptr;
        PetscInt n=0;
        if(VecGetLocalSize(rhs,&n)||VecGetArrayRead(rhs,&b)) local[active]=1.;
        else {
            for(PetscInt j=0;j<active;++j) {
                const double* c=nullptr;
                if(VecGetArrayRead(coarse.images[j],&c)) {local[active]=1.;break;}
                double dot=0.;
                for(PetscInt i=0;i<n;++i) dot+=b[i]*c[i];
                local[j]=dot;
                if(VecRestoreArrayRead(coarse.images[j],&c)) local[active]=1.;
            }
            if(VecRestoreArrayRead(rhs,&b)) local[active]=1.;
        }
        MPI_Request request=MPI_REQUEST_NULL;
        PetscCallMPI(MPI_Iallreduce(local,global,static_cast<int>(active)+1,MPI_DOUBLE,MPI_SUM,comm,&request));
        const auto error=PCApply(base.get(),rhs,x);
        // Complete the reduction even when the underlying PC failed.
        PetscCallMPI(MPI_Wait(&request,MPI_STATUS_IGNORE));
        PetscCall(error);
        PetscCheck(!global[active],comm,PETSC_ERR_LIB,"Invalid frozen moment");
        PCFailedReason failure=PC_NOERROR;
        PetscCall(PCGetFailedReason(base.get(),&failure));
        PetscCall(PCSetFailedReason(pc,failure));
        if(failure==PC_NOERROR) {
            PetscCall(VecMAXPY(x,active,global,coarse.directions));
            ++projections;
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode freeze(PC pc,Mat a) {
        PetscFunctionBeginUser;
        const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(pc));
        double h[capacity*capacity]{},y[capacity*capacity]{};
        int rank=0,chosen=0;
        PetscCallMPI(MPI_Comm_rank(comm,&rank));
        // Batch the columns of C^T U into a single split reduction.
        for(PetscInt j=0;j<collected;++j)
            PetscCall(VecMDotBegin(samples.directions[j],collected,samples.images,h+j*collected));
        for(PetscInt j=0;j<collected;++j)
            PetscCall(VecMDotEnd(samples.directions[j],collected,samples.images,h+j*collected));
        if(!rank&&collected) chosen=select(h,static_cast<int>(collected),static_cast<int>(limit),y);
        PetscCallMPI(MPI_Bcast(&chosen,1,MPI_INT,0,comm));
        PetscCallMPI(MPI_Bcast(y,static_cast<int>(collected)*chosen,MPI_DOUBLE,0,comm));
        for(int j=0;j<chosen;++j) {
            Vec u=coarse.directions[active];
            PetscCall(VecSet(u,0.));
            PetscCall(VecMAXPY(u,collected,y+j*collected,samples.directions));
            // Re-evaluate the actual operator image after combining the modes.
            PetscCall(coarse.append(a,active));
        }
        if(fused) {
            // Only valid for a fixed linear B. Move B*C out of the hot path
            // and store D=U-B*C, so that z=B*b+D*(C^T b).
            for(PetscInt j=0;j<active;++j) {
                const auto error=PCApply(base.get(),coarse.images[j],residual.get());
                PCFailedReason reason=PC_NOERROR;
                int bad=error||PCGetFailedReason(base.get(),&reason)||reason!=PC_NOERROR;
                PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
                if(bad) {
                    active=0;
                    PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR));
                    PetscFunctionReturn(PETSC_SUCCESS);
                }
                PetscCall(VecAXPY(coarse.directions[j],-1.,residual.get()));
            }
        }
        ++builds;
        if(report) {
            const char* prefix=nullptr;
            PetscCall(PCGetOptionsPrefix(pc,&prefix));
            PetscCall(PetscPrintf(comm,"frozen_ritz prefix=%s samples=%" PetscInt_FMT " independent=%" PetscInt_FMT
                " active=%" PetscInt_FMT " builds=%" PetscInt_FMT " projections=%" PetscInt_FMT " fused=%d\n",
                prefix?prefix:"-",attempts,collected,active,builds,projections,int(fused)));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};

inline PetscErrorCode setup(PC pc) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    Mat a=nullptr,p=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    PetscCall(PCGetOperators(pc,&a,&p));
    // A numerical refresh invalidates both the trial images and the correction.
    // During deliberate outer P reuse the child operators stay unchanged.
    s->enabled=false;
    s->attempts=s->collected=s->active=0;
    PetscCall(PCSetOperators(s->base.get(),a,p));
    PetscCall(PCSetUp(s->base.get()));
#if defined(PETSC_HAVE_HPDDM)
    if(s->seed) PetscCall(s->seed->reset(s->base.get(),a,s->budget,s->limit));
#endif
    if(s->fused) {
        PetscBool asmpc=PETSC_FALSE;
        PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(s->base.get()),PCASM,&asmpc));
        if(asmpc) {
            KSP* subs=nullptr;
            PetscInt count=0;
            PetscCall(PCSetUpOnBlocks(s->base.get()));
            PetscCall(PCASMGetSubKSP(s->base.get(),&count,nullptr,&subs));
            int bad=0;
            for(PetscInt i=0;i<count;++i) {
                PetscBool single=PETSC_FALSE,icc=PETSC_FALSE;
                PC sub=nullptr;
                PetscCall(KSPGetPC(subs[i],&sub));
                PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(subs[i]),KSPPREONLY,&single));
                PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(sub),PCICC,&icc));
                bad|=!single||!icc;
            }
            const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(pc));
            PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm));
            PetscCheck(!bad,comm,PETSC_ERR_SUP,"frozen fusion needs PREONLY ICC on every ASM subdomain");
        }
    }
    if(!s->residual.get()) {
        PetscCall(MatCreateVecs(a,s->residual.put(),nullptr));
        PetscInt count=s->budget;
#if defined(PETSC_HAVE_HPDDM)
        if(s->seed) count=s->limit;
#endif
        PetscCall(s->samples.allocate(s->residual.get(),count));
        PetscCall(s->coarse.allocate(s->residual.get(),s->limit));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline PetscErrorCode start(PC pc,KSP,Vec,Vec) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    // GMRES must see a fixed correction throughout this child solve, even
    // when the last requested sample arrives in the middle of an iteration.
    s->enabled=s->active>0;
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline PetscErrorCode apply(PC pc,Vec rhs,Vec x) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    PetscCall(PCSetFailedReason(pc,PC_NOERROR));
#if defined(PETSC_HAVE_HPDDM)
    if(s->seed&&s->seed->solves<2) {
        // The first application constructs a harmonic subspace; the second
        // recycles it for a distinct RHS. Freeze only after this second solve.
        PetscReal norm=0;
        PetscCall(VecNorm(rhs,NORM_2,&norm));
        PetscCheck(std::isfinite(norm),PetscObjectComm(reinterpret_cast<PetscObject>(pc)),
                   PETSC_ERR_FP,"Nonfinite GCRO-DR seed load");
        if(norm<=PETSC_MACHINE_EPSILON) {
            PetscCall(GcroSeed::action_for_base(s->base.get(),pc,rhs,x));
            PetscFunctionReturn(PETSC_SUCCESS);
        }
        auto trainer=s->seed->ksp.get();
        PetscCall(VecSet(x,0.));
        PetscCall(KSPSolve(trainer,rhs,x));
        KSPConvergedReason reason;
        PetscCall(KSPGetConvergedReason(trainer,&reason));
        if(reason==KSP_DIVERGED_BREAKDOWN) {
            // An exactly deflated second RHS may have no Arnoldi direction.
            // Abandon training for this matrix and use the ordinary PC.
            s->seed->solves=2;
            s->attempts=s->budget;
            PetscCall(GcroSeed::action_for_base(s->base.get(),pc,rhs,x));
            PetscFunctionReturn(PETSC_SUCCESS);
        }
        PetscCall(KSPCheckSolve(trainer,pc,x));
        PetscCheck(reason>0,PetscObjectComm(reinterpret_cast<PetscObject>(pc)),PETSC_ERR_NOT_CONVERGED,
                   "GCRO-DR seed did not complete its inner budget");
        PetscCall(VecNorm(x,NORM_2,&norm));
        PetscCheck(std::isfinite(norm),PetscObjectComm(reinterpret_cast<PetscObject>(pc)),
                   PETSC_ERR_FP,"Nonfinite GCRO-DR seed solution");
        if(++s->seed->solves==2) {
            Mat a=nullptr;
            PetscOwner<Mat,MatDestroy> u;
            PetscCall(PCGetOperators(pc,&a,nullptr));
            PetscCall(KSPHPDDMGetDeflationMat(trainer,u.put()));
            PetscInt cols=0;
            if(u.get()) PetscCall(MatGetSize(u.get(),nullptr,&cols));
            // No usable modes (e.g. exact early exit) leaves just the base PC.
            for(PetscInt j=0;j<std::min(cols,s->limit);++j) {
                PetscCall(MatGetColumnVector(u.get(),s->samples.directions[s->collected],j));
                PetscCall(s->samples.append(a,s->collected));
            }
            s->attempts=s->budget;
            PetscCall(s->freeze(pc,a));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
#endif
    if(s->enabled&&s->fused) {
        PetscCall(s->fused_apply(pc,rhs,x));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    double alpha[capacity];
    Vec load=rhs;
    if(s->enabled) {
        // z = U C^T b + B (b - C C^T b). One reduction, no fine MatMult.
        load=s->residual.get();
        PetscCall(VecMDot(rhs,s->active,s->coarse.images,alpha));
        PetscCall(VecCopy(rhs,load));
        for(PetscInt j=0;j<s->active;++j) alpha[j]=-alpha[j];
        PetscCall(VecMAXPY(load,s->active,alpha,s->coarse.images));
    }
    const auto error=PCApply(s->base.get(),load,x);
    PCFailedReason reason=PC_NOERROR;
    const auto failure=PCGetFailedReason(s->base.get(),&reason);
    if(s->attempts<s->budget) {
        // Never enter distributed QR after a local factor failure.
        int bad=error||failure||reason!=PC_NOERROR;
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,
                                   PetscObjectComm(reinterpret_cast<PetscObject>(pc))));
        if(bad) {
            PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR));
            PetscCall(VecSet(x,PETSC_INFINITY));
            PetscFunctionReturn(PETSC_SUCCESS);
        }
        Mat a=nullptr;
        PetscCall(PCGetOperators(pc,&a,nullptr));
        PetscCall(VecCopy(x,s->samples.directions[s->collected]));
        PetscCall(s->samples.append(a,s->collected));
        if(++s->attempts==s->budget) PetscCall(s->freeze(pc,a));
    } else {
        PetscCall(error);
        PetscCall(failure);
        PetscCall(PCSetFailedReason(pc,reason));
        if(s->enabled&&reason==PC_NOERROR) {
            for(PetscInt j=0;j<s->active;++j) alpha[j]=-alpha[j];
            PetscCall(VecMAXPY(x,s->active,alpha,s->coarse.directions));
            ++s->projections;
        }
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline PetscErrorCode view(PC pc,PetscViewer viewer) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    PetscCall(PCView(s->base.get(),viewer));
    PetscFunctionReturn(PETSC_SUCCESS);
}

// Restrict linear fusion to the fixed local solver and one-cycle CPU AMG
// settings used here. In particular never precompute a tolerance-based solve.
inline void fixed_base(MPI_Comm comm,PC pc,const char* prefix) {
    PCType type=nullptr;
    EONSIM_PETSC(PCGetType(pc,&type));
    int kind=!type?0:!std::strcmp(type,PCNONE)?1:!std::strcmp(type,PCASM)?2:
        !std::strcmp(type,PCHYPRE)?3:0;
    int hi=0;
    if(MPI_Allreduce(&kind,&hi,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("frozen PC check failed");
    common_check(comm,kind&&kind==hi,"frozen fusion supports NONE, PREONLY ICC under ASM, or one BoomerAMG cycle");
    if(kind!=3) return;
#if defined(PETSC_HAVE_HYPRE)
    const char* hypre=nullptr;
    EONSIM_PETSC(PCHYPREGetType(pc,&hypre));
    PetscInt cycles=1;
    PetscReal tol=0.;
    char cycle[32]="V";
    bool valid=hypre&&!std::strcmp(hypre,"boomeramg");
    valid&=!PetscOptionsGetInt(nullptr,prefix,"-pc_hypre_boomeramg_max_iter",&cycles,nullptr);
    valid&=!PetscOptionsGetReal(nullptr,prefix,"-pc_hypre_boomeramg_tol",&tol,nullptr);
    valid&=!PetscOptionsGetString(nullptr,prefix,"-pc_hypre_boomeramg_cycle_type",cycle,sizeof(cycle),nullptr);
    char* all=nullptr;
    EONSIM_PETSC(PetscOptionsGetAll(nullptr,&all));
    std::istringstream options(all?all:"");
    EONSIM_PETSC(PetscFree(all));
    const auto base="-"+std::string(prefix)+"pc_hypre_";
    for(std::string t;options>>t;) {
        if(t.rfind(base,0)!=0||t==base+"type") continue;
        const auto stem=base+"boomeramg_";
        if(t.rfind(stem,0)!=0) {valid=false;continue;}
        const auto p=t.substr(stem.size());
        valid&=p=="cycle_type"||p=="max_iter"||p=="tol"||p=="coarsen_type"||p=="interp_type"||
            p=="P_max"||p=="numfunctions"||p=="strong_threshold"||p=="agg_nl"||p=="truncfactor";
    }
    common_check(comm,valid&&cycles==1&&tol==0.&&!std::strcmp(cycle,"V"),
        "frozen fusion requires a fixed BoomerAMG V cycle and supported controls");
#else
    (void)prefix;
    throw std::runtime_error("frozen fusion requires hypre for this block");
#endif
}

inline void install(MPI_Comm comm,KSP ksp,PetscInt k,PetscInt m,bool report,bool fused,bool seed) {
    KSPType type=nullptr;
    PC base=nullptr;
    Mat a=nullptr,p=nullptr;
    PetscBool scaled=PETSC_FALSE,reuse=PETSC_FALSE;
    const char* prefix=nullptr;
    EONSIM_PETSC(KSPGetType(ksp,&type));
    EONSIM_PETSC(KSPGetPC(ksp,&base));
    EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scaled));
    EONSIM_PETSC(PCGetReusePreconditioner(base,&reuse));
    EONSIM_PETSC(KSPGetOperators(ksp,&a,&p));
    EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&prefix));
    common_check(comm,type&&(!std::strcmp(type,KSPPREONLY)||!std::strcmp(type,KSPGMRES)||
        !std::strcmp(type,KSPFGMRES))&&!scaled&&!reuse&&a==p,
        "frozen Ritz requires matching unscaled PREONLY/GMRES/FGMRES block operators");
    if(fused) fixed_base(comm,base,prefix);
    auto state=std::make_unique<State>();
    if(seed) {
        common_check(comm,!std::strcmp(type,KSPPREONLY)&&m>k,
                     "GCRO-DR seeding needs a PREONLY child and more Arnoldi steps than retained modes");
#if defined(PETSC_HAVE_HPDDM)
        PetscInt rows=0,local_rows=0;
        EONSIM_PETSC(MatGetSize(a,&rows,nullptr));
        EONSIM_PETSC(MatGetLocalSize(a,&local_rows,nullptr));
        common_check(comm,rows>m&&local_rows>=k,
                     "GCRO-DR seeding needs global rows > m and at least k rows per rank");
        state->seed=std::make_unique<GcroSeed>();
#else
        throw std::runtime_error("GCRO-DR seeding requires PETSc with HPDDM");
#endif
    }
    state->fused=fused;
    state->limit=k; state->budget=m; state->report=report;
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(base)));
    *state->base.put()=base;
    PetscOwner<PC,PCDestroy> shell;
    EONSIM_PETSC(PCCreate(comm,shell.put()));
    EONSIM_PETSC(PCSetOptionsPrefix(shell.get(),prefix));
    EONSIM_PETSC(PCSetType(shell.get(),PCSHELL));
    EONSIM_PETSC(PCSetOperators(shell.get(),a,p));
    EONSIM_PETSC(PCShellSetName(shell.get(),"Frozen harmonic Ritz correction"));
    EONSIM_PETSC(PCShellSetContext(shell.get(),state.get()));
    auto obj=reinterpret_cast<PetscObject>(shell.get());
    EONSIM_PETSC(PetscObjectContainerCompose(obj,key,state.get(),[](void** ptr) {
        delete static_cast<State*>(*ptr);
        *ptr=nullptr;
        return PETSC_SUCCESS;
    }));
    state.release();
    PetscObject container=nullptr;
    EONSIM_PETSC(PetscObjectQuery(obj,key,&container));
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(ksp),key,container));
    EONSIM_PETSC(PCShellSetSetUp(shell.get(),setup));
    EONSIM_PETSC(PCShellSetPreSolve(shell.get(),start));
    EONSIM_PETSC(PCShellSetApply(shell.get(),apply));
    EONSIM_PETSC(PCShellSetView(shell.get(),view));
    EONSIM_PETSC(KSPSetPC(ksp,shell.get()));
}
#endif

inline void bind(MPI_Comm comm,KSP solver,KSP* children,bool compact) {
    PetscInt vote[10]{},lo[10],hi[10];
    PetscBool report=PETSC_FALSE;
    bool valid=!PetscOptionsGetBool(nullptr,nullptr,"-pc_frozen_report",&report,nullptr);
    vote[4]=report;
    for(int i=0;i<2;++i) {
        const char* prefix=nullptr;
        EONSIM_PETSC(KSPGetOptionsPrefix(children[i+1],&prefix));
        auto& k=vote[2*i];
        auto& m=vote[2*i+1];
        valid&=!PetscOptionsGetInt(nullptr,prefix,"-frozen_ritz",&k,nullptr);
        if(k<0||k>capacity/2) valid=false;
        m=valid?2*k:0;
        valid&=!PetscOptionsGetInt(nullptr,prefix,"-frozen_samples",&m,nullptr);
        valid&=m>=k&&m<=capacity&&(k>0||m==0);
        PetscBool fused=PETSC_FALSE;
        valid&=!PetscOptionsGetBool(nullptr,prefix,"-frozen_fused",&fused,nullptr);
        valid&=!fused||k>0;
        vote[6+i]=fused;
        PetscBool seed=PETSC_FALSE;
        valid&=!PetscOptionsGetBool(nullptr,prefix,"-frozen_gcrodr",&seed,nullptr);
        valid&=!seed||(k>0&&m>k);
        vote[8+i]=seed;
    }
    vote[5]=valid;
    if(MPI_Allreduce(vote,lo,10,MPIU_INT,MPI_MIN,comm)!=MPI_SUCCESS||
       MPI_Allreduce(vote,hi,10,MPIU_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("frozen Ritz option reduction failed");
    common_check(comm,valid&&std::equal(lo,lo+10,hi)&&(!(vote[0]||vote[2])||compact),
        "frozen Ritz requires compact trace, uniform k in 0..8 and k..16 samples (zero if disabled)");
    if(!vote[0]&&!vote[2]) return;
    KSPType type=nullptr;
    EONSIM_PETSC(KSPGetType(solver,&type));
    common_check(comm,type&&!std::strcmp(type,KSPFGMRES),"frozen Ritz requires outer FGMRES");
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
    for(int i=0;i<2;++i)
        if(vote[2*i]) install(comm,children[i+1],vote[2*i],vote[2*i+1],report,vote[6+i]!=0,vote[8+i]!=0);
#else
    (void)children;
    throw std::runtime_error("frozen Ritz requires PETSc 3.23+ real double");
#endif
}
} // namespace eonsim::pc_detail::frozen_space
