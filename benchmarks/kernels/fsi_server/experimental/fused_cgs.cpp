// Only for the exact host-real PETSc tree used to build the benchmark.
// A classical Gram-Schmidt step with a single reduction for all dot products.
// PETSc still handles normalization, restart, convergence, and explicit residuals.
#include <petscksp.h>
#include <petsc/private/kspimpl.h>
#include <../src/ksp/ksp/impls/gmres/fgmres/fgmresimpl.h>
#if !PETSC_VERSION_EQ(3,23,7) || defined(PETSC_USE_COMPLEX) || !defined(PETSC_USE_REAL_DOUBLE)
#error "Fused CGS targets PETSc 3.23.7 with real double scalars"
#endif

namespace {
constexpr PetscInt max_cols=128;
PetscLogEvent fused_event=-1;
PetscErrorCode fused_step(KSP ksp,PetscInt it)
{
    PetscFunctionBegin;
    auto *fgmres=static_cast<KSP_FGMRES*>(ksp->data);
    const PetscInt m=it+1;
    const auto comm=PetscObjectComm((PetscObject)ksp);
    PetscCheck(m>0 && m<=max_cols,comm,PETSC_ERR_ARG_OUTOFRANGE,"CGS workspace exceeded");
    PetscCall(PetscLogEventBegin(fused_event,ksp,0,0,0));
    Vec w=VEC_VV(m);
    PetscInt n;
    const double *q[max_cols];
    alignas(64) double local[max_cols],global[max_cols];
    double *v;
    PetscCall(VecGetLocalSize(w,&n));
    PetscCall(VecGetArray(w,&v));
    for(PetscInt j=0;j<m;++j) PetscCall(VecGetArrayRead(VEC_VV(j),q+j));

    PetscInt j=0;
    for(;j+3<m;j+=4) {
        const auto *a=q[j],*b=q[j+1],*c=q[j+2],*d=q[j+3];
        double x=0,y=0,z=0,t=0;
        #pragma omp simd reduction(+:x,y,z,t)
        for(PetscInt i=0;i<n;++i) {
            x+=a[i]*v[i]; y+=b[i]*v[i]; z+=c[i]*v[i]; t+=d[i]*v[i];
        }
        local[j]=x;local[j+1]=y;local[j+2]=z;local[j+3]=t;
    }
    for(;j<m;++j) {
        double x=0;
        #pragma omp simd reduction(+:x)
        for(PetscInt i=0;i<n;++i) x+=q[j][i]*v[i];
        local[j]=x;
    }
    PetscCallMPI(MPIU_Allreduce(local,global,m,MPIU_REAL,MPIU_SUM,comm));
    bool ok=true;
    for(j=0;j<m;++j) {
        if(PetscIsInfOrNanReal(global[j])) ok=false;
        *HH(j,it)=*HES(j,it)=global[j];
    }
    if(ok) {
        for(j=0;j+3<m;j+=4) {
            const double x=global[j],y=global[j+1],z=global[j+2],t=global[j+3];
            const auto *a=q[j],*b=q[j+1],*c=q[j+2],*d=q[j+3];
            #pragma omp simd
            for(PetscInt i=0;i<n;++i) v[i]-=(x*a[i]+y*b[i])+(z*c[i]+t*d[i]);
        }
        for(;j<m;++j) {
            const double x=global[j];
            #pragma omp simd
            for(PetscInt i=0;i<n;++i) v[i]-=x*q[j][i];
        }
    }
    for(j=0;j<m;++j) PetscCall(VecRestoreArrayRead(VEC_VV(j),q+j));
    PetscCall(VecRestoreArray(w,&v));
    PetscCall(PetscLogFlops(4.0*m*n));
    PetscCall(PetscLogEventEnd(fused_event,ksp,0,0,0));
    PetscCheck(ok,comm,PETSC_ERR_FP,"Nonfinite projection coefficient in FGMRES");
    PetscFunctionReturn(PETSC_SUCCESS);
}
}
PetscErrorCode install_fused_cgs(KSP ksp)
{
    PetscFunctionBegin;
    PetscBool enabled=PETSC_FALSE;
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-eon_simd_cgs",&enabled,nullptr));
    if(!enabled) PetscFunctionReturn(PETSC_SUCCESS);
    PetscBool fgm;
    PetscCall(PetscObjectTypeCompare((PetscObject)ksp,KSPFGMRES,&fgm));
    PetscCheck(fgm,PetscObjectComm((PetscObject)ksp),PETSC_ERR_SUP,"FGMRES only");
    auto *fgmres=static_cast<KSP_FGMRES*>(ksp->data);
    PetscCheck(fgmres->max_k<=max_cols && fgmres->cgstype==KSP_GMRES_CGS_REFINE_NEVER &&
               (fgmres->orthog==KSPGMRESClassicalGramSchmidtOrthogonalization || fgmres->orthog==fused_step),
               PetscObjectComm((PetscObject)ksp),PETSC_ERR_SUP,"Expected one-pass CGS, restart <=128");
    if(fused_event<0) PetscCall(PetscLogEventRegister("EONFusedCGS",KSP_CLASSID,&fused_event));
    PetscCall(KSPGMRESSetOrthogonalization(ksp,fused_step));
    PetscFunctionReturn(PETSC_SUCCESS);
}
