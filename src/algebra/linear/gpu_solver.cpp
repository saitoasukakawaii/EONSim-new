#include "gpu_solver.hpp"
#include "eonsim/linear_system.hpp"
#include "../../core/collective_stage.hpp"
#include <cstring>

namespace eonsim::gpu {
#ifdef EONSIM_HAVE_CUDA
void install(KSP solver,const Options& options,bool cg,int restart,OperatorFactory factory);
#endif

void configure(KSP solver,const Options& opt,OperatorFactory factory) {
    if(!opt.enabled) return;
#ifdef EONSIM_HAVE_CUDA
    const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(solver));
    KSPType type=nullptr;
    PCSide side;
    KSPNormType norm;
    PetscBool scaled=PETSC_FALSE;
    EONSIM_PETSC(KSPGetType(solver,&type));
    EONSIM_PETSC(KSPGetPCSide(solver,&side));
    EONSIM_PETSC(KSPGetNormType(solver,&norm));
    EONSIM_PETSC(KSPGetDiagonalScale(solver,&scaled));
    const bool cg=type&&!std::strcmp(type,KSPCG);
    const bool flexible=type&&!std::strcmp(type,KSPFGMRES);
    PetscInt restart=0;
    if(flexible) EONSIM_PETSC(KSPGMRESGetRestart(solver,&restart));
    const bool valid=!scaled&&norm==KSP_NORM_UNPRECONDITIONED&&
        ((cg&&side==PC_LEFT)||(flexible&&side==PC_RIGHT&&restart>=1&&restart<=512));
    PetscReal tolerances[3],root[3];
    PetscInt limit;
    EONSIM_PETSC(KSPGetTolerances(solver,tolerances,tolerances+1,tolerances+2,&limit));
    std::memcpy(root,tolerances,sizeof(root));
    collective::check(comm,MPI_Bcast(root,3,MPIU_REAL,0,comm));
    const PetscInt mode=(factory?1:0)|(opt.schur?2:0)|(opt.check_schur?4:0)|(opt.sell.share?8:0);
    PetscInt request[]={valid?1:0,restart,~restart,limit,~limit,std::memcmp(root,tolerances,sizeof(root))?0:1,
                        mode,~mode,opt.sell.height,~opt.sell.height,opt.sell.sigma,~opt.sell.sigma};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,request,12,MPIU_INT,MPI_MIN,comm));
    if(!request[0]||request[1]!=~request[2])
        throw std::runtime_error("-eon_gpu requires unscaled CG (left) or FGMRES (right, restart 1..512) with an unpreconditioned norm");
    if(request[3]!=~request[4]||!request[5])
        throw std::runtime_error("CUDA solver tolerances and iteration limits must agree across ranks");
    if(request[6]!=~request[7]) throw std::runtime_error("CUDA operator and Schur options must agree across ranks");
    if(request[8]!=~request[9]||request[10]!=~request[11]||!opt.sell.valid())
        throw std::runtime_error("CUDA SELL layout must be valid and agree across ranks");
    if(opt.sell.height&&factory) throw std::runtime_error("-eon_gpu_sell requires an assembled AIJ operator");
    if((opt.schur&&(cg||factory))||(opt.check_schur&&!opt.schur))
        throw std::runtime_error("-eon_gpu_schur requires assembled FGMRES");
    install(solver,opt,cg,static_cast<int>(restart),factory);
#else
    (void)solver; (void)factory;
    throw std::runtime_error("-eon_gpu requires a CUDA build (-DEONSIM_ENABLE_CUDA=ON)");
#endif
}
} // namespace eonsim::gpu
