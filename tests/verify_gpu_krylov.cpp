#include "../src/algebra/linear/gpu_solver.hpp"
#include "eonsim/linear_system.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

namespace {
using namespace eonsim;
using V=PetscOwner<Vec,VecDestroy>;
void require(bool ok,const char* message) {
    if(!ok) throw std::runtime_error(message);
}

// A monitor must see the current correction, including inside a restart.
struct Monitor {
    V residual,iterate;
    int samples=0;
    double worst=0.;
    static PetscErrorCode inspect(KSP solver,PetscInt,double estimate,void* ctx) {
        auto& self=*static_cast<Monitor*>(ctx);
        Vec x,b;
        Mat a;
        PetscCall(KSPBuildSolution(solver,self.iterate.get(),&x));
        PetscCall(KSPGetRhs(solver,&b));
        PetscCall(KSPGetOperators(solver,&a,nullptr));
        PetscCall(MatMult(a,x,self.residual.get()));
        PetscCall(VecAXPY(self.residual.get(),-1.,b));
        double actual=0.;
        PetscCall(VecNorm(self.residual.get(),NORM_2,&actual));
        PetscCheck(std::isfinite(actual)&&std::isfinite(estimate),PETSC_COMM_WORLD,PETSC_ERR_FP,"Non-finite monitoring norm");
        self.worst=std::max(self.worst,std::abs(actual-estimate));
        ++self.samples;
        return PETSC_SUCCESS;
    }
};

// The singular Laplacian requires a collective projection immediately after
// PCApply. One failing rank must not leave its peers in that projection.
void rank_failures(gpu::Options options) {
    const auto comm=PETSC_COMM_WORLD;
    int rank,total;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&total);
    if(total==1) return;
    options.report=false;
    auto bad=options;
    if(rank==total-1) bad.device=std::numeric_limits<int>::max();
    bool rejected=false;
    try { (void)gpu::select_device(comm,bad,"test"); }
    catch(const std::runtime_error& e) {
        rejected=std::strstr(e.what(),"visible CUDA devices")!=nullptr;
    }
    require(rejected,"Invalid remote device was not rejected collectively");
    constexpr PetscInt size=17;
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,size,size,3,nullptr,2,nullptr,a.put()));
    PetscInt first,last;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&first,&last));
    for(PetscInt i=first;i<last;++i) {
        if(i) EONSIM_PETSC(MatSetValue(a.get(),i,i-1,-1.,INSERT_VALUES));
        if(i+1<size) EONSIM_PETSC(MatSetValue(a.get(),i,i+1,-1.,INSERT_VALUES));
        EONSIM_PETSC(MatSetValue(a.get(),i,i,(i&&i+1<size)?2.:1.,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> space;
    EONSIM_PETSC(MatNullSpaceCreate(comm,PETSC_TRUE,0,nullptr,space.put()));
    EONSIM_PETSC(MatSetNullSpace(a.get(),space.get()));
    for(bool api_error:{false,true}) {
        V x,b;
        EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),b.put()));
        EONSIM_PETSC(VecSet(b.get(),0.));
        if(first==0) EONSIM_PETSC(VecSetValue(b.get(),0,1.,INSERT_VALUES));
        if(last==size) EONSIM_PETSC(VecSetValue(b.get(),size-1,-1.,INSERT_VALUES));
        EONSIM_PETSC(VecAssemblyBegin(b.get()));
        EONSIM_PETSC(VecAssemblyEnd(b.get()));
        PetscOwner<KSP,KSPDestroy> ksp;
        EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        EONSIM_PETSC(KSPSetOperators(ksp.get(),a.get(),a.get()));
        EONSIM_PETSC(KSPSetType(ksp.get(),KSPCG));
        EONSIM_PETSC(KSPSetNormType(ksp.get(),KSP_NORM_UNPRECONDITIONED));
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
        EONSIM_PETSC(PCSetType(pc,PCSHELL));
        int fault=rank==total-1?(api_error?2:1):0;
        EONSIM_PETSC(PCShellSetContext(pc,&fault));
        EONSIM_PETSC(PCShellSetApply(pc,[](PC p,Vec in,Vec out)->PetscErrorCode {
            int* mode=nullptr;
            PetscCall(PCShellGetContext(p,&mode));
            if(*mode==2) return PETSC_ERR_USER;
            PetscCall(VecCopy(in,out));
            if(*mode==1) PetscCall(PCSetFailedReason(p,PC_SUBPC_ERROR));
            return PETSC_SUCCESS;
        }));
        gpu::configure(ksp.get(),options);
        EONSIM_PETSC(PetscPushErrorHandler(PetscReturnErrorHandler,nullptr));
        const auto code=KSPSolve(ksp.get(),b.get(),x.get());
        EONSIM_PETSC(PetscPopErrorHandler());
        if(api_error) require(code==PETSC_ERR_LIB,"Rank-local PC API failure was not propagated");
        else {
            EONSIM_PETSC(code);
            KSPConvergedReason reason;
            EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
            require(reason==KSP_DIVERGED_PC_FAILED,"Rank-local PC failed reason was lost");
        }
    }
    EONSIM_PETSC(PetscPrintf(comm,"gpu_rank_failures ranks=%d device=ok pc_reason=ok pc_error=ok\n",total));
}

void breakdown(gpu::Options options) {
    const auto comm=PETSC_COMM_WORLD;
    options.report=false;
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateAIJ(comm,PETSC_DECIDE,PETSC_DECIDE,17,17,1,nullptr,0,nullptr,a.put()));
    PetscInt first,last;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&first,&last));
    for(PetscInt i=first;i<last;++i) EONSIM_PETSC(MatSetValue(a.get(),i,i,-1.,INSERT_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    V rhs,x;
    EONSIM_PETSC(MatCreateVecs(a.get(),x.put(),rhs.put()));
    EONSIM_PETSC(VecSet(rhs.get(),1.));
    PetscOwner<KSP,KSPDestroy> owner;
    EONSIM_PETSC(KSPCreate(comm,owner.put()));
    auto solver=owner.get();
    EONSIM_PETSC(KSPSetType(solver,KSPCG));
    EONSIM_PETSC(KSPSetNormType(solver,KSP_NORM_UNPRECONDITIONED));
    EONSIM_PETSC(KSPSetInitialGuessNonzero(solver,PETSC_TRUE));
    EONSIM_PETSC(KSPSetOperators(solver,a.get(),a.get()));
    gpu::configure(solver,options);
    for(int pass=0;pass<3;++pass) {
        if(pass==2) {
            EONSIM_PETSC(KSPReset(solver));
            EONSIM_PETSC(MatScale(a.get(),-1.));
            EONSIM_PETSC(KSPSetOperators(solver,a.get(),a.get()));
        }
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(solver,&pc));
        EONSIM_PETSC(PCSetType(pc,pass?PCJACOBI:PCNONE));
        EONSIM_PETSC(VecSet(x.get(),.25));
        EONSIM_PETSC(KSPSolve(solver,rhs.get(),x.get()));
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetConvergedReason(solver,&reason));
        if(pass==0) require(reason==KSP_DIVERGED_INDEFINITE_MAT,"Missing CG curvature failure");
        if(pass==1) require(reason==KSP_DIVERGED_INDEFINITE_PC,"Missing CG PC failure");
        if(pass==2) require(reason>0,"KSP reset lost the CUDA configuration");
        EONSIM_PETSC(VecShift(x.get(),pass==2?-1.:-.25));
        double error;
        EONSIM_PETSC(VecNorm(x.get(),NORM_INFINITY,&error));
        require(error<1.e-13,"Breakdown changed the accepted iterate or reset returned stale data");
    }
}

void solve(bool cg,bool empty,const gpu::Options& options) {
    const auto comm=PETSC_COMM_WORLD;
    int rank=0,total=0;
    MPI_Comm_rank(comm,&rank);
    MPI_Comm_size(comm,&total);
    const PetscInt size=empty?13:521;
    const PetscInt local=empty?(rank==0?size:0):PETSC_DECIDE;
    PetscOwner<Mat,MatDestroy> a;
    EONSIM_PETSC(MatCreateAIJ(comm,local,local,size,size,4,nullptr,empty?0:4,nullptr,a.put()));
    PetscInt first,last;
    EONSIM_PETSC(MatGetOwnershipRange(a.get(),&first,&last));
    for(PetscInt i=first;i<last;++i) {
        EONSIM_PETSC(MatSetValue(a.get(),i,i,3.+.01*(i%7),INSERT_VALUES));
        if(i+1<size) EONSIM_PETSC(MatSetValue(a.get(),i,i+1,-.8,INSERT_VALUES));
        // Upper triangular case has both send-only and receive-only ranks.
        if(cg&&i) EONSIM_PETSC(MatSetValue(a.get(),i,i-1,-.8,INSERT_VALUES));
    }
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    V exact,x,rhs,residual;
    Monitor monitor;
    EONSIM_PETSC(MatCreateVecs(a.get(),exact.put(),rhs.put()));
    for(auto* v:{&x,&residual,&monitor.residual,&monitor.iterate})
        EONSIM_PETSC(VecDuplicate(exact.get(),v->put()));
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    auto solver=ksp.get();
    EONSIM_PETSC(KSPSetOperators(solver,a.get(),a.get()));
    EONSIM_PETSC(KSPSetType(solver,cg?KSPCG:KSPFGMRES));
    if(!cg) EONSIM_PETSC(KSPGMRESSetRestart(solver,3));
    EONSIM_PETSC(KSPSetNormType(solver,KSP_NORM_UNPRECONDITIONED));
    EONSIM_PETSC(KSPSetTolerances(solver,1e-11,1e-13,PETSC_DEFAULT,120));
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(solver,&pc));
    EONSIM_PETSC(PCSetType(pc,empty?PCNONE:PCJACOBI));
    EONSIM_PETSC(KSPMonitorSet(solver,Monitor::inspect,&monitor,nullptr));
    gpu::configure(solver,options);
    KSPType method=nullptr;
    EONSIM_PETSC(KSPGetType(solver,&method));
    require(!std::strcmp(method,cg?"eon_cuda_cg":"eon_cuda_fgmres"),"GPU KSP was not installed");
    for(int pass=0;pass<6;++pass) {
        if(pass==2) {
            // MatShift can reinitialize the zero-row MPIAIJ diagonal block.
            // MatScale is a values-only change even on that partition.
            if(empty) EONSIM_PETSC(MatScale(a.get(),1.75));
            else EONSIM_PETSC(MatShift(a.get(),.75));
        }
        if(pass==3) {
            EONSIM_PETSC(MatSetOption(a.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
            if(first==0&&last>0) EONSIM_PETSC(MatSetValue(a.get(),0,size-1,-.2,INSERT_VALUES));
            if(cg&&last==size&&first<last) EONSIM_PETSC(MatSetValue(a.get(),size-1,0,-.2,INSERT_VALUES));
            EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
        }
        double* entries=nullptr;
        EONSIM_PETSC(VecGetArrayWrite(exact.get(),&entries));
        for(PetscInt i=first;i<last;++i) entries[i-first]=pass==4?0.:std::sin(.31*i+pass)+.1*(i%5);
        EONSIM_PETSC(VecRestoreArrayWrite(exact.get(),&entries));
        EONSIM_PETSC(MatMult(a.get(),exact.get(),rhs.get()));
        EONSIM_PETSC(VecSet(x.get(),pass==1?.1:0.));
        EONSIM_PETSC(KSPSetInitialGuessNonzero(solver,pass==1?PETSC_TRUE:PETSC_FALSE));
        if(pass==5) EONSIM_PETSC(KSPSetTolerances(solver,1e-11,1e-13,PETSC_DEFAULT,1));
        monitor.samples=0;
        EONSIM_PETSC(KSPSolve(solver,rhs.get(),x.get()));
        PetscInt count;
        KSPConvergedReason reason;
        EONSIM_PETSC(KSPGetIterationNumber(solver,&count));
        EONSIM_PETSC(KSPGetConvergedReason(solver,&reason));
        if(monitor.samples!=count+1||monitor.worst>=1.e-10)
            throw std::runtime_error("Incorrect monitored iterate at pass "+std::to_string(pass)+
                ", max residual gap "+std::to_string(monitor.worst));
        if(pass==5) {
            require(reason==KSP_DIVERGED_ITS&&count==1,"Iteration limit was silently bypassed");
            continue;
        }
        require(reason>0,"Krylov solve failed");
        require(pass==4?count==0:count>3,"Unexpected iteration count");
        EONSIM_PETSC(MatMult(a.get(),x.get(),residual.get()));
        EONSIM_PETSC(VecAXPY(residual.get(),-1.,rhs.get()));
        double norm,scale,err;
        EONSIM_PETSC(VecNorm(residual.get(),NORM_2,&norm));
        EONSIM_PETSC(VecNorm(rhs.get(),NORM_2,&scale));
        EONSIM_PETSC(VecAXPY(x.get(),-1.,exact.get()));
        EONSIM_PETSC(VecNorm(x.get(),NORM_INFINITY,&err));
        require(norm<=std::max(1.e-13,1.e-11*scale)&&err<1.e-9,"Original AIJ equation failed");
    }
    EONSIM_PETSC(PetscPrintf(comm,"gpu_probe method=%s ranks=%d empty=%d max_norm_gap=%.9g\n",
        method,total,int(empty),monitor.worst));
}
}

int main(int argc,char** argv) {
    if(PetscInitialize(&argc,&argv,nullptr,nullptr)) return 1;
    int error=0;
    try {
        const auto opt=eonsim::gpu::options(PETSC_COMM_WORLD);
        require(opt.enabled,"Run this test with -eon_gpu");
        rank_failures(opt);
        breakdown(opt);
        solve(true,false,opt);
        solve(false,false,opt);
        int ranks;
        MPI_Comm_size(PETSC_COMM_WORLD,&ranks);
        if(ranks>1) solve(false,true,opt);
    } catch(const std::exception& e) {
        std::fprintf(stderr,"GPU Krylov test: %s\n",e.what());
        error=1;
    }
    return PetscFinalize()?1:error;
}
