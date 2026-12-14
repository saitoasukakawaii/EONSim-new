#include <petscksp.h>
#include <initializer_list>

// Frozen SPD block diagnostic. All numerical workspace belongs to the caller.
struct Cycle {
    Mat a{},p{};
    Vec residual{},coarse_rhs{},coarse_sol{};
    KSP coarse{}; PC smoother{};
};

static PetscErrorCode apply(PC pc,Vec b,Vec x) {
    PetscFunctionBeginUser;
    Cycle *w=nullptr;
    PetscCall(PCShellGetContext(pc,&w));
    PetscCall(PCApply(w->smoother,b,x));
    PetscCall(MatMult(w->a,x,w->residual));
    PetscCall(VecAYPX(w->residual,-1.,b));
    PetscCall(MatMultTranspose(w->p,w->residual,w->coarse_rhs));
    PetscCall(KSPSolve(w->coarse,w->coarse_rhs,w->coarse_sol));
    KSPConvergedReason reason;
    PetscCall(KSPGetConvergedReason(w->coarse,&reason));
    PetscCheck(reason>0,PetscObjectComm((PetscObject)pc),PETSC_ERR_NOT_CONVERGED,"coarse solve");
    PetscCall(MatMultAdd(w->p,w->coarse_sol,x,x));
    PetscFunctionReturn(PETSC_SUCCESS);
}
static PetscErrorCode run() {
    PetscFunctionBeginUser;
    MPI_Comm comm=PETSC_COMM_WORLD;
    Cycle w;
    PetscViewer in,out;
    PetscCall(PetscViewerBinaryOpen(comm,"inputs.bin",FILE_MODE_READ,&in));
    for(auto slot:{&w.a,&w.p}) {
        PetscCall(MatCreate(comm,slot));
        PetscCall(MatSetType(*slot,MATAIJ));
        PetscCall(MatLoad(*slot,in));
    }
    PetscInt rows,cols,fine,coarse;
    PetscCall(MatGetSize(w.a,&rows,&cols));
    PetscCall(MatGetSize(w.p,&fine,&coarse));
    PetscCheck(rows==357 && cols==rows && fine==rows && coarse==24,comm,
               PETSC_ERR_ARG_SIZ,"Expected frozen 357-row operator and 24 coarse vectors");
    Mat ac;
    PetscCall(MatPtAP(w.a,w.p,MAT_INITIAL_MATRIX,PETSC_DEFAULT,&ac));
    PetscCall(KSPCreate(comm,&w.coarse));
    PetscCall(KSPSetOperators(w.coarse,ac,ac));
    PetscCall(KSPSetType(w.coarse,KSPPREONLY));
    PC factor;
    PetscCall(KSPGetPC(w.coarse,&factor));
    PetscCall(PCSetType(factor,PCLU));
    PetscCall(PCFactorSetMatSolverType(factor,MATSOLVERMUMPS));
    PetscCall(KSPSetUp(w.coarse));
    Vec b,x;
    PetscCall(MatCreateVecs(w.a,&x,&b));
    PetscCall(VecDuplicate(b,&w.residual));

    PetscCall(MatCreateVecs(ac,&w.coarse_sol,&w.coarse_rhs));
    PetscCall(PCCreate(comm,&w.smoother));
    PetscCall(PCSetType(w.smoother,PCASM));
    PetscCall(PCSetOperators(w.smoother,w.a,w.a));
    PetscMPIInt size;
    PetscCallMPI(MPI_Comm_size(comm,&size));
    PetscCheck(8%size==0,comm,PETSC_ERR_SUP,"Expected 1,2,4 or 8 ranks");
    PetscCall(PCASMSetLocalSubdomains(w.smoother,8/size,nullptr,nullptr));
    PetscCall(PCASMSetOverlap(w.smoother,2));
    PetscCall(PCASMSetType(w.smoother,PC_ASM_RESTRICT));
    PetscCall(PCSetUp(w.smoother));
    KSP *local;
    PetscInt count;
    PetscCall(PCASMGetSubKSP(w.smoother,&count,nullptr,&local));
    for(PetscInt i=0;i<count;++i) {
        PC sub;
        Mat mat;
        PetscInt rows,total;
        PetscCall(KSPGetOperators(local[i],&mat,nullptr));
        PetscCall(MatGetSize(mat,&rows,nullptr));
        PetscCall(MatGetSize(w.a,&total,nullptr));
        PetscCall(PetscSynchronizedPrintf(comm,"subdomain %d of %d\n",int(rows),int(total)));
        PetscCheck(rows<total,comm,PETSC_ERR_SUP,"Whole-block factor forbidden");
        PetscCall(KSPSetType(local[i],KSPPREONLY));
        PetscCall(KSPGetPC(local[i],&sub));
        PetscCall(PCSetType(sub,PCLU));
        PetscCall(KSPSetUp(local[i]));
    }

    PetscCall(PetscSynchronizedFlush(comm,PETSC_STDOUT));
    PC pc;
    PetscCall(PCCreate(comm,&pc));
    PetscCall(PCSetType(pc,PCSHELL));
    PetscCall(PCShellSetContext(pc,&w));
    PetscCall(PCShellSetApply(pc,apply));
    PetscCall(PCSetOperators(pc,w.a,w.a));
    PetscCall(PCSetUp(pc));
    KSP solver;
    PetscCall(KSPCreate(comm,&solver));
    PetscCall(KSPSetType(solver,KSPFGMRES));
    PetscCall(KSPGMRESSetRestart(solver,30));
    PetscCall(KSPGMRESSetCGSRefinementType(solver,KSP_GMRES_CGS_REFINE_ALWAYS));
    PetscCall(KSPSetPCSide(solver,PC_RIGHT));
    PetscCall(KSPSetNormType(solver,KSP_NORM_UNPRECONDITIONED));
    PetscCall(KSPSetInitialGuessNonzero(solver,PETSC_FALSE));
    PetscCall(KSPSetTolerances(solver,5e-11,5e-24,PETSC_DEFAULT,100));
    PetscCall(KSPSetOperators(solver,w.a,w.a));
    PetscCall(KSPSetPC(solver,pc));
    // The capture contains three trajectories on the same frozen operator.
    // Never carry a previous column's initial guess or remaining budget.
    PetscInt failed=0;

    PetscCall(PetscViewerBinaryOpen(comm,"output.bin",FILE_MODE_WRITE,&out));
    for(int col=0;col<300;++col) {
        PetscCall(VecLoad(b,in));
        PetscCall(KSPSolve(solver,b,x));
        KSPConvergedReason reason;
        PetscInt its;
        PetscReal bnorm,rnorm;
        PetscCall(KSPGetConvergedReason(solver,&reason));
        PetscCall(KSPGetIterationNumber(solver,&its));
        PetscCall(MatMult(w.a,x,w.residual));
        PetscCall(VecAXPY(w.residual,-1.,b));
        PetscCall(VecNorm(b,NORM_2,&bnorm));
        PetscCall(VecNorm(w.residual,NORM_2,&rnorm));
        const PetscReal limit=PetscMax(1.e-23,1.e-10*bnorm);
        if(reason>0 && !PetscIsInfOrNanReal(rnorm) && rnorm>limit && its<100) {
            PetscCall(PetscPrintf(comm,"gap %d %d %.17g\n",col+1,int(its),double(rnorm/limit)));
            PetscCall(KSPSetInitialGuessNonzero(solver,PETSC_TRUE));
            PetscCall(KSPSetTolerances(solver,5e-11,5e-24,PETSC_DEFAULT,100-its));
            PetscCall(KSPSolve(solver,b,x));
            PetscInt extra;
            PetscCall(KSPGetIterationNumber(solver,&extra));
            its+=extra;
            PetscCheck(its<=100,comm,PETSC_ERR_PLIB,"Combined iteration cap exceeded");
            PetscCall(KSPGetConvergedReason(solver,&reason));
            PetscCall(MatMult(w.a,x,w.residual));
            PetscCall(VecAXPY(w.residual,-1.,b));
            PetscCall(VecNorm(w.residual,NORM_2,&rnorm));
            PetscCall(KSPSetInitialGuessNonzero(solver,PETSC_FALSE));
            PetscCall(KSPSetTolerances(solver,5e-11,5e-24,PETSC_DEFAULT,100));
        }

        if(reason<=0||PetscIsInfOrNanReal(limit)||!(rnorm<=limit)) ++failed;
        PetscCall(PetscPrintf(comm,"column %d %d %d %.17g %.17g\n",col+1,int(reason),int(its),double(rnorm),double(limit)));

        PetscCall(VecView(x,out));
    }
    PetscCall(PetscViewerDestroy(&in));
    PetscCall(PetscViewerDestroy(&out));
    PetscCall(PetscPrintf(comm,"failed %d\n",int(failed)));
    PetscCall(KSPDestroy(&solver));
    PetscCall(PCDestroy(&pc));
    PetscCall(PCDestroy(&w.smoother));
    PetscCall(KSPDestroy(&w.coarse));
    for(auto slot:{&w.residual,&w.coarse_rhs,&w.coarse_sol,&b,&x}) PetscCall(VecDestroy(slot));
    for(auto slot:{&ac,&w.p,&w.a}) PetscCall(MatDestroy(slot));
    PetscCheck(!failed,comm,PETSC_ERR_NOT_CONVERGED,"Frozen structure residual gate failed");
    PetscFunctionReturn(PETSC_SUCCESS);
}
int main(int argc,char** argv) {
    PetscCall(PetscInitialize(&argc,&argv,nullptr,nullptr));
    PetscCall(run());
    PetscCall(PetscFinalize());
}
