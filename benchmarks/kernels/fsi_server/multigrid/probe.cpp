// Standalone CPU smoother check on a manufactured, distributed SPD operator.
#include <petscksp.h>
#include <algorithm>
#include <cmath>

static PetscErrorCode run()
{
    PetscFunctionBeginUser;
    MPI_Comm comm = PETSC_COMM_WORLD;
    PetscInt n = 12, nc = 3, reps = 5;
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-side",&n,nullptr));
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-components",&nc,nullptr));
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,"-repeats",&reps,nullptr));
    PetscCheck(n >= 4 && n <= 100 && (nc == 1 || nc == 3) && reps >= 1,comm,PETSC_ERR_ARG_OUTOFRANGE,
               "Expected side 4..100, components 1 or 3, repeats >= 1");
    PetscInt nodes = n*n*n, local_nodes = PETSC_DECIDE;
    PetscCall(PetscSplitOwnership(comm,&local_nodes,&nodes));
    Mat A;
    PetscCall(MatCreateAIJ(comm,nc*local_nodes,nc*local_nodes,nodes*nc,nodes*nc,
                           6+nc,nullptr,6,nullptr,&A));
    PetscCall(MatSetBlockSize(A,nc));
    PetscInt first,last;
    PetscCall(MatGetOwnershipRange(A,&first,&last));
    for (PetscInt r = first; r < last; ++r) {
        const PetscInt node = r/nc;
        PetscScalar diagonal = 0.1;
        // Weighted seven-point stencil with a positive inter-component penalty.
        PetscInt stride = 1;
        for (PetscReal w : {1.,0.5,0.05}) {
            for (PetscInt sign : {-1,1}) {
                diagonal += w;
                if ((node/stride)%n != (sign == -1 ? 0 : n-1))
                    PetscCall(MatSetValue(A,r,r+sign*nc*stride,-w,INSERT_VALUES));
            }
            stride *= n;
        }
        for (PetscInt c = 0; c < nc; ++c) if (c != r%nc) {
            diagonal += 0.25;
            PetscCall(MatSetValue(A,r,node*nc+c,-0.25,INSERT_VALUES));
        }
        PetscCall(MatSetValue(A,r,r,diagonal,INSERT_VALUES));
    }
    PetscCall(MatAssemblyBegin(A,MAT_FINAL_ASSEMBLY));
    PetscCall(MatAssemblyEnd(A,MAT_FINAL_ASSEMBLY));
    Vec rhs,x,work;
    PetscCall(MatCreateVecs(A,&x,&rhs));
    PetscCall(VecDuplicate(rhs,&work));
    PetscScalar *data;
    PetscCall(VecGetArray(rhs,&data));
    for (PetscInt r=first; r<last; ++r) data[r-first] = 1 + 0.3*std::sin(0.1*r);
    PetscCall(VecRestoreArray(rhs,&data));
    PetscReal bnorm;
    PetscCall(VecNorm(rhs,NORM_2,&bnorm));
    PC pc;
    PetscCall(PCCreate(comm,&pc));
    PetscCall(PCSetOperators(pc,A,A));
    PetscCall(PCSetFromOptions(pc));
    for (int generation = 0; generation < 2; ++generation) {
        if (generation) {
            PetscCall(MatShift(A,0.02));
            PetscCall(PCSetOperators(pc,A,A));
        }
        double t0=MPI_Wtime();
        PetscCall(PCSetUp(pc));
        PetscCall(PCSetUpOnBlocks(pc));
        double t1=MPI_Wtime();
        for (PetscInt rep=0; rep<reps; ++rep) PetscCall(PCApply(pc,rhs,x));
        double t2=MPI_Wtime();
        PetscCall(MatMult(A,x,work));
        PetscCall(VecAXPY(work,-1,rhs));
        PetscReal norm;
        PetscCall(VecNorm(work,NORM_2,&norm));
        PetscCheck(!PetscIsInfOrNanReal(norm),comm,PETSC_ERR_FP,"nonfinite PC output");
        double times[2]={t1-t0,(t2-t1)/reps}, peak[2];
        PetscCallMPI(MPI_Allreduce(times,peak,2,MPI_DOUBLE,MPI_MAX,comm));
        PetscCall(PetscPrintf(comm,"amg_probe generation=%d rows=%" PetscInt_FMT
                              " setup_s=%.9g apply_s=%.9g residual_ratio=%.12g\n",
                              generation,nodes*nc,peak[0],peak[1],double(norm/bnorm)));
    }
    PetscCall(PCViewFromOptions(pc,nullptr,"-view_probe"));
    PetscCall(PCDestroy(&pc));
    PetscCall(VecDestroy(&rhs));
    PetscCall(VecDestroy(&x));
    PetscCall(VecDestroy(&work));
    PetscCall(MatDestroy(&A));
    PetscFunctionReturn(PETSC_SUCCESS);
}

int main(int argc,char **argv)
{
    PetscCall(PetscInitialize(&argc,&argv,nullptr,nullptr));
    PetscCall(run());
    PetscCall(PetscFinalize());
    return 0;
}
