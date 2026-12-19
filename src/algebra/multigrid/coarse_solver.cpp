#include "hierarchy.hpp"
#include <algorithm>
#include <cstring>

namespace eonsim::fsi_mg_detail {
namespace {
void option_default(const std::string& name,const char* value) {
    PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,name.c_str(),&set));
    if(!set) EONSIM_PETSC(PetscOptionsSetValue(nullptr,name.c_str(),value));
}
} // namespace

void Hierarchy::configure_coarse() {
    int size=1; MPI_Comm_size(comm,&size);
    PetscInt rows=0;
    EONSIM_PETSC(MatGetSize(levels.back().matrix.get(),&rows,nullptr));
    const auto requested=configuration.coarse_processes==0?static_cast<PetscInt>(size):
        std::min<PetscInt>(size,configuration.coarse_processes);
    PetscInt target=requested;
    if(configuration.coarse_rows_per_rank) {
        // Avoid a single rank on a nontrivial distributed coarse problem.
        // Use the smallest admissible communicator meeting the load target.
        const auto budget=configuration.coarse_rows_per_rank;
        const auto minimum=rows==1?1:std::min<PetscInt>(size,std::max<PetscInt>(2,1+(rows-1)/budget));
        target=minimum;
        while(size%target!=0) ++target;
    } else {
        while(target>1&&size%target!=0) --target;
    }
    stats.coarse_processes=target;
    EONSIM_PETSC(KSPCreate(comm,coarse.put()));
    const auto coarse_prefix=prefix+"monolithic_mg_coarse_";
    const auto prefer_pivoted_local_lu=[&](const std::string& sub_prefix) {
        const auto solver_option="-"+sub_prefix+"pc_factor_mat_solver_type";
        PetscBool explicit_solver=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,solver_option.c_str(),&explicit_solver));
        char local_pc[32]="lu";
        EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,("-"+sub_prefix+"pc_type").c_str(),local_pc,sizeof(local_pc),nullptr));
        // ASM's matrices are sequential even when the coarse operator is
        // distributed. PETSc's native sparse LU has no numerical row
        // pivoting and can reject a nonsingular saddle block. Select the
        // available pivoted backend, never a shift or a smaller pivot gate.
        PetscOwner<Mat,MatDestroy> probe;
        EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,1,1,1,nullptr,probe.put()));
        PetscBool available=PETSC_FALSE;
        EONSIM_PETSC(MatGetFactorAvailable(probe.get(),MATSOLVERMUMPS,MAT_FACTOR_LU,&available));
        int local=available?1:0,all=0;
        EONSIM_PETSC(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,comm));
        // Keep this collective unconditional: PETSc options can differ
        // by rank even when the hierarchy itself is collective.
        if(all&&!explicit_solver&&std::strcmp(local_pc,"lu")==0)
            option_default(solver_option,"mumps");
    };
    EONSIM_PETSC(KSPSetOptionsPrefix(coarse.get(),coarse_prefix.c_str()));
    EONSIM_PETSC(KSPSetOperators(coarse.get(),levels.back().matrix.get(),levels.back().matrix.get()));
    PC pc=nullptr; EONSIM_PETSC(KSPGetPC(coarse.get(),&pc));
    if(target<size) {
        EONSIM_PETSC(KSPSetType(coarse.get(),KSPPREONLY));
        EONSIM_PETSC(PCSetType(pc,PCTELESCOPE));
        EONSIM_PETSC(PCTelescopeSetReductionFactor(pc,size/target));
        EONSIM_PETSC(PCTelescopeSetIgnoreDM(pc,PETSC_TRUE));
        option_default("-"+coarse_prefix+"telescope_ksp_type",target==1?"preonly":"gmres");
        option_default("-"+coarse_prefix+"telescope_pc_type",target==1?"lu":"asm");
        option_default("-"+coarse_prefix+"telescope_sub_ksp_type","preonly");
        option_default("-"+coarse_prefix+"telescope_sub_pc_type","lu");
        if(target>1) prefer_pivoted_local_lu(coarse_prefix+"telescope_sub_");
        option_default("-"+coarse_prefix+"telescope_ksp_rtol","1e-12");
        option_default("-"+coarse_prefix+"telescope_ksp_max_it","200");
    } else if(size==1) {
        EONSIM_PETSC(KSPSetType(coarse.get(),KSPPREONLY)); EONSIM_PETSC(PCSetType(pc,PCLU));
    } else {
        EONSIM_PETSC(KSPSetType(coarse.get(),KSPGMRES));
        EONSIM_PETSC(KSPSetTolerances(coarse.get(),1e-12,PETSC_DEFAULT,PETSC_DEFAULT,200));
        EONSIM_PETSC(KSPSetNormType(coarse.get(),KSP_NORM_UNPRECONDITIONED));
        EONSIM_PETSC(PCSetType(pc,PCASM)); EONSIM_PETSC(PCASMSetOverlap(pc,1));
        option_default("-"+coarse_prefix+"sub_ksp_type","preonly");
        option_default("-"+coarse_prefix+"sub_pc_type","lu");
        prefer_pivoted_local_lu(coarse_prefix+"sub_");
    }
    EONSIM_PETSC(KSPSetFromOptions(coarse.get()));
    if(target<size) {
        PCType selected=nullptr; EONSIM_PETSC(PCGetType(pc,&selected));
        check(comm,selected&&std::strcmp(selected,PCTELESCOPE)==0,
            "coarse_processes requires PCTELESCOPE; coarse pc_type overrode the requested aggregation");
        PetscInt reduction=0; EONSIM_PETSC(PCTelescopeGetReductionFactor(pc,&reduction));
        check(comm,reduction==size/target,"coarse telescope reduction conflicts with coarse_processes");
    }
    EONSIM_PETSC(KSPSetErrorIfNotConverged(coarse.get(),PETSC_FALSE));
    EONSIM_PETSC(KSPSetUp(coarse.get()));
    EONSIM_PETSC(KSPSetReusePreconditioner(coarse.get(),PETSC_TRUE));
}
} // namespace eonsim::fsi_mg_detail
