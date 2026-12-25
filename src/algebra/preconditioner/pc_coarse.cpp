#include "pc_internal.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>

namespace eonsim {
namespace {
bool diagonal_preconditioner(MPI_Comm comm,Mat matrix) {
    PetscBool rows_available=PETSC_FALSE;
    EONSIM_PETSC(MatHasOperation(matrix,MATOP_GET_ROW,&rows_available));
    bool diagonal=rows_available;
    if(rows_available) {
        PetscInt begin=0,end=0;
        EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
        for(PetscInt row=begin;row<end&&diagonal;++row) {
            PetscInt count=0; const PetscInt* columns=nullptr; const PetscScalar* values=nullptr;
            EONSIM_PETSC(MatGetRow(matrix,row,&count,&columns,&values));
            bool present=false;
            for(PetscInt j=0;j<count;++j) {
                diagonal=diagonal&&std::isfinite(values[j]);
                if(columns[j]==row) { present=true; diagonal=diagonal&&values[j]!=0.; }
                else diagonal=diagonal&&values[j]==0.;
            }
            EONSIM_PETSC(MatRestoreRow(matrix,row,&count,&columns,&values));
            diagonal=diagonal&&present;
        }
    }
    int local=diagonal,all=0;
    if(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS)
        throw std::runtime_error("PC diagonal-block classification communication failed");
    return all!=0;
}
// The GAMG hierarchy can be replaced when a field block is set up again.
// Query its live coarse KSP after setup and key the decision to that KSP's
// operator, nonzero pattern and numeric generation on every owning rank.
PetscLogEvent outer_orthogonalization=-1;
template<PetscErrorCode (*Original)(KSP,PetscInt)>
PetscErrorCode profile_outer_orthogonalization(KSP ksp,PetscInt iteration) {
    PetscFunctionBeginUser;
    PetscCall(PetscLogEventBegin(outer_orthogonalization,ksp,nullptr,nullptr,nullptr));
    const auto error=Original(ksp,iteration);
    PetscCall(PetscLogEventEnd(outer_orthogonalization,ksp,nullptr,nullptr,nullptr));
    PetscCall(error);
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode read_profile_switch(KSP solver,PetscBool* enabled) {
    PetscFunctionBeginUser;
    MPI_Comm comm=PetscObjectComm(reinterpret_cast<PetscObject>(solver));
    PetscBool value=PETSC_FALSE;
    const auto error=PetscOptionsGetBool(nullptr,nullptr,"-pc_plan_coarse_cost_profile",&value,nullptr);
    // The options database is process-local. Include parse errors in the vote
    // so every parent either installs its callbacks or returns the same error.
    const int local=error?4:(value?2:1);
    int flags=0;
    PetscCallMPI(MPI_Allreduce(&local,&flags,1,MPI_INT,MPI_BOR,comm));
    PetscCheck(flags==1||flags==2,comm,PETSC_ERR_ARG_INCOMP,
               "Measured coarse cost profiling must be a valid, uniform boolean on the KSP communicator");
    *enabled=flags==2?PETSC_TRUE:PETSC_FALSE;
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace
void pc_detail::measure_outer_orthogonalization(KSP solver) {
    PetscBool enabled=PETSC_FALSE;
    EONSIM_PETSC(read_profile_switch(solver,&enabled));
    if(!enabled) return;
    PetscBool fgmres=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(solver),KSPFGMRES,&fgmres));
    if(!fgmres) return;
    if(outer_orthogonalization<0)
        EONSIM_PETSC(PetscLogEventRegister("EonOuterOrthog",KSP_CLASSID,&outer_orthogonalization));
    PetscErrorCode (*method)(KSP,PetscInt)=nullptr;
    EONSIM_PETSC(KSPGMRESGetOrthogonalization(solver,&method));
    if(method==KSPGMRESClassicalGramSchmidtOrthogonalization)
        EONSIM_PETSC(KSPGMRESSetOrthogonalization(solver,profile_outer_orthogonalization<KSPGMRESClassicalGramSchmidtOrthogonalization>));
    else if(method==KSPGMRESModifiedGramSchmidtOrthogonalization)
        EONSIM_PETSC(KSPGMRESSetOrthogonalization(solver,profile_outer_orthogonalization<KSPGMRESModifiedGramSchmidtOrthogonalization>));
}
namespace {
struct CoarseProfile {
    PetscBool enabled=PETSC_FALSE;
    bool initialized=false,wrapped=false;
    int generation=0,rank=-1;
    char field[128]{};
    PetscLogStage parent_stage=-1,child_stage=-1;
    PetscInt checks=0,returns=0,child_calls=0,local_rows=0;
    double local_check=0.,check_mpi=0.,return_mpi=0.,parent_time=0.,child_time=0.,start=0.;
};
struct CoarseGeneration {
    CoarseProfile profile;
    PetscObjectId matrix=0,pc_id=0,pmat=0;
    PetscObjectState graph=-1,values=-1;
    PetscInt calls=0,budget=-1,verified_pairs=0,retained_calls=0,child_returns=0;
    CoarseGeneration* reporting_parent=nullptr;
    bool wrapped=false;
    PetscBool child_lu=PETSC_FALSE;
};
constexpr auto generation_key="EONSimMeasuredCoarseGeneration";

bool write_profile(const CoarseProfile& p) {
    std::ofstream file("coarse-cost-rank"+std::to_string(p.rank)+".tsv",std::ios::app);
    file<<std::setprecision(17)<<p.field<<'\t'<<p.generation<<'\t'<<p.rank<<'\t'<<p.local_rows
        <<'\t'<<p.checks<<'\t'<<p.local_check<<'\t'<<p.check_mpi<<'\t'<<p.returns
        <<'\t'<<p.return_mpi<<'\t'<<p.parent_time<<'\t'<<p.child_calls<<'\t'<<p.child_time<<'\t'<<int(p.wrapped)<<'\n';
    file.close();
    if(!file.good()) {
        std::fprintf(stderr,"coarse_profile_write_failed field=%s generation=%d rank=%d\n",p.field,p.generation,p.rank);
        return false;
    }
    return true;
}
PetscErrorCode begin_profile(KSP ksp,Mat matrix,CoarseProfile& p) {
    PetscFunctionBeginUser;
    MPI_Comm comm=PetscObjectComm(reinterpret_cast<PetscObject>(ksp));
    const int failed=p.generation && !write_profile(p);
    p.generation=0; // A partial append cannot be retried safely.
    int any_failed=0;
    PetscCallMPI(MPI_Allreduce(&failed,&any_failed,1,MPI_INT,MPI_MAX,comm));
    PetscCheck(!any_failed,comm,PETSC_ERR_FILE_WRITE,"Cannot save the preceding coarse cost generation");
    p=CoarseProfile{};
    p.initialized=true; p.enabled=PETSC_TRUE;
    const char* prefix=nullptr;
    PetscCall(KSPGetOptionsPrefix(ksp,&prefix));
    PetscCall(PetscStrncpy(p.field,prefix?prefix:"unnamed",sizeof(p.field)));
    static std::map<std::string,int> generations;
    p.generation=++generations[p.field];
    PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD,&p.rank));
    PetscCall(MatGetLocalSize(matrix,&p.local_rows,nullptr));
    const auto base=std::string("Measured-")+p.field+std::to_string(p.generation);
    PetscCall(PetscLogStageRegister((base+"-parent").c_str(),&p.parent_stage));
    PetscCall(PetscLogStageRegister((base+"-child").c_str(),&p.child_stage));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode start_profile(KSP,Vec,Vec,void* context) {
    PetscFunctionBeginUser;
    auto& state=*static_cast<CoarseGeneration*>(context);
    auto* parent=state.reporting_parent;
    auto& p=parent?parent->profile:state.profile;
    PetscCall(PetscLogStagePush(parent?p.child_stage:p.parent_stage));
    state.profile.start=MPI_Wtime();
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode destroy_generation(void* ptr) {
    auto& p=static_cast<CoarseGeneration*>(ptr)->profile;
    PetscFunctionBeginUser;
    // Object destruction can occur at different points on participating ranks.
    // Its rank-local marker and generation inventory are checked by audit_cost.
    if(p.enabled&&p.generation) (void)write_profile(p);
    PetscCall(PetscFree(ptr));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode generation(KSP ksp,CoarseGeneration** result) {
    PetscFunctionBeginUser;
    PetscObject object=reinterpret_cast<PetscObject>(ksp),existing=nullptr;
    PetscCall(PetscObjectQuery(object,generation_key,&existing));
    if(!existing) {
        PetscContainer container=nullptr;
        PetscCall(PetscContainerCreate(PetscObjectComm(object),&container));
        PetscCall(PetscNew(result));
        **result=CoarseGeneration{};
        PetscCall(PetscContainerSetPointer(container,*result));
        PetscCall(PetscContainerSetUserDestroy(container,destroy_generation));
        PetscCall(PetscObjectCompose(object,generation_key,reinterpret_cast<PetscObject>(container)));
        PetscCall(PetscContainerDestroy(&container));
    } else {
        void* ptr=nullptr;
        PetscCall(PetscContainerGetPointer(reinterpret_cast<PetscContainer>(existing),&ptr));
        *result=static_cast<CoarseGeneration*>(ptr);
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode record_coarse_call(KSP ksp,Vec,Vec,void* context) {
    PetscFunctionBeginUser;
    auto& state=*static_cast<CoarseGeneration*>(context);
    ++state.calls;
    CoarseProfile& profile=state.reporting_parent?state.reporting_parent->profile:state.profile;
    if(profile.enabled) {
        const double elapsed=MPI_Wtime()-state.profile.start;
        if(state.reporting_parent) { ++profile.child_calls; profile.child_time+=elapsed; }
        else { ++profile.returns; profile.parent_time+=elapsed; }
        PetscCall(PetscLogStagePop());
    }
    if(state.reporting_parent) ++state.reporting_parent->child_returns;
    if(state.wrapped) {
        PC pc=nullptr;
        KSP child=nullptr;
        KSPConvergedReason reason=KSP_CONVERGED_ITERATING;
        PetscCall(KSPGetPC(ksp,&pc));
        PetscCall(PCTelescopeGetKSP(pc,&child));
        PetscErrorCode error=child?KSPGetConvergedReason(child,&reason):PETSC_SUCCESS;
        const int local[]={error||(child&&reason<=0)||state.child_returns!=(child?1:0),child!=nullptr};
        int total[2]{};
        state.child_returns=0;
        MPI_Comm comm=PetscObjectComm(reinterpret_cast<PetscObject>(ksp));
        const double start=profile.enabled?MPI_Wtime():0.;
        PetscCallMPI(MPI_Allreduce(local,total,2,MPI_INT,MPI_SUM,comm));
        if(profile.enabled) profile.return_mpi+=MPI_Wtime()-start;
        PetscCheck(total[0]==0&&total[1]==1,comm,PETSC_ERR_NOT_CONVERGED,"Measured GAMG coarse child failed or returned an unexpected number of times");
        ++state.verified_pairs;
    } else if(!state.reporting_parent) ++state.retained_calls;
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode coarse_gmres(KSP ksp) {
    PetscFunctionBeginUser;
    PC pc=nullptr;
    PetscCall(KSPSetType(ksp,KSPGMRES));
    PetscCall(KSPSetNormType(ksp,KSP_NORM_UNPRECONDITIONED));
    PetscReal atol,dtol;
    PetscCall(KSPGetTolerances(ksp,nullptr,&atol,&dtol,nullptr));
    PetscCall(KSPSetTolerances(ksp,1e-10,atol,dtol,200));
    PetscCall(KSPGetPC(ksp,&pc));
    PetscCall(PCSetType(pc,PCJACOBI));
    PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode setup_child(KSP child,KSP parent,CoarseGeneration* parent_state,PetscReal atol,PetscReal dtol) {
    PetscFunctionBeginUser;
    PetscCall(coarse_gmres(child));
    if(parent_state->child_lu) {
        PC child_pc=nullptr;
        PetscCall(KSPGetPC(child,&child_pc));
        PetscCall(PCSetType(child_pc,PCLU));
        PetscCall(PCFactorSetMatSolverType(child_pc,MATSOLVERPETSC));
    }
    PetscCall(KSPSetTolerances(child,1e-10,atol,dtol,200));
    PetscCall(KSPSetErrorIfNotConverged(child,PETSC_FALSE));
    CoarseGeneration* state=nullptr;
    PetscCall(generation(child,&state));
    PetscObject holder=nullptr;
    PetscCall(PetscObjectQuery(reinterpret_cast<PetscObject>(parent),generation_key,&holder));
    PetscCall(PetscObjectCompose(reinterpret_cast<PetscObject>(child),"EONSimCoarseParentCounters",holder));
    state->reporting_parent=parent_state;
    if(parent_state->profile.enabled) PetscCall(KSPSetPreSolve(child,start_profile,state));
    PetscCall(KSPSetPostSolve(child,record_coarse_call,state));
    PetscFunctionReturn(PETSC_SUCCESS);
}
constexpr auto measured_leaf_key="EONSimMeasuredGAMGLeaf";
PetscErrorCode measure_coarse(KSP leaf,Vec,Vec,void*) {
    PetscFunctionBeginUser;
    PC gamg=nullptr;
    PetscCall(KSPGetPC(leaf,&gamg));
    PetscObject managed=nullptr;
    PetscCall(PetscObjectQuery(reinterpret_cast<PetscObject>(leaf),measured_leaf_key,&managed));
    if(managed!=reinterpret_cast<PetscObject>(gamg)) PetscFunctionReturn(PETSC_SUCCESS);
    PetscBool active=PETSC_FALSE;
    PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(gamg),PCGAMG,&active));
    if(!active) PetscFunctionReturn(PETSC_SUCCESS);
    PetscCall(KSPSetUp(leaf));
    KSP coarse=nullptr;
    PetscCall(PCMGGetCoarseSolve(gamg,&coarse));
    PetscCall(configure_measured_coarse(coarse));
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace
PetscErrorCode configure_measured_coarse(KSP coarse) {
    PetscFunctionBeginUser;
    MPI_Comm comm=PetscObjectComm(reinterpret_cast<PetscObject>(coarse));
    Mat matrix=nullptr,preconditioner=nullptr;
    PetscCall(KSPGetOperators(coarse,&matrix,&preconditioner));
    CoarseGeneration* state=nullptr;
    PetscCall(generation(coarse,&state));
    auto& profile=state->profile;
    if(!profile.initialized) {
        PetscCall(read_profile_switch(coarse,&profile.enabled));
        profile.initialized=true;
    }
    const double check_start=profile.enabled?MPI_Wtime():0.;
    PetscObjectId id,pid;
    PetscObjectState graph,values;
    PetscCall(PetscObjectGetId(reinterpret_cast<PetscObject>(matrix),&id));
    PetscCall(PetscObjectGetId(reinterpret_cast<PetscObject>(preconditioner),&pid));
    PetscCall(MatGetNonzeroState(matrix,&graph));
    PetscCall(MatGetState(matrix,&values));
    PetscBool child_lu=PETSC_FALSE;
    const auto child_error=PetscOptionsGetBool(nullptr,nullptr,"-pc_plan_coarse_child_lu",&child_lu,nullptr);
    PetscInt budget=8*1024*1024;
    const auto budget_error=PetscOptionsGetInt(nullptr,nullptr,"-pc_plan_coarse_budget_bytes",&budget,nullptr);
    PC pc=nullptr;
    PetscObjectId pc_id;
    PetscBool expected=PETSC_FALSE;
    PetscCall(KSPGetPC(coarse,&pc));
    PetscCall(PetscObjectGetId(reinterpret_cast<PetscObject>(pc),&pc_id));
    PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),state->wrapped?PCTELESCOPE:PCJACOBI,&expected));
    // A malformed local option must veto even an unchanged generation.
    // Fold the failure into the existing vote before any rank can return.
    const bool changed=child_lu!=state->child_lu||!expected||pc_id!=state->pc_id||pid!=state->pmat||
        budget!=state->budget||id!=state->matrix||graph!=state->graph||values!=state->values;
    const int vote=(child_error||budget_error)?2:int(changed);
    int any=0;
    const double collective_start=profile.enabled?MPI_Wtime():0.;
    PetscCallMPI(MPI_Allreduce(&vote,&any,1,MPI_INT,MPI_MAX,comm));
    PetscCheck(any!=2,comm,PETSC_ERR_ARG_INCOMP,
               "Invalid -pc_plan_coarse_child_lu or -pc_plan_coarse_budget_bytes on a parent rank");
    if(profile.enabled) {
        const double waited=MPI_Wtime()-collective_start;
        if(any) PetscCall(begin_profile(coarse,matrix,profile));
        ++profile.checks; profile.check_mpi+=waited; profile.local_check+=collective_start-check_start;
    }
    if(!any) PetscFunctionReturn(PETSC_SUCCESS);
    const PetscInt controls[2]={budget,static_cast<PetscInt>(child_lu)};
    PetscInt minima[2],maxima[2];
    PetscCallMPI(MPI_Allreduce(controls,minima,2,MPIU_INT,MPI_MIN,comm));
    PetscCallMPI(MPI_Allreduce(controls,maxima,2,MPIU_INT,MPI_MAX,comm));
    PetscCheck(minima[0]>=0 && minima[0]==maxima[0] && minima[1]==maxima[1],comm,PETSC_ERR_ARG_INCOMP,
               "Measured coarse budget and child factor selection must agree across ranks");
    state->child_lu=child_lu;
    PetscInt rows,cols;
    const PetscInt* ranges=nullptr;
    PetscCall(MatGetSize(matrix,&rows,&cols));
    PetscCall(MatGetOwnershipRanges(matrix,&ranges));
    int size=0,owners=0,owner=-1;
    PetscCallMPI(MPI_Comm_size(comm,&size));
    for(int rank=0;rank<size;++rank) if(ranges[rank+1]>ranges[rank]) {++owners;owner=rank;}
    MatInfo info{};
    PetscCall(MatGetInfo(matrix,MAT_GLOBAL_SUM,&info));
    // Two sparse matrices and 40 full vectors cover the stored entries and
    // restarted GMRES vectors in this small-matrix policy's workspace model.
    const double bytes=2.*(info.nz_allocated*(sizeof(PetscScalar)+sizeof(PetscInt))+
        (double(rows)+1)*sizeof(PetscInt))+40.*rows*sizeof(PetscScalar) +
        (child_lu ? double(rows)*double(rows)*(sizeof(PetscScalar)+sizeof(PetscInt)) : 0.);
    const char* reason=nullptr;
    if(size==1) reason="serial";
    else if(matrix!=preconditioner||rows!=cols) reason="distinct_or_nonsquare_operator";
    else if(owners!=1) reason="owner_count";
    else if(rows<=0||rows>256) reason="row_limit";
    else if(bytes>budget) reason="workspace_budget";
    state->wrapped=!reason;
    if(profile.enabled) profile.wrapped=state->wrapped;
    if(reason) {
        PetscCall(coarse_gmres(coarse));
    } else {
        PetscCall(KSPSetType(coarse,KSPPREONLY));
        PetscCall(KSPSetNormType(coarse,KSP_NORM_NONE));
        PetscCall(PCSetType(pc,PCTELESCOPE));
        PetscCall(PCTelescopeSetReductionFactor(pc,size));
        PetscCall(PCTelescopeSetIgnoreDM(pc,PETSC_TRUE));
        PetscCall(KSPSetUp(coarse));
        PetscCall(PCSetUp(pc));
        KSP child=nullptr;
        PetscCall(PCTelescopeGetKSP(pc,&child));
        PetscReal atol,dtol;
        PetscCall(KSPGetTolerances(coarse,nullptr,&atol,&dtol,nullptr));
        int local=child?setup_child(child,coarse,state,atol,dtol):PETSC_SUCCESS,global=0;
        int present=child!=nullptr,child_count=0;
        PetscCallMPI(MPI_Allreduce(&present,&child_count,1,MPI_INT,MPI_SUM,comm));
        PetscCheck(child_count==1,comm,PETSC_ERR_PLIB,"Measured coarse Telescope did not produce exactly one active child");
        PetscCallMPI(MPI_Allreduce(&local,&global,1,MPI_INT,MPI_MAX,comm));
        PetscCheck(!global,comm,PETSC_ERR_LIB,"Cannot configure measured GAMG coarse child (error %d)",global);
    }
    if(profile.enabled) PetscCall(KSPSetPreSolve(coarse,start_profile,state));
    PetscCall(KSPSetPostSolve(coarse,record_coarse_call,state));
    state->matrix=id;state->graph=graph;state->values=values;state->budget=budget;state->pc_id=pc_id;state->pmat=pid;
    const char* prefix=nullptr;
    PetscCall(KSPGetOptionsPrefix(coarse,&prefix));
    PetscCall(PetscPrintf(comm,"physics_coarse prefix=%s policy=measured_single_owner"
        " decision=%s reason=%s rows=%" PetscInt_FMT " nnz=%.0f parents=%d owners=%d owner=%d"
        " child_pc=%s workspace_estimate=%.0f budget=%" PetscInt_FMT "\n",prefix?prefix:"",
        reason?"retain":"reduce",reason?reason:"eligible",rows,info.nz_used,size,owners,owner,(!reason && child_lu)?"lu":"jacobi",bytes,budget));
    PetscFunctionReturn(PETSC_SUCCESS);
}
namespace {
// PETSc's options database is process-wide. A subsequent explicit SetValue
// (even to the same text) or ClearValue invalidates our provenance record.
std::set<std::string> coarse_defaults_inserted;
std::uint64_t coarse_options_generation=0;
PetscErrorCode coarse_option_changed(const char name[],const char[],PetscOptionSource,void*) {
    if(coarse_defaults_inserted.erase(name)) ++coarse_options_generation;
    return PETSC_SUCCESS;
}
} // namespace

void pc_detail::detach_coarse_monitor(KSP ksp) {
    // A public caller can configure the same KSP for a different recipe. Its
    // previous coarse hierarchy may still contain Telescope. Deactivate our
    // hook without overwriting a pre-solve callback installed by the caller.
    PetscObject object=reinterpret_cast<PetscObject>(ksp),managed=nullptr;
    EONSIM_PETSC(PetscObjectQuery(object,measured_leaf_key,&managed));
    if(managed) {
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(ksp,&pc));
        if(managed==reinterpret_cast<PetscObject>(pc)) {
            PetscBool gamg=PETSC_FALSE;
            EONSIM_PETSC(PetscObjectTypeCompare(managed,PCGAMG,&gamg));
            if(gamg) EONSIM_PETSC(PCSetType(pc,PCNONE));
        }
        EONSIM_PETSC(PetscObjectCompose(object,measured_leaf_key,nullptr));
    }
}

void pc_detail::configure_leaf_defaults(MPI_Comm comm,KSP ksp,bool structure_response) {
    PC pc; EONSIM_PETSC(KSPGetPC(ksp,&pc));
    Mat preconditioner=nullptr; EONSIM_PETSC(KSPGetOperators(ksp,nullptr,&preconditioner));
    EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
    if(structure_response) {
        // Apply the implicit Schur with the configured approximate full-fluid
        // response, preconditioned by the assembled structural diagonal block.
        // The outer flexible solve retains the complete root Jacobian and gate.
        EONSIM_PETSC(KSPSetType(ksp,KSPFGMRES));
        EONSIM_PETSC(KSPSetTolerances(ksp,1e-2,PETSC_DEFAULT,PETSC_DEFAULT,20));
    }
    const char* prefix=nullptr; EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&prefix));
    const std::string base="-"+std::string(prefix?prefix:"");
    // PETSc reads these options while GAMG builds the hierarchy, before the
    // coarse KSP is available. Remember only defaults inserted by this code.
    static bool monitoring_defaults=false;
    if(!monitoring_defaults) {
        EONSIM_PETSC(PetscOptionsMonitorSet(coarse_option_changed,nullptr,nullptr));
        monitoring_defaults=true;
    }
    PetscBool measured=PETSC_FALSE;
    PetscInt budget=8*1024*1024;
    const auto measured_error=PetscOptionsGetBool(nullptr,nullptr,"-pc_plan_measured_coarse",&measured,nullptr);
    const auto budget_error=PetscOptionsGetInt(nullptr,nullptr,"-pc_plan_coarse_budget_bytes",&budget,nullptr);
    // Explicit LU and ASM leaves have no MG hierarchy. Do not inject unused coarse
    // defaults or attach a GAMG observer. Vote in the existing reduction.
    char requested[64]{};
    PetscBool specified=PETSC_FALSE;
    PetscOptions options=nullptr;
    EONSIM_PETSC(PetscObjectGetOptions(reinterpret_cast<PetscObject>(ksp),&options));
    const auto type_error=PetscOptionsGetString(options,prefix,"-pc_type",requested,sizeof(requested),&specified);
    const bool direct=specified&&std::string(requested)==PCLU;
    const bool schwarz=specified&&std::string(requested)==PCASM;
    const bool hypre=specified&&std::string(requested)==PCHYPRE;
    const int local_flags=(measured?2:1)|(measured_error?4:0)|(budget_error?8:0)|
                          (direct?16:(schwarz?128:(hypre?256:32)))|(type_error?64:0);
    int flags=0;
    if(MPI_Allreduce(&local_flags,&flags,1,MPI_INT,MPI_BOR,comm)!=MPI_SUCCESS)
        throw std::runtime_error("PC measured coarse policy communication failed");
    if(flags&4) throw std::runtime_error("PC plan: invalid -pc_plan_measured_coarse");
    if(flags&8) throw std::runtime_error("PC plan: invalid -pc_plan_coarse_budget_bytes");
    if((flags&3)==3) throw std::runtime_error("PC plan: measured coarse policy must be identical on all ranks");
    const int kinds=flags&(16|32|128|256);
    if((flags&64)||(kinds&(kinds-1)))
        throw std::runtime_error("PC plan: inconsistent LU/ASM selection at "+base);
    // FieldSplit can already have parsed an explicit hypre smoother. Never
    // switch such a PC to GAMG and back: hypre 2.32 can dereference an
    // unallocated Schwarz array on destruction before the first setup.
    if(!hypre) EONSIM_PETSC(PCSetType(pc,diagonal_preconditioner(comm,preconditioner)?PCJACOBI:PCGAMG));
    // GAMG sets useAmat=true; all local factors must see assembled P.
    EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
    if(direct||schwarz||hypre) {
        EONSIM_PETSC(KSPSetFromOptions(ksp));
        return;
    }
    bool explicit_coarse=false;
    if(measured) {
        PetscInt minimum=0,maximum=0;
        MPI_Allreduce(&budget,&minimum,1,MPIU_INT,MPI_MIN,comm);
        MPI_Allreduce(&budget,&maximum,1,MPIU_INT,MPI_MAX,comm);
        common_check(comm,budget>=0&&minimum==maximum,"coarse workspace budget must be identical and nonnegative");
        char* all=nullptr;
        EONSIM_PETSC(PetscOptionsGetAll(nullptr,&all));
        std::istringstream tokens(all?all:"");
        EONSIM_PETSC(PetscFree(all));
        std::string token;
        while(tokens>>token) if(token.find(base+"mg_coarse_")==0) {
            if(!coarse_defaults_inserted.count(token.substr(1))) explicit_coarse=true;
        }
        int local=explicit_coarse,all_explicit=0;
        MPI_Allreduce(&local,&all_explicit,1,MPI_INT,MPI_MAX,comm);
        common_check(comm,local==all_explicit,"coarse overrides differ across ranks");
    }
    for(const auto& option:std::vector<std::pair<std::string,std::string>>{
        {"mg_coarse_ksp_type","gmres"},{"mg_coarse_pc_type","jacobi"},
        {"mg_coarse_ksp_rtol","1e-10"},{"mg_coarse_ksp_max_it","200"},
        {"mg_coarse_ksp_norm_type","unpreconditioned"}}) {
        const auto name=base+option.first;
        PetscBool found=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,name.c_str(),&found));
        if(!found) {
            EONSIM_PETSC(PetscOptionsSetValue(nullptr,name.c_str(),option.second.c_str()));
            coarse_defaults_inserted.insert(name.substr(1));
        }
    }
    EONSIM_PETSC(KSPSetFromOptions(ksp));
    if(measured&&!explicit_coarse) {
        EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(ksp),measured_leaf_key,reinterpret_cast<PetscObject>(pc)));
        EONSIM_PETSC(KSPSetPreSolve(ksp,measure_coarse,nullptr));
    }
    if(measured&&explicit_coarse)
        EONSIM_PETSC(PetscPrintf(comm,"physics_coarse prefix=%s decision=retain reason=explicit_coarse_options\n",base.c_str()));
}
PetscErrorCode measured_coarse_calls(KSP ksp,PetscInt* calls,PetscInt* pairs,PetscInt* retained) {
    PetscFunctionBeginUser;
    PetscObject object=nullptr;
    PetscCall(PetscObjectQuery(reinterpret_cast<PetscObject>(ksp),generation_key,&object));
    *calls=-1;
    if(pairs) *pairs=-1;
    if(retained) *retained=-1;
    if(object) {
        void* ptr=nullptr;
        PetscCall(PetscContainerGetPointer(reinterpret_cast<PetscContainer>(object),&ptr));
        *calls=static_cast<CoarseGeneration*>(ptr)->calls;
        if(pairs) *pairs=static_cast<CoarseGeneration*>(ptr)->verified_pairs;
        if(retained) *retained=static_cast<CoarseGeneration*>(ptr)->retained_calls;
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
std::uint64_t pc_plan_coarse_options_generation() { return coarse_options_generation; }
} // namespace eonsim
