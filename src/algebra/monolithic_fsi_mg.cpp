#include "eonsim/monolithic_fsi_mg.hpp"
#include "multigrid/hierarchy.hpp"
#include <cstring>
#include <memory>

namespace eonsim {
namespace {
using fsi_mg_detail::Hierarchy;
using fsi_mg_detail::check;
using fsi_mg_detail::options;
constexpr const char* shell_name="EONSim all-field monolithic FSI multigrid";
using Handle=std::shared_ptr<Hierarchy>;
PetscErrorCode apply_hierarchy(PC pc,Vec input,Vec output) {
    PetscFunctionBeginUser;
    Handle* state=nullptr; PetscCall(PCShellGetContext(pc,&state));
    PetscCall((*state)->apply(pc,input,output)); PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode destroy_hierarchy(PC pc) {
    PetscFunctionBeginUser;
    Handle* state=nullptr; PetscCall(PCShellGetContext(pc,&state));
    if(state) (*state)->owner=nullptr;
    delete state; PetscFunctionReturn(PETSC_SUCCESS);
}
PetscErrorCode view_hierarchy(PC pc,PetscViewer viewer) {
    PetscFunctionBeginUser;
    Handle* state=nullptr; PetscCall(PCShellGetContext(pc,&state));
    PetscBool ascii=PETSC_FALSE;
    PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(viewer),PETSCVIEWERASCII,&ascii));
    if(ascii) {
        const auto& stats=(*state)->stats;
        PetscCall(PetscViewerASCIIPrintf(viewer,
            "All-field monolithic FSI V-cycle: levels=%" PetscInt_FMT ", coarse MPI ranks=%" PetscInt_FMT
            ", FP32 sparse arithmetic=%d, local FP32 coefficient bytes=%zu, refreshes=%" PetscInt_FMT
            ", hierarchy rebuilds=%" PetscInt_FMT ", applications=%" PetscInt_FMT
            ", level matvecs=%" PetscInt_FMT ", zero-start skips=%" PetscInt_FMT "\n",stats.levels,stats.coarse_processes,
            stats.single_precision?1:0,stats.fp32_value_bytes,stats.refreshes,stats.hierarchy_rebuilds,stats.applications,
            stats.level_matvecs,stats.zero_start_skips));
        PetscCall(PetscViewerASCIIPushTab(viewer)); PetscCall(KSPView((*state)->coarse.get(),viewer));
        PetscCall(PetscViewerASCIIPopTab(viewer));
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
Handle* hierarchy_handle(PC pc) {
    PCType type=nullptr; EONSIM_PETSC(PCGetType(pc,&type));
    if(!type||std::strcmp(type,PCSHELL)!=0) return nullptr;
    const char* name=nullptr; EONSIM_PETSC(PCShellGetName(pc,&name));
    if(!name||std::strcmp(name,shell_name)!=0) return nullptr;
    Handle* result=nullptr; EONSIM_PETSC(PCShellGetContext(pc,&result)); return result;
}
} // namespace

void validate_monolithic_fsi_mg_options(MPI_Comm comm,const std::string& prefix) {
    const auto selected=options(comm,prefix);
    validate_interface_patch_options(comm,prefix,selected.smoother.patches);
    char type[64]{}; PetscBool set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,("-"+prefix+"pc_type").c_str(),type,sizeof(type),&set));
    check(comm,!set||std::strcmp(type,PCSHELL)==0,"monolithic hierarchy requires its shell preconditioner");
}
void configure_monolithic_fsi_mg(MPI_Comm comm,KSP solver,Mat assembled,
    const std::vector<DofKey>& owned_semantics,
    const std::vector<std::array<double,3>>& owned_coordinates,
    const std::vector<unsigned char>& owned_interface,PcSchurUpdates* updates) {
    check(comm,updates!=nullptr,"numeric Galerkin refresh requires a persistent update registry");
    const char* prefix_ptr=nullptr; EONSIM_PETSC(KSPGetOptionsPrefix(solver,&prefix_ptr));
    const std::string prefix=prefix_ptr?prefix_ptr:"";
    validate_monolithic_fsi_mg_options(comm,prefix);
    auto state=std::make_shared<Hierarchy>(comm,assembled,owned_semantics,owned_coordinates,owned_interface,options(comm,prefix),prefix);
    PC pc=nullptr; EONSIM_PETSC(KSPGetPC(solver,&pc));
    EONSIM_PETSC(PCSetType(pc,PCSHELL)); EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
    auto handle=std::make_unique<Handle>(state);
    EONSIM_PETSC(PCShellSetContext(pc,handle.get())); EONSIM_PETSC(PCShellSetDestroy(pc,destroy_hierarchy));
    handle.release(); state->owner=pc;
    EONSIM_PETSC(PCShellSetName(pc,shell_name)); EONSIM_PETSC(PCShellSetApply(pc,apply_hierarchy));
    EONSIM_PETSC(PCShellSetView(pc,view_hierarchy));
    updates->refreshers.push_back([state](Mat matrix){state->refresh(matrix);});
}
bool set_monolithic_fsi_mg_fine_operator(PC pc,Mat exact_operator) {
    auto* state=hierarchy_handle(pc);
    if(!state||!(*state)->configuration.matrix_free_fine) return false;
    (*state)->bind_exact(exact_operator);return true;
}
bool query_monolithic_fsi_mg_stats(PC pc,MonolithicFsiMgStats& stats) {
    auto* state=hierarchy_handle(pc); if(!state) return false;
    stats=(*state)->stats; stats.smoothers.clear();
    for(std::size_t i=0;i+1<(*state)->levels.size();++i)
        stats.smoothers.push_back(query_fsi_level_smoother_stats((*state)->levels[i].smoother));
    return true;
}
KSP monolithic_fsi_mg_coarse_solver(PC pc) {
    auto* state=hierarchy_handle(pc); return state?(*state)->coarse.get():nullptr;
}
} // namespace eonsim
