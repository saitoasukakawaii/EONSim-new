#pragma once
// Internal contract between topology, option checks, solver construction and
// numerical refresh. Public users need only eonsim/pc_plan.hpp.
#include "eonsim/pc_plan.hpp"
#include "eonsim/interface_patch_pc.hpp"
#include "eonsim/pressure_schur_pc.hpp"
#include <map>
#include <stdexcept>

namespace eonsim::pc_detail {
inline constexpr char trace_fields_key[]="EONSimTraceFields";
// PETSc hands out a caller-owned array of borrowed handles. Resolve the
// actual field prefixes, including nested RCR prefixes, before retaining any
// handle. Do not reorder PETSc's own splits or infer roles from block sizes.
template<std::size_t N>
inline PetscErrorCode order_fields(MPI_Comm comm,KSP* values,PetscInt count,
                                   const char* const (&suffix)[N]) {
    PetscFunctionBeginUser;
    PetscCheck(count==PetscInt(N),comm,PETSC_ERR_ARG_SIZ,"Incompatible FieldSplit arity");
    KSP resolved[N]{};
    for(PetscInt i=0;i<count;++i) {
        const char* raw=nullptr;
        PetscCall(KSPGetOptionsPrefix(values[i],&raw));
        const std::string_view prefix=raw?raw:"";
        for(std::size_t j=0;j<N;++j) {
            const std::string_view tail=suffix[j];
            if(prefix.size()>=tail.size()&&prefix.substr(prefix.size()-tail.size())==tail) {
                PetscCheck(!resolved[j],comm,PETSC_ERR_ARG_INCOMP,"Ambiguous FieldSplit role %s",suffix[j]);
                resolved[j]=values[i];
            }
        }
    }
    for(std::size_t j=0;j<N;++j) {
        PetscCheck(resolved[j],comm,PETSC_ERR_ARG_INCOMP,"Missing FieldSplit role %s",suffix[j]);
        values[j]=resolved[j];
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline constexpr const char* physics_roles[]={"fieldsplit_fluid_","fieldsplit_solid_","fieldsplit_mesh_"};
inline constexpr const char* fluid_roles[]={"fieldsplit_velocity_","fieldsplit_pressure_"};
void bind_pressure_projection(MPI_Comm comm,KSP sub,PcSchurUpdates& updates);
inline void common_check(MPI_Comm comm,bool good,const std::string& message) {
    int bad=!good,any=0;
    if(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("PC plan validation communication failed");
    if(any) throw std::runtime_error("PC plan: "+message);
}

// Use the existing patch-size reduction. One local opt-out keeps the
// workspace transient on every rank, including ranks owning no solid rows.
inline PetscErrorCode ras_setup_vote(MPI_Comm comm,PetscInt& largest,bool& retain) {
    PetscFunctionBeginUser;
    PetscInt vote[2]={largest,retain?0:1};
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,vote,2,MPIU_INT,MPI_MAX,comm));
    largest=vote[0];
    retain=vote[1]==0;
    PetscFunctionReturn(PETSC_SUCCESS);
}

struct BalancedOptions {
    static constexpr int cap=24;
    PetscInt limit=12,degree=2;
    PetscBool packed=PETSC_TRUE,compact=PETSC_FALSE;
    bool hypre=true,hpddm=false,asm_lu=false,asm_cholesky=false;
};
BalancedOptions balanced_options(MPI_Comm comm,const std::string& prefix);

struct PlanOptions {
    int solid_modes=0;
    bool fsi_near_nullspace=false;
    int choice=0,velocity_solver=1,pressure_approx=1;
    bool nodal_trace=false;
    bool ports=false,patch=false,local_velocity=false,nodal_upper=false,nodal_correction=false,nodal_structure=false,rigid_modes=false;
    PetscInt aggregate_nodes=0;
    InterfacePatchOptions interface;
};
PlanOptions read_plan_options(MPI_Comm comm,const std::string& recipe);
bool requires_flexible_outer(const PcBlock& node);
bool report_requested(MPI_Comm comm);
bool solid_audit_requested(MPI_Comm comm);
bool compact_trace_requested(MPI_Comm comm);
InterfacePatchOptions patch_options(const PcBlock& node);
void check_nodal_parent_scale(MPI_Comm comm,const std::string& prefix,PetscBool scaled);

void measure_outer_orthogonalization(KSP solver);
void detach_coarse_monitor(KSP ksp);
void configure_leaf_defaults(MPI_Comm comm,KSP ksp,bool structure_response);

// The cache is local to one recursive construction. Node addresses are only
// lookup keys here. Captures in PcSchurUpdates own the numerical state later.
using SplitLeafSetup=std::function<void(KSP,const PcBlock&)>;
void bind_split_sweep(MPI_Comm,KSP,Mat,Mat,const PcBlock&,PcSchurUpdates&,const SplitLeafSetup&);
struct NodalSchur;
struct TraceResponse;
struct SchurCache {
    std::shared_ptr<TraceResponse> response;
    std::map<const PcBlock*,std::shared_ptr<NodalSchur>> nodal;
    std::map<const PcBlock*,PressureSchurHandle> pressure;
    void set_preconditioner(MPI_Comm comm,PC pc,const PcBlock& node,Mat root_matrix,PcSchurUpdates* updates);
    Mat nodal_inverse(const PcBlock& node) const;
    Mat nodal_backsolve(const PcBlock& node) const;
    Mat trace_load(const PcBlock& node) const;
    Mat trace_pressure(const PcBlock& node) const;
};
} // namespace eonsim::pc_detail
