#pragma once
#include "pc_internal.hpp"
#include <memory>

// Left elimination for the same interface block used by NodalSchur.
// The fieldsplit PC retains its original prefixes and all three physical solves.
namespace eonsim::pc_detail::trace_load {
struct State {
    PetscOwner<PC,PCDestroy> fields;
    PetscOwner<Mat,MatDestroy> coupling;
    PetscOwner<Vec,VecDestroy> wall,pressure;
    std::vector<PetscInt> wall_offsets;
};

inline PetscErrorCode destroy(PC pc) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    delete state;
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode setup(PC pc) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    Mat p=nullptr;
    PetscCall(PCGetOperators(pc,nullptr,&p));
    // The outer Amat can be matrix-free. Both the split and trace are built on P.
    PetscCall(PCSetOperators(s->fields.get(),p,p));
    PetscBool reuse=PETSC_FALSE;
    PetscCall(PCGetReusePreconditioner(pc,&reuse));
    PetscCall(PCSetReusePreconditioner(s->fields.get(),reuse));
    PetscCall(PCSetUp(s->fields.get()));
    PetscFunctionReturn(PETSC_SUCCESS);
}
// MULTIPLICATIVE scatters the first split into its own RHS on every apply.
// Modify that private vector before LOWER uses it. The pressure KSP's own
// pre-solve callback (e.g. coarse monitoring) is left intact.
inline PetscErrorCode reduce_fluid_load(KSP fluid,Vec rhs,Vec,void* raw) {
    PetscFunctionBeginUser;
    PC pc=nullptr;
    IS pressure=nullptr;
    PetscCall(KSPGetPC(fluid,&pc));
    PetscCall(PCFieldSplitGetISByIndex(pc,1,&pressure));
    PetscCall(VecISAXPY(rhs,pressure,-1.,static_cast<Vec>(raw)));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode apply(PC pc,Vec rhs,Vec x) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    // Read only the local trace. No copy or mutation of the monolithic RHS.
    const PetscScalar* src=nullptr;
    PetscScalar* dst=nullptr;
    PetscCall(VecGetArrayRead(rhs,&src));
    PetscCall(VecGetArrayWrite(s->wall.get(),&dst));
    for(std::size_t i=0;i<s->wall_offsets.size();++i) dst[i]=src[s->wall_offsets[i]];
    PetscCall(VecRestoreArrayWrite(s->wall.get(),&dst));
    PetscCall(VecRestoreArrayRead(rhs,&src));
    PetscCall(MatMult(s->coupling.get(),s->wall.get(),s->pressure.get()));
    // PETSc skips the outer setup callback when reusing P. The nested
    // FieldSplit sees the updated monolithic matrix state on every PCApply,
    // so forward the policy here too or it rebuilds against stale trace data.
    PetscBool reuse=PETSC_FALSE;
    PetscCall(PCGetReusePreconditioner(pc,&reuse));
    PetscCall(PCSetReusePreconditioner(s->fields.get(),reuse));
    PetscCall(PCApply(s->fields.get(),rhs,x));
    PCFailedReason failure=PC_NOERROR;
    PetscCall(PCGetFailedReason(s->fields.get(),&failure));
    PetscCall(PCSetFailedReason(pc,failure));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode view(PC pc,PetscViewer viewer) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    PetscCall(PCView(state->fields.get(),viewer));
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline void bind(MPI_Comm comm,KSP solver,Mat matrix,const PcBlock& root,Mat load) {
    const auto& fluid=root.children.at(0);
    PC split=nullptr;
    EONSIM_PETSC(KSPGetPC(solver,&split));
    auto state=std::make_unique<State>();
    PetscInt rows=0,columns=0,begin=0,end=0;
    EONSIM_PETSC(MatGetLocalSize(load,&rows,&columns));
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    bool valid=columns==static_cast<PetscInt>(fluid.trace_rows.size())&&
        rows==static_cast<PetscInt>(fluid.children.at(1).root_rows.size());
    for(auto i:fluid.trace_rows) {
        valid=valid&&i>=begin&&i<end;
        state->wall_offsets.push_back(i-begin);
    }
    common_check(comm,valid,"inconsistent nodal trace load ownership");
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(split)));
    *state->fields.put()=split;
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(load)));
    *state->coupling.put()=load;
    EONSIM_PETSC(MatCreateVecs(load,state->wall.put(),state->pressure.put()));
    struct Children { KSP* values=nullptr; ~Children(){ PetscFree(values); } } children;
    PetscInt count=0;
    EONSIM_PETSC(PCFieldSplitGetSubKSP(split,&count,&children.values));
    common_check(comm,count==3&&fluid.nodal_correction,"trace reduction requires a leading LOWER fluid split");
    // Also retain the work Vec on the child in case it outlives this shell.
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(children.values[0]),
        "EONSimTracePressureLoad",reinterpret_cast<PetscObject>(state->pressure.get())));
    EONSIM_PETSC(KSPSetPreSolve(children.values[0],reduce_fluid_load,state->pressure.get()));
    PetscOwner<PC,PCDestroy> shell;
    EONSIM_PETSC(PCCreate(comm,shell.put()));
    EONSIM_PETSC(PCSetType(shell.get(),PCSHELL));
    EONSIM_PETSC(PCSetOperators(shell.get(),matrix,matrix));
    // Keep the live physical split visible to read-only solver diagnostics.
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(shell.get()),trace_fields_key,
        reinterpret_cast<PetscObject>(split)));
    EONSIM_PETSC(PCShellSetContext(shell.get(),state.get()));
    EONSIM_PETSC(PCShellSetDestroy(shell.get(),destroy));
    state.release();
    EONSIM_PETSC(PCShellSetName(shell.get(),"Nodal interface pressure load"));
    EONSIM_PETSC(PCShellSetSetUp(shell.get(),setup));
    EONSIM_PETSC(PCShellSetApply(shell.get(),apply));
    EONSIM_PETSC(PCShellSetView(shell.get(),view));
    EONSIM_PETSC(KSPSetPC(solver,shell.get()));
}
} // namespace eonsim::pc_detail::trace_load
