#pragma once
#include "eonsim/linear_system.hpp"

namespace eonsim::fsi_detail {
// PETSc aggregates rank-local event counts and times along with PCSetUp and
// PCApply. An inactive event avoids both clock reads and PETSc calls.
struct FsiAssemblyEvents {
    PetscLogEvent fluid_residual=-1, fluid_ale_tangent=-1;
    PetscLogEvent solid_residual=-1, solid_tangent=-1, insert=-1, force_replay=-1, mass_observe=-1, batch=-1;

    void register_for_log_view() {
        PetscBool enabled=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-log_view",&enabled));
        if(!enabled) return;
        EONSIM_PETSC(PetscLogEventRegister("FSIFluidRes",0,&fluid_residual));
        EONSIM_PETSC(PetscLogEventRegister("FSIFluidAleJac",0,&fluid_ale_tangent));
        EONSIM_PETSC(PetscLogEventRegister("FSISolidRes",0,&solid_residual));
        EONSIM_PETSC(PetscLogEventRegister("FSISolidJac",0,&solid_tangent));
        EONSIM_PETSC(PetscLogEventRegister("FSIInsert",0,&insert));
        EONSIM_PETSC(PetscLogEventRegister("FSIElementBatch",0,&batch));
        EONSIM_PETSC(PetscLogEventRegister("FSIForceReplay",0,&force_replay));
        EONSIM_PETSC(PetscLogEventRegister("FSIMassObserve",0,&mass_observe));
    }
};

template<class Work> void measured(PetscLogEvent event,const Work& work) {
    if(event<0) { work(); return; }
    EONSIM_PETSC(PetscLogEventBegin(event,nullptr,nullptr,nullptr,nullptr));
    try { work(); }
    catch(...) {
        // A rejected geometric trial can resume in the same SNES solve.
        (void)PetscLogEventEnd(event,nullptr,nullptr,nullptr,nullptr);
        throw;
    }
    EONSIM_PETSC(PetscLogEventEnd(event,nullptr,nullptr,nullptr,nullptr));
}


} // namespace eonsim::fsi_detail
