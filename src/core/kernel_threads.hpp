#pragma once
#include <petscsys.h>

namespace eonsim {
// Resolve once at workspace / KSP setup. A legacy flag is an explicit request.
// Portable profiles may move to a build without OpenMP or a smaller team.
inline PetscErrorCode kernel_threads(const char* key,const char* legacy,PetscInt* value,
                                     PetscInt limit=256,bool optional=false) {
    PetscFunctionBeginUser;
    PetscBool current=PETSC_FALSE,old=PETSC_FALSE;
    PetscInt requested=*value,other=*value;
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,key,&requested,&current));
    PetscCall(PetscOptionsGetInt(nullptr,nullptr,legacy,&other,&old));
    PetscCheck(!old||!current||requested==other,PETSC_COMM_SELF,PETSC_ERR_ARG_INCOMP,
               "Conflicting %s and %s",key,legacy);
    if(old) requested=other;
    PetscCheck(requested>=(optional?0:1)&&requested<=256,PETSC_COMM_SELF,PETSC_ERR_ARG_OUTOFRANGE,
               "%s thread count outside supported range",key);
    const char* reason=requested>limit?"kernel/team limit":nullptr;
    if(requested>1) {
#ifdef _OPENMP
        int provided=MPI_THREAD_SINGLE;
        PetscCallMPI(MPI_Query_thread(&provided));
        if(provided<MPI_THREAD_FUNNELED) reason="MPI_THREAD_FUNNELED unavailable";
#else
        reason="OpenMP unavailable";
#endif
    }
    if(current&&reason) {
        PetscCall(PetscPrintf(PETSC_COMM_WORLD,"optimization_fallback kernel=%s requested=%d effective=1 reason=%s\n",
                              key,int(requested),reason));
        requested=1;
    }
    PetscCheck(requested<=limit,PETSC_COMM_SELF,PETSC_ERR_ARG_OUTOFRANGE,"%s exceeds kernel limit",legacy);
    *value=requested;
    PetscFunctionReturn(PETSC_SUCCESS);
}
}
