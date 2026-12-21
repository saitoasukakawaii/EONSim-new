#pragma once
#include "pc_internal.hpp"
#include <string>

namespace eonsim::pc_detail::frozen_space {
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_HAVE_HPDDM) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
// Build a short, independent flexible GCRO-DR solver for each matrix epoch.
// A proxy borrows the already set-up child PC without changing its options,
// operators, lifetime, or the prefix of its own nested solves.
struct GcroSeed {
    PetscOwner<PetscOptions,PetscOptionsDestroy> options;
    PetscOwner<KSP,KSPDestroy> ksp;
    PetscInt solves=0;

    static PetscErrorCode action(PC proxy,Vec b,Vec x) {
        PetscFunctionBeginUser;
        PC base=nullptr;
        PetscCall(PCShellGetContext(proxy,&base));
        PetscCall(action_for_base(base,proxy,b,x));
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    static PetscErrorCode action_for_base(PC base,PC proxy,Vec b,Vec x) {
        PetscFunctionBeginUser;
        PCFailedReason reason=PC_NOERROR;
        PetscCall(PCApply(base,b,x));
        PetscCall(PCGetFailedReason(base,&reason));
        PetscCall(PCSetFailedReason(proxy,reason));
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    PetscErrorCode reset(PC base,Mat a,PetscInt m,PetscInt k) {
        PetscFunctionBeginUser;
        const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(base));
        PetscCall(KSPDestroy(ksp.put()));
        solves=0;
        if(!options.get()) {
            PetscCall(PetscOptionsCreate(options.put()));
            const auto db=options.get();
            PetscCall(PetscOptionsSetValue(db,"-ksp_hpddm_type","gcrodr"));
            PetscCall(PetscOptionsSetValue(db,"-ksp_hpddm_variant","flexible"));
            PetscCall(PetscOptionsSetValue(db,"-ksp_hpddm_recycle_target","SM"));
            PetscCall(PetscOptionsSetValue(db,"-ksp_gmres_restart",std::to_string(m).c_str()));
            PetscCall(PetscOptionsSetValue(db,"-ksp_hpddm_recycle",std::to_string(k).c_str()));
            PetscCall(PetscOptionsSetValue(db,"-ksp_max_it",std::to_string(m).c_str()));
            // Stop on an invariant subspace. Forcing Arnoldi past exact
            // convergence can feed a singular pencil to HPDDM's small solve.
            PetscCall(PetscOptionsSetValue(db,"-ksp_rtol","1e-12"));
            PetscCall(PetscOptionsSetValue(db,"-ksp_converged_maxits","true"));
        }
        PetscCall(KSPCreate(comm,ksp.put()));
        auto solver=ksp.get();
        PetscCall(PetscObjectSetOptions(reinterpret_cast<PetscObject>(solver),options.get()));
        PetscCall(KSPSetType(solver,KSPHPDDM));
        PetscCall(KSPSetOperators(solver,a,a));
        PC proxy=nullptr;
        PetscCall(KSPGetPC(solver,&proxy));
        PetscCall(PetscObjectSetOptions(reinterpret_cast<PetscObject>(proxy),options.get()));
        PetscCall(PCSetType(proxy,PCSHELL));
        PetscCall(PCShellSetContext(proxy,base));
        PetscCall(PCShellSetApply(proxy,action));
        PetscCall(KSPSetFromOptions(solver));
        const char* prefix=nullptr;
        PetscCall(PCGetOptionsPrefix(base,&prefix));
        PetscCall(KSPSetOptionsPrefix(solver,prefix));
        PetscCall(KSPAppendOptionsPrefix(solver,"seed_"));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};
#endif
} // namespace eonsim::pc_detail::frozen_space
