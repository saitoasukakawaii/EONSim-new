#pragma once
#include "eonsim/linear_system.hpp"
#include <set>
#include <string>

namespace eonsim::pc_detail {
// Call after KSPSetFromOptions has resolved any -pc_type override, but before
// GAMG creates its coarse KSP during setup. Other PCs must leave no MG keys.
inline bool set_gamg_coarse_defaults(PC pc,std::set<std::string>* inserted=nullptr) {
    const auto object=reinterpret_cast<PetscObject>(pc);
    PetscBool gamg=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(object,PCGAMG,&gamg));
    if(!gamg) return false;

    PetscOptions options=nullptr;
    const char* prefix=nullptr;
    EONSIM_PETSC(PetscObjectGetOptions(object,&options));
    EONSIM_PETSC(PCGetOptionsPrefix(pc,&prefix));
    const std::string base="-"+std::string(prefix?prefix:"")+"mg_coarse_";
    const auto set_default=[&](const char* suffix,const char* value) {
        const auto key=base+suffix;
        PetscBool found=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsHasName(options,nullptr,key.c_str(),&found));
        if(found) return;
        EONSIM_PETSC(PetscOptionsSetValue(options,key.c_str(),value));
        if(inserted) inserted->insert(key.substr(1));
    };
    // Use an iterative coarse solve with an actual residual convergence test.
    set_default("ksp_type","gmres");
    set_default("pc_type","jacobi");
    set_default("ksp_rtol","1e-10");
    set_default("ksp_max_it","200");
    set_default("ksp_norm_type","unpreconditioned");
    return true;
}
} // namespace eonsim::pc_detail
