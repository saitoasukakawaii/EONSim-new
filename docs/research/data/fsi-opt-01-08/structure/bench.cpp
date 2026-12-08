// Reuse the same manufactured matrix, DoF semantics, and component constraints
// as the regular Release test. Only the surrounding refresh experiment differs.
#define main original_verification_main
#include "verify_monolithic_fsi_mg.cpp"
#undef main

namespace {
PetscInt basis_builds=0;

void exercise(MPI_Comm comm) {
    PetscBool scaled=PETSC_FALSE,reuse=PETSC_FALSE;
    PetscInt expected=-1;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-with_scaling",&scaled,nullptr));
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-with_reuse",&reuse,nullptr));
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-expected_builds",&expected,nullptr));
    const std::string prefix="structural_count_",options="-"+prefix+"monolithic_mg_";
    const auto set=[&](const char* name,const char* value) {
        EONSIM_PETSC(PetscOptionsSetValue(nullptr,(options+name).c_str(),value));
    };
    set("max_levels","2"); set("coarse_limit","8"); set("aggregate_nodes","4");
    set("solid_block_return","true"); set("solid_iterative","true"); set("solid_near_nullspace","true");
    set("field_scaling",scaled?"true":"false"); set("reuse_hierarchy",reuse?"true":"false");
    set("hierarchy_max_age","64"); set("hierarchy_drift","1");

    Problem problem(comm,true,true);
    PetscOwner<KSP,KSPDestroy> solver;
    PcSchurUpdates updates;
    EONSIM_PETSC(KSPCreate(comm,solver.put()));
    EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(),prefix.c_str()));
    EONSIM_PETSC(KSPSetOperators(solver.get(),problem.matrix.get(),problem.matrix.get()));
    configure_monolithic_fsi_mg(comm,solver.get(),problem.matrix.get(),problem.semantics,problem.coordinates,problem.trace,&updates);
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(solver.get(),&pc));

    PetscOwner<Vec,VecDestroy> x,rhs,residual;
    EONSIM_PETSC(MatCreateVecs(problem.matrix.get(),x.put(),rhs.put()));
    EONSIM_PETSC(VecDuplicate(rhs.get(),residual.put()));
    EONSIM_PETSC(VecSet(rhs.get(),1.));
    MonolithicFsiMgStats stats;
    double worst=0.;
    for(int phase=0;phase<=8;++phase) {
        if(phase) {
            problem.fill(phase);
            updates.refresh(problem.matrix.get());
        }
        check(comm,query_monolithic_fsi_mg_stats(pc,stats)&&stats.solid_near_null_modes==3,
              "Expected two translations and a rotation after each refresh");
        EONSIM_PETSC(PCApply(pc,rhs.get(),x.get()));
        EONSIM_PETSC(MatMult(problem.matrix.get(),x.get(),residual.get()));
        EONSIM_PETSC(VecAXPY(residual.get(),-1.,rhs.get()));
        const PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArrayRead(residual.get(),&values));
        bool valid=true;
        for(PetscInt row=problem.begin;row<problem.end;++row) {
            if(row!=0&&problem.semantics[row-problem.begin].domain!=DofDomain::solid) continue;
            const auto absolute=std::abs(values[row-problem.begin]);
            valid=valid&&absolute<1e-10;
            worst=std::max(worst,absolute);
        }
        EONSIM_PETSC(VecRestoreArrayRead(residual.get(),&values));
        check(comm,valid,"Structural/constraint residual exceeded the verification threshold");
    }
    double maximum=0.;
    EONSIM_PETSC(MPI_Allreduce(&worst,&maximum,1,MPI_DOUBLE,MPI_MAX,comm));
    check(comm,basis_builds==expected,"Unexpected MatNullSpaceCreate count");
    EONSIM_PETSC(PetscPrintf(comm,"scaled=%d reuse=%d numeric_refreshes=8 generations=%" PetscInt_FMT
        " near_nullspace_creations=%" PetscInt_FMT " max_checked_residual=%.17g\n",
        int(scaled),int(reuse),stats.hierarchy_rebuilds,basis_builds,maximum));
}
}

extern "C" PetscErrorCode __real_MatNullSpaceCreate(MPI_Comm,PetscBool,PetscInt,const Vec[],MatNullSpace*);
extern "C" PetscErrorCode __wrap_MatNullSpaceCreate(MPI_Comm comm,PetscBool constant,PetscInt n,const Vec modes[],MatNullSpace* space) {
    if(n==3) ++basis_builds;
    return __real_MatNullSpaceCreate(comm,constant,n,modes,space);
}

int main(int argc,char** argv) {
    PetscInitialize(&argc,&argv,nullptr,nullptr);
    int status=0;
    try { exercise(PETSC_COMM_WORLD); }
    catch(const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        status=1;
    }
    PetscFinalize();
    return status;
}
