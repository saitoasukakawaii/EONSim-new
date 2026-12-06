#include "hierarchy.hpp"
#include "../fsi_profile.hpp"
#include <cmath>
#include <limits>

namespace eonsim::fsi_mg_detail {
void Hierarchy::attach_solid_near_nullspace(Level& fine) {
    PetscInt begin=0,end=0,selected_local=0,matrix_local=0;
    EONSIM_PETSC(MatGetOwnershipRange(fine.matrix.get(),&begin,&end));
    EONSIM_PETSC(ISGetLocalSize(fine.solid_rows.get(),&selected_local));
    EONSIM_PETSC(MatGetLocalSize(fine.solid_matrix.get(),&matrix_local,nullptr));
    check(comm,selected_local==matrix_local,
        "structural submatrix ownership does not match its selected row ordering");
    const PetscInt* selected=nullptr;
    EONSIM_PETSC(ISGetIndices(fine.solid_rows.get(),&selected));
    std::vector<PetscInt> selected_rows(static_cast<std::size_t>(selected_local));
    for(PetscInt i=0;i<selected_local;++i) selected_rows[static_cast<std::size_t>(i)]=selected[i];
    EONSIM_PETSC(ISRestoreIndices(fine.solid_rows.get(),&selected));

    // fine_data() already constructs six physical rigid-body candidates:
    // translations [3,4,5] and rotations [16,17,18]. In a field-scaled
    // hierarchy equilibrate() has already transformed these right modes by
    // R_s^{-1}, which is the correct basis for A_hat_ss=L_s*A_ss*R_s.
    // Keep the submatrix scalar: the principal IS is ragged and cannot be
    // assigned a false uniform block size or passed to the block rigid-body helper.
    std::vector<PetscOwner<Vec,VecDestroy>> basis;
    constexpr PetscInt candidate_modes[]={3,4,5,16,17,18};
    for(const PetscInt candidate_index:candidate_modes) {
        PetscOwner<Vec,VecDestroy> mode;
        EONSIM_PETSC(MatCreateVecs(fine.solid_matrix.get(),mode.put(),nullptr));
        PetscInt local_size=0;
        EONSIM_PETSC(VecGetLocalSize(mode.get(),&local_size));
        check(comm,local_size==selected_local,
            "structural near-nullspace vector has incompatible local ownership");
        EONSIM_PETSC(VecSet(mode.get(),0.));
        PetscScalar* values=nullptr;
        EONSIM_PETSC(VecGetArray(mode.get(),&values));
        bool valid=true;
        for(PetscInt i=0;i<selected_local;++i) {
            const PetscInt local_row=selected_rows[static_cast<std::size_t>(i)]-begin;
            if(local_row<0||local_row>=static_cast<PetscInt>(fine.data.candidates.size())) {
                valid=false;
                continue;
            }
            const double value=fine.data.candidates[static_cast<std::size_t>(local_row)][candidate_index];
            valid=valid&&std::isfinite(value);
            values[i]=value;
        }
        EONSIM_PETSC(VecRestoreArray(mode.get(),&values));
        check(comm,valid,"structural near-nullspace row is outside the fine semantic layout");

        PetscReal original_norm=0.;
        EONSIM_PETSC(VecNorm(mode.get(),NORM_2,&original_norm));
        check(comm,std::isfinite(original_norm),"nonfinite structural rigid-body candidate");
        if(original_norm==0.) continue;

        // Two-pass distributed modified Gram-Schmidt removes modes made
        // dependent by ragged components, constraints, or degenerate geometry.
        for(int pass=0;pass<2;++pass) for(const auto& q:basis) {
            PetscScalar coefficient=0.;
            EONSIM_PETSC(VecDot(q.get(),mode.get(),&coefficient));
            EONSIM_PETSC(VecAXPY(mode.get(),-coefficient,q.get()));
        }
        PetscReal norm=0.;
        EONSIM_PETSC(VecNorm(mode.get(),NORM_2,&norm));
        check(comm,std::isfinite(norm),"nonfinite orthogonalized structural rigid-body candidate");
        if(norm<=256.*std::numeric_limits<double>::epsilon()*original_norm) continue;
        EONSIM_PETSC(VecScale(mode.get(),1./norm));
        basis.push_back(std::move(mode));
    }

    fine.solid_near_null_modes=0;
    stats.solid_near_null_modes=0;
    if(basis.empty()) {
        EONSIM_PETSC(MatSetNearNullSpace(fine.solid_matrix.get(),nullptr));
        return;
    }

    bool orthonormal=true;
    for(std::size_t i=0;i<basis.size();++i) {
        PetscReal norm=0.;
        EONSIM_PETSC(VecNorm(basis[i].get(),NORM_2,&norm));
        orthonormal=orthonormal&&std::isfinite(norm)&&std::abs(norm-1.)<=1e-12;
        for(std::size_t j=0;j<i;++j) {
            PetscScalar product=0.;
            EONSIM_PETSC(VecDot(basis[i].get(),basis[j].get(),&product));
            orthonormal=orthonormal&&std::isfinite(PetscRealPart(product))&&
                std::abs(PetscRealPart(product))<=1e-12;
        }
    }
    check(comm,orthonormal,"structural near-nullspace basis is not globally orthonormal");

    std::vector<Vec> vectors;
    vectors.reserve(basis.size());
    for(const auto& mode:basis) vectors.push_back(mode.get());
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> near_nullspace;
    EONSIM_PETSC(MatNullSpaceCreate(comm,PETSC_FALSE,static_cast<PetscInt>(vectors.size()),
        vectors.data(),near_nullspace.put()));
    // This is a near-nullspace for GAMG, not an assertion that the dynamic,
    // constrained structural tangent has an exact rigid-body nullspace.
    EONSIM_PETSC(MatSetNearNullSpace(fine.solid_matrix.get(),near_nullspace.get()));

    MatNullSpace attached=nullptr;
    EONSIM_PETSC(MatGetNearNullSpace(fine.solid_matrix.get(),&attached));
    PetscInt attached_modes=0;
    if(attached) EONSIM_PETSC(MatNullSpaceGetVecs(attached,nullptr,&attached_modes,nullptr));
    check(comm,attached!=nullptr&&attached_modes==static_cast<PetscInt>(vectors.size()),
        "PETSc did not retain the complete structural near-nullspace basis");
    fine.solid_near_null_modes=attached_modes;
    stats.solid_near_null_modes=attached_modes;
}

void Hierarchy::setup_solid_return() {
    auto& fine=levels.front();
    fine.solid_near_null_modes=0;
    stats.solid_near_null_modes=0;
    if(!fine.solid_rows.get()) {
        PetscInt begin=0,end=0;
        EONSIM_PETSC(MatGetOwnershipRange(fine.matrix.get(),&begin,&end));
        std::vector<PetscInt> rows;
        for(PetscInt i=begin;i<end;++i)
            if(fine.data.active[i-begin]&&field(fine.data.semantics[i-begin])==2) rows.push_back(i);
        EONSIM_PETSC(ISCreateGeneral(comm,static_cast<PetscInt>(rows.size()),rows.data(),PETSC_COPY_VALUES,fine.solid_rows.put()));
    }
    PetscInt rows=0;
    EONSIM_PETSC(ISGetSize(fine.solid_rows.get(),&rows));
    if(!rows) return;
    auto reuse=fine.solid_matrix.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
    EONSIM_PETSC(profile_fsi_operation(reuse==MAT_INITIAL_MATRIX?fine.solid_extract_event:fine.solid_update_event,[&]{
        return MatCreateSubMatrix(fine.matrix.get(),fine.solid_rows.get(),fine.solid_rows.get(),reuse,fine.solid_matrix.put());
    }));
    if(!fine.solid_solver.get()) {
        EONSIM_PETSC(KSPCreate(comm,fine.solid_solver.put()));
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(fine.solid_solver.get(),&pc));
        if(configuration.solid_iterative) {
            // Component constraints leave a ragged principal IS. Keep its scalar
            // AIJ graph; an optional semantic near-nullspace is attached below.
            // Independent left/right scaling need not preserve symmetry.
            KSP inner=fine.solid_solver.get();
            EONSIM_PETSC(KSPSetType(inner,KSPGMRES));
            EONSIM_PETSC(KSPSetPCSide(inner,PC_RIGHT));
            EONSIM_PETSC(KSPSetNormType(inner,KSP_NORM_UNPRECONDITIONED));
            EONSIM_PETSC(KSPGMRESSetRestart(inner,40));
            EONSIM_PETSC(KSPSetTolerances(inner,configuration.solid_rtol,0.,PETSC_DEFAULT,200));
            EONSIM_PETSC(PCSetType(pc,PCGAMG));
            EONSIM_PETSC(PCGAMGSetType(pc,PCGAMGAGG));
        } else {
            EONSIM_PETSC(KSPSetType(fine.solid_solver.get(),KSPPREONLY));
            EONSIM_PETSC(PCSetType(pc,PCLU));
            EONSIM_PETSC(PCFactorSetMatSolverType(pc,MATSOLVERMUMPS));
        }
        EONSIM_PETSC(MatCreateVecs(fine.solid_matrix.get(),fine.solid_delta.put(),nullptr));
    }
    EONSIM_PETSC(KSPSetOperators(fine.solid_solver.get(),fine.solid_matrix.get(),fine.solid_matrix.get()));
    if(configuration.solid_iterative&&configuration.solid_near_nullspace)
        attach_solid_near_nullspace(fine);
    else EONSIM_PETSC(MatSetNearNullSpace(fine.solid_matrix.get(),nullptr));
    EONSIM_PETSC(profile_fsi_operation(fine.solid_setup_event,[&]{return KSPSetUp(fine.solid_solver.get());}));
    MatInfo info{};
    EONSIM_PETSC(MatGetInfo(fine.solid_matrix.get(),MAT_GLOBAL_SUM,&info));
    if(configuration.solid_iterative) {
        PetscReal rtol=0.;
        EONSIM_PETSC(KSPGetTolerances(fine.solid_solver.get(),&rtol,nullptr,nullptr,nullptr));
        EONSIM_PETSC(PetscPrintf(comm,"mg_solid_block rows=%" PetscInt_FMT " nnz=%.0f solver=gmres_gamg rtol=%.17g near_null_modes=%" PetscInt_FMT "\n",
            rows,info.nz_used,double(rtol),fine.solid_near_null_modes));
    } else {
        EONSIM_PETSC(PetscPrintf(comm,"mg_solid_block rows=%" PetscInt_FMT " nnz=%.0f solver=mumps\n",rows,info.nz_used));
    }
}

PetscErrorCode Hierarchy::solid_return(Vec rhs,Vec solution,bool& valid,bool capture) {
    PetscFunctionBeginUser;
    auto& fine=levels.front();
    if(!fine.solid_solver.get()) PetscFunctionReturn(PETSC_SUCCESS);
    PetscCall(residual(0,rhs,solution,false));
    Vec block=nullptr;
    PetscCall(VecGetSubVector(fine.residual.get(),fine.solid_rows.get(),&block));
    KSP inner=fine.solid_solver.get();
    auto local_error=profile_fsi_operation(fine.solid_apply_event,[&]{
        return KSPSolve(inner,block,fine.solid_delta.get());
    });
    KSPConvergedReason local_reason=KSP_CONVERGED_ITERATING;
    PCFailedReason local_failure=PC_NOERROR;
    PC pc=nullptr;
    if(!local_error) local_error=KSPGetConvergedReason(inner,&local_reason);
    if(!local_error) local_error=KSPGetPC(inner,&pc);
    if(!local_error) local_error=PCGetFailedReason(pc,&local_failure);
    // PETSc can return a rank-local failure reason. Agree while the RHS
    // subvector is borrowed, before any rank can skip a collective.
    const int local_status[]={int(local_error),-int(local_reason),int(local_failure),-int(local_failure)};
    int status[4]{};
    PetscCallMPI(MPI_Allreduce(local_status,status,4,MPI_INT,MPI_MAX,comm));
    const auto error=static_cast<PetscErrorCode>(status[0]);
    const auto reason=static_cast<KSPConvergedReason>(-status[1]);
    const int failure=status[3]>0?-status[3]:status[2];
    const bool failed=reason<=0||failure!=PC_NOERROR;
    PetscErrorCode diagnostic=PETSC_SUCCESS;
    if(!error&&(capture||failed)) diagnostic=report_solid_return(fine,block,capture,failed,reason,failure);
    PetscCall(VecRestoreSubVector(fine.residual.get(),fine.solid_rows.get(),&block));
    PetscCall(error);
    PetscCall(diagnostic);
    if(failed) {
        valid=false;
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscCall(VecGetSubVector(solution,fine.solid_rows.get(),&block));
    const auto update=VecAXPY(block,1.,fine.solid_delta.get());
    PetscCall(VecRestoreSubVector(solution,fine.solid_rows.get(),&block));
    PetscCall(update);
    PetscFunctionReturn(PETSC_SUCCESS);
}
} // namespace eonsim::fsi_mg_detail
