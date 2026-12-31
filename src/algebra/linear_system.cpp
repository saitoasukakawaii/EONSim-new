#include "eonsim/linear_system.hpp"
#include "linear/gpu_solver.hpp"
#include "../core/collective_stage.hpp"
#include "linear/block_operator.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim {
namespace {
// Standalone library calls may bypass the application-level options check.
// Repeat exact agreement only at session creation or configuration changes.
void agree_session(MPI_Comm comm,const SolverConfig& config,const std::string& options)
{
    int size=0;
    collective::check(comm,MPI_Comm_size(comm,&size));
    if (size==1) return;
    double settings[]{config.relative_tolerance,config.absolute_tolerance,double(config.maximum_iterations)};
    collective::check(comm,MPI_Bcast(settings,3,MPI_DOUBLE,0,comm));
    std::uint64_t length=options.size();
    collective::check(comm,MPI_Bcast(&length,1,MPI_UINT64_T,0,comm));
    std::string reference;
    collective::local_stage(comm,"Linear session options",[&] {
        if (length>std::numeric_limits<int>::max() || length!=options.size() ||
            settings[0]!=config.relative_tolerance || settings[1]!=config.absolute_tolerance ||
            settings[2]!=config.maximum_iterations)
            throw std::runtime_error("Linear solver settings differ across ranks or exceed the MPI count range");
        reference=options;
    });
    collective::check(comm,MPI_Bcast(reference.data(),static_cast<int>(length),MPI_CHAR,0,comm));
    collective::local_stage(comm,"Linear session options",[&] {
        if (options!=reference) throw std::runtime_error("PETSc options differ across ranks");
    });
}
} // namespace

LinearSystem::LinearSystem(MPI_Comm communicator, const AlgebraLayout& layout,
                           OperatorKind kind, std::string prefix)
    : communicator_(communicator), layout_(layout), kind_(kind), prefix_(std::move(prefix))
{
    reset_storage();
}

void LinearSystem::reset_storage()
{
    const auto& layout=layout_;
    matrix_={}; rhs_={}; solution_={}; work_={}; row_scale_={};
    EONSIM_PETSC(MatCreateAIJ(communicator_, layout.owned, layout.owned, layout.global, layout.global,
                            0, layout.diagonal.data(), 0, layout.off_diagonal.data(), matrix_.put()));
    EONSIM_PETSC(MatSetOption(matrix_.get(), MAT_NEW_NONZERO_ALLOCATION_ERR, PETSC_TRUE));
    const auto ghosts = static_cast<PetscInt>(layout.local_to_global.size())-layout.owned;
    EONSIM_PETSC(VecCreateGhost(communicator_, layout.owned, layout.global, ghosts,
                              ghosts ? layout.local_to_global.data()+layout.owned : nullptr, solution_.put()));
    EONSIM_PETSC(VecDuplicate(solution_.get(), rhs_.put()));
    EONSIM_PETSC(VecDuplicate(rhs_.get(), work_.put()));
    EONSIM_PETSC(VecSet(rhs_.get(), 0.0));
    EONSIM_PETSC(VecSet(solution_.get(), 0.0));
}

bool LinearSystem::begin_assembly(Assembly update, const std::vector<PetscInt>& fixed)
{
    const bool invalid = !std::is_sorted(fixed.begin(), fixed.end()) ||
        std::adjacent_find(fixed.begin(), fixed.end()) != fixed.end() ||
        (!fixed.empty() && (fixed.front() < layout_.begin || fixed.back() >= layout_.begin + layout_.owned));
    // add() is local. Even one rank can have outstanding off-owner entries.
    // MatZeroEntries also preserves a previous operator's nullspace metadata.
    const bool rebuild=phase_==Phase::inserting || phase_==Phase::singular;
    int flags[]{invalid, update == Assembly::refresh, update != Assembly::reuse ||
                phase_ != Phase::cached || fixed_ != fixed, !fixed.empty(), rebuild};
    collective::check(communicator_,MPI_Allreduce(MPI_IN_PLACE, flags, 5, MPI_INT, MPI_MAX, communicator_));
    if (flags[0]) throw std::runtime_error("Repeated assembly requires sorted unique owned constraints");
    persistent_ = true;
    save_ = !flags[1];
    reuse_ = !flags[2];
    if (!reuse_) {
        solver_ = {};
        lifting_ = {};
        boundary_ = {};
        fixed_ = fixed;
        if (flags[4]) reset_storage();
        else if (phase_ != Phase::empty) EONSIM_PETSC(MatZeroEntries(matrix_.get()));
        if (save_ && flags[3])
            EONSIM_PETSC(VecCreateMPI(communicator_, static_cast<PetscInt>(fixed.size()), PETSC_DECIDE, boundary_.put()));
    }
    EONSIM_PETSC(VecSet(rhs_.get(), 0.0));
    EONSIM_PETSC(VecSet(solution_.get(), 0.0));
    phase_=Phase::inserting;
    return reuse_;
}

void LinearSystem::add(PetscInt count, const PetscInt* dofs, const double* stiffness, const double* load)
{
    phase_=Phase::inserting;
    if (!reuse_) EONSIM_PETSC(MatSetValues(matrix_.get(), count, dofs, count, dofs, stiffness, ADD_VALUES));
    EONSIM_PETSC(VecSetValues(rhs_.get(), count, dofs, load, ADD_VALUES));
}

void LinearSystem::equilibrate()
{
    if(kind_!=OperatorKind::general)return;
    // Equilibrate after Dirichlet lifting so the saved columns remain in
    // physical units. A cached operator is already scaled, each new RHS is not.
    if(!reuse_) {
        if(!row_scale_.get())EONSIM_PETSC(VecDuplicate(rhs_.get(),row_scale_.put()));
        EONSIM_PETSC(MatGetRowMaxAbs(matrix_.get(),row_scale_.get(),nullptr));
        PetscReal smallest=0,largest=0;
        EONSIM_PETSC(VecMin(row_scale_.get(),nullptr,&smallest));
        EONSIM_PETSC(VecMax(row_scale_.get(),nullptr,&largest));
        if(!(smallest>0)||!std::isfinite(1/smallest)||!std::isfinite(largest))
            throw LinearSolveFailure("Cannot equilibrate a zero or non-finite matrix row");
        EONSIM_PETSC(VecReciprocal(row_scale_.get()));
        // Even after row equilibration, e.g. a 300 K background can dominate
        // small concentration changes. Normalize large field loads once per
        // operator. The unit floor avoids amplifying nearly homogeneous data.
        if(layout_.fields.size()>1) {
            std::vector<double> peak(layout_.fields.size(),1.);
            EONSIM_PETSC(VecPointwiseMult(work_.get(),rhs_.get(),row_scale_.get()));
            const PetscScalar* load=nullptr;
            EONSIM_PETSC(VecGetArrayRead(work_.get(),&load));
            std::size_t field=0;
            for(const auto& group:layout_.fields) {
                for(const auto id:group.second)peak[field]=std::max(peak[field],std::abs(load[id-layout_.begin]));
                ++field;
            }
            EONSIM_PETSC(VecRestoreArrayRead(work_.get(),&load));
            collective::check(communicator_,MPI_Allreduce(MPI_IN_PLACE,peak.data(),static_cast<int>(peak.size()),
                                                        MPI_DOUBLE,MPI_MAX,communicator_));
            PetscScalar* scale=nullptr;
            EONSIM_PETSC(VecGetArray(row_scale_.get(),&scale));
            field=0;
            for(const auto& group:layout_.fields) {
                for(const auto id:group.second)scale[id-layout_.begin]/=peak[field];
                ++field;
            }
            EONSIM_PETSC(VecRestoreArray(row_scale_.get(),&scale));
            EONSIM_PETSC(VecMin(row_scale_.get(),nullptr,&smallest));
            if(!(smallest>0)||!std::isfinite(1/smallest))
                throw LinearSolveFailure("Non-invertible field scaling");
        }
        EONSIM_PETSC(MatDiagonalScale(matrix_.get(),row_scale_.get(),nullptr));
    }
    EONSIM_PETSC(VecPointwiseMult(rhs_.get(),rhs_.get(),row_scale_.get()));
}

void LinearSystem::constrain(const std::vector<PetscInt>& dofs, const std::vector<double>& values)
{
    int invalid = dofs.size() != values.size() || (persistent_ && dofs != fixed_);
    collective::check(communicator_,MPI_Allreduce(MPI_IN_PLACE, &invalid, 1, MPI_INT, MPI_MAX, communicator_));
    if (invalid) throw std::runtime_error("Invalid Dirichlet data");
    if (!reuse_) {
        EONSIM_PETSC(MatAssemblyBegin(matrix_.get(), MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(matrix_.get(), MAT_FINAL_ASSEMBLY));
    }
    EONSIM_PETSC(VecAssemblyBegin(rhs_.get()));
    EONSIM_PETSC(VecAssemblyEnd(rhs_.get()));
    const auto n = static_cast<PetscInt>(dofs.size());
    if (save_) {
        if (boundary_.get()) {
            if (!reuse_) {
                // A[:,D] includes contributions to rows owned on other ranks.
                // Extract it before zeroing the original rows and columns.
                PetscOwner<IS, ISDestroy> rows, columns;
                EONSIM_PETSC(ISCreateStride(communicator_, layout_.owned, layout_.begin, 1, rows.put()));
                EONSIM_PETSC(ISCreateGeneral(communicator_, n, dofs.data(), PETSC_COPY_VALUES, columns.put()));
                EONSIM_PETSC(MatCreateSubMatrix(matrix_.get(), rows.get(), columns.get(),
                                                MAT_INITIAL_MATRIX, lifting_.put()));
                EONSIM_PETSC(MatZeroRowsColumns(matrix_.get(), n, dofs.data(), 1.0, nullptr, nullptr));
            }
            PetscScalar* g = nullptr;
            EONSIM_PETSC(VecGetArray(boundary_.get(), &g));
            std::copy(values.begin(), values.end(), g);
            EONSIM_PETSC(VecRestoreArray(boundary_.get(), &g));
            EONSIM_PETSC(MatMult(lifting_.get(), boundary_.get(), work_.get()));
            EONSIM_PETSC(VecAXPY(rhs_.get(), -1.0, work_.get()));
            EONSIM_PETSC(VecSetValues(rhs_.get(), n, dofs.data(), values.data(), INSERT_VALUES));
            EONSIM_PETSC(VecAssemblyBegin(rhs_.get()));
            EONSIM_PETSC(VecAssemblyEnd(rhs_.get()));
        }
        equilibrate();
        phase_=Phase::assembled;
        return;
    }
    EONSIM_PETSC(VecSet(work_.get(), 0.0));
    EONSIM_PETSC(VecSetValues(work_.get(), n, dofs.data(), values.data(), INSERT_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(work_.get()));
    EONSIM_PETSC(VecAssemblyEnd(work_.get()));
    // Symmetric row/column elimination: b_free -= A_free,boundary * g.
    EONSIM_PETSC(MatZeroRowsColumns(matrix_.get(), n, dofs.data(), 1.0, work_.get(), rhs_.get()));
    equilibrate();
    phase_=Phase::assembled;
}

void LinearSystem::constant_nullspace(double tolerance)
{
    if(kind_!=OperatorKind::symmetric)throw std::runtime_error("Constant nullspace requires a symmetric linear system");
    if(!(tolerance>0)||!std::isfinite(tolerance)) throw std::runtime_error("Invalid nullspace compatibility tolerance");
    PetscScalar sum=0; PetscReal norm=0;
    EONSIM_PETSC(VecSum(rhs_.get(),&sum));
    EONSIM_PETSC(VecNorm(rhs_.get(),NORM_1,&norm));
    if(std::abs(sum)>tolerance*std::max(1.,norm))
        throw std::runtime_error("Incompatible pure Neumann load: integral source plus outward flux is nonzero");
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> nullspace;
    EONSIM_PETSC(MatNullSpaceCreate(communicator_,PETSC_TRUE,0,nullptr,nullspace.put()));
    PetscBool valid=PETSC_FALSE;
    EONSIM_PETSC(MatNullSpaceTest(nullspace.get(),matrix_.get(),&valid));
    if(!valid) throw std::runtime_error("Constant vector is not an operator nullspace");
    phase_=Phase::singular;
    save_=false;
    EONSIM_PETSC(MatSetNullSpace(matrix_.get(),nullspace.get()));
    EONSIM_PETSC(MatSetTransposeNullSpace(matrix_.get(),nullspace.get()));
    EONSIM_PETSC(MatNullSpaceRemove(nullspace.get(),rhs_.get()));
}

LinearResult LinearSystem::solve(const SolverConfig& config, bool full_diagnostics)
{
    // Only a successful solve may return the session to the cache. Taking
    // ownership here releases even a partially configured KSP on failure.
    auto solver = std::move(solver_);
    PetscObjectState initial_state=0;
    if (save_) {
        // A failed solve must not authorize reuse, even if a custom PC
        // partially changed the operator before reporting its failure.
        phase_=Phase::assembled;
        EONSIM_PETSC(MatGetState(matrix_.get(),&initial_state));
    }
    if (persistent_) {
        char* text = nullptr;
        EONSIM_PETSC(PetscOptionsGetAll(nullptr, &text));
        const char* current = text ? text : "";
        int flags[]{!solver.get() || options_ != current || relative_ != config.relative_tolerance ||
                    absolute_ != config.absolute_tolerance || iterations_ != config.maximum_iterations,
                    full_diagnostics, !full_diagnostics};
        collective::check(communicator_,MPI_Allreduce(MPI_IN_PLACE,flags,3,MPI_INT,MPI_MAX,communicator_));
        if (flags[0]) {
            solver = {};
            try { options_ = current; }
            catch (...) { (void)PetscFree(text); throw; }
            relative_ = config.relative_tolerance;
            absolute_ = config.absolute_tolerance;
            iterations_ = config.maximum_iterations;
        }
        EONSIM_PETSC(PetscFree(text));
        if (flags[1] && flags[2]) throw std::runtime_error("Linear diagnostics differ across ranks");
        if (flags[0]) agree_session(communicator_,config,options_);
    }
    if (full_diagnostics && kind_==OperatorKind::symmetric) {
        PetscBool symmetric = PETSC_FALSE;
        EONSIM_PETSC(MatIsSymmetric(matrix_.get(), 1e-12, &symmetric));
        if (!symmetric) throw std::runtime_error("Constrained Poisson operator is not symmetric");
    }
    PC preconditioner = nullptr;
    if (!solver.get()) {
        EONSIM_PETSC(KSPCreate(communicator_, solver.put()));
        auto action=blocked::create(communicator_,layout_);
        if(action.get()) {
            blocked::refresh(action.get(),matrix_.get());
            MatNullSpace space=nullptr;
            EONSIM_PETSC(MatGetNullSpace(matrix_.get(),&space));
            if(space) EONSIM_PETSC(MatSetNullSpace(action.get(),space));
            EONSIM_PETSC(MatGetTransposeNullSpace(matrix_.get(),&space));
            if(space) EONSIM_PETSC(MatSetTransposeNullSpace(action.get(),space));
        }
        EONSIM_PETSC(KSPSetOperators(solver.get(),action.get()?action.get():matrix_.get(),matrix_.get()));
        if (!prefix_.empty()) EONSIM_PETSC(KSPSetOptionsPrefix(solver.get(), prefix_.c_str()));
        EONSIM_PETSC(KSPSetType(solver.get(), kind_==OperatorKind::symmetric ? KSPCG : KSPGMRES));
        EONSIM_PETSC(KSPSetNormType(solver.get(), KSP_NORM_UNPRECONDITIONED));
        EONSIM_PETSC(KSPGetPC(solver.get(), &preconditioner));
        EONSIM_PETSC(PCSetType(preconditioner, PCJACOBI));
        EONSIM_PETSC(KSPSetTolerances(solver.get(), config.relative_tolerance, config.absolute_tolerance,
                                    PETSC_DEFAULT, config.maximum_iterations));
        EONSIM_PETSC(KSPSetFromOptions(solver.get()));
        // Always evaluate the true residual against the physical system.
        // Without restoration KSPSolve returns x in original coordinates
        // but leaves A and b in the scaled coordinates.
        PetscBool scaled=PETSC_FALSE;
        EONSIM_PETSC(KSPGetDiagonalScale(solver.get(),&scaled));
        if (scaled) EONSIM_PETSC(KSPSetDiagonalScaleFix(solver.get(),PETSC_TRUE));
        const char* selected_pc = nullptr;
        EONSIM_PETSC(PCGetType(preconditioner, &selected_pc));
        if (std::string(selected_pc) == PCFIELDSPLIT) {
            for (const auto& field : layout_.fields) {
                PetscOwner<IS, ISDestroy> indices;
                EONSIM_PETSC(ISCreateGeneral(communicator_, field.second.size(), field.second.data(), PETSC_COPY_VALUES, indices.put()));
                EONSIM_PETSC(PCFieldSplitSetIS(preconditioner, field.first.c_str(), indices.get()));
            }
        }
        gpu::configure(solver.get(),gpu::options(communicator_));
    } else {
        EONSIM_PETSC(KSPGetPC(solver.get(), &preconditioner));
    }
    const auto solve_error=KSPSolve(solver.get(), rhs_.get(), solution_.get());
    KSPConvergedReason reason=KSP_CONVERGED_ITERATING;
    PCFailedReason pc_failure=PC_NOERROR;
    const auto reason_error=KSPGetConvergedReason(solver.get(), &reason);
    const auto pc_error=PCGetFailedReason(preconditioner,&pc_failure);
    // In PETSc 3.19 PREONLY, a PC failure may yield rank-local reasons.
    // All ranks decide before any residual/ghost collective or exception.
    int flags[2]{reason_error||pc_error||(solve_error&&solve_error!=PETSC_ERR_NOT_CONVERGED),
                 solve_error||reason<=0||pc_failure!=PC_NOERROR},global_flags[2]{};
    collective::check(communicator_,MPI_Allreduce(flags,global_flags,2,MPI_INT,MPI_MAX,communicator_));
    if(global_flags[0])throw std::runtime_error("Collective linear solver API failure");
    if(global_flags[1])throw LinearSolveFailure(std::string("Linear solve did not converge: ")+KSPConvergedReasons[reason]+" pc_reason="+std::to_string(pc_failure));
    LinearResult result;
    result.reason = KSPConvergedReasons[reason];
    EONSIM_PETSC(KSPGetIterationNumber(solver.get(), &result.iterations));
    EONSIM_PETSC(KSPGetTolerances(solver.get(), &result.relative_tolerance, &result.absolute_tolerance, nullptr, nullptr));
    EONSIM_PETSC(MatMult(matrix_.get(), solution_.get(), work_.get()));
    EONSIM_PETSC(VecAXPY(work_.get(), -1.0, rhs_.get()));
    auto verify=[&](const char* message) {
        const double tolerance=std::max(result.absolute_tolerance,result.relative_tolerance*result.rhs_norm);
        if(!std::isfinite(result.true_residual)||!std::isfinite(result.rhs_norm)||result.true_residual>tolerance)
            throw LinearSolveFailure(message);
    };
    EONSIM_PETSC(VecNorm(work_.get(), NORM_2, &result.true_residual));
    EONSIM_PETSC(VecNorm(rhs_.get(), NORM_2, &result.rhs_norm));
    if(row_scale_.get()) {
        verify("Equilibrated true residual does not satisfy the configured linear solve tolerance");
        // D^{-1}(DAx-Db) and D^{-1}Db give the physical norms. Reuse work_
        // so that the cached operator, RHS and solution are not perturbed.
        EONSIM_PETSC(VecPointwiseDivide(work_.get(),work_.get(),row_scale_.get()));
        EONSIM_PETSC(VecNorm(work_.get(),NORM_2,&result.true_residual));
        EONSIM_PETSC(VecPointwiseDivide(work_.get(),rhs_.get(),row_scale_.get()));
        EONSIM_PETSC(VecNorm(work_.get(),NORM_2,&result.rhs_norm));
    }
    verify("True residual does not satisfy the configured linear solve tolerance");
    const char *ksp = nullptr, *pc = nullptr;
    EONSIM_PETSC(KSPGetType(solver.get(), &ksp));
    EONSIM_PETSC(PCGetType(preconditioner, &pc));
    result.ksp_type = ksp;
    result.pc_type = pc;
    MatInfo info{};
    EONSIM_PETSC(MatGetInfo(matrix_.get(), MAT_GLOBAL_SUM, &info));
    result.nonzeros = info.nz_used;
    EONSIM_PETSC(VecGhostUpdateBegin(solution_.get(), INSERT_VALUES, SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(solution_.get(), INSERT_VALUES, SCATTER_FORWARD));
    Vec local = nullptr;
    EONSIM_PETSC(VecGhostGetLocalForm(solution_.get(), &local));
    const PetscInt n = layout_.local_to_global.size();
    result.values.resize(static_cast<std::size_t>(n));
    const PetscScalar* data = nullptr;
    EONSIM_PETSC(VecGetArrayRead(local, &data));
    std::copy(data, data+n, result.values.begin());
    EONSIM_PETSC(VecRestoreArrayRead(local, &data));
    EONSIM_PETSC(VecGhostRestoreLocalForm(solution_.get(), &local));
    PetscObjectState final_state=0;
    if (save_) EONSIM_PETSC(MatGetState(matrix_.get(),&final_state));
    int invalid[]{std::any_of(result.values.begin(), result.values.end(), [](double value) {return !std::isfinite(value);}),
                  initial_state!=final_state};
    collective::check(communicator_,MPI_Allreduce(MPI_IN_PLACE,invalid,2,MPI_INT,MPI_MAX,communicator_));
    if (invalid[0]) throw std::runtime_error("Non-finite solution");
    // In-place scaling or a user PC can update matrix values without a
    // graph change. Invalidate the lift, numerical operator and PC together.
    if (save_ && !invalid[1]) {
        phase_=Phase::cached;
        solver_ = std::move(solver);
    }
    return result;
}
} // namespace eonsim
