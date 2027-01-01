#include "eonsim/nonlinear_system.hpp"
#include "preconditioner/solid_bddc.hpp"
#include "nonlinear/nonlinear_workspace.hpp"
#include "nonlinear/block_trace.hpp"
#include "linear/krylov_convergence.hpp"
#include "linear/outer_fgmres.hpp"
#include "solver_diagnostics.hpp"
#include "eonsim/schur_solver.hpp"
#include "eonsim/pc_plan.hpp"
#include "eonsim/deflated_fgmres.hpp"
#include "eonsim/solve_progress.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#if defined(__linux__)
#include <sys/resource.h>
#endif

namespace eonsim {
using namespace nonlinear_detail;
using solver_diagnostics::verify_operator_permutation;
using solver_diagnostics::local_solver_report;

namespace {
// The shell borrows the distributed diagonal for the entire system lifetime.
PetscErrorCode copy_pc_diagonal(Mat matrix,Vec out) {
    Vec diagonal=nullptr;
    PetscCall(MatShellGetContext(matrix,&diagonal));
    return VecCopy(diagonal,out);
}

// The pressure mass belongs exclusively to P. Never extract blocks from
// the exact MatShell, whose pressure diagonal is zero. The ordered field
// map registers displacement first and pressure second, on every rank.
std::array<KSP,2> mixed_solvers(PC pc) {
    KSP* split=nullptr;
    PetscInt count=0;
    EONSIM_PETSC(PCFieldSplitGetSubKSP(pc,&count,&split));
    std::array<KSP,2> solvers{};
    if(count==2) std::copy_n(split,2,solvers.begin());
    EONSIM_PETSC(PetscFree(split));
    if(count!=2) throw std::runtime_error("Expected displacement and pressure splits");
    return solvers;
}

Mat prepare_mixed_metric(PC pc,Mat action,Mat metric) {
    EONSIM_PETSC(PCSetOperators(pc,action,metric));
    EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
    EONSIM_PETSC(PCSetUp(pc));
    const auto parts=mixed_solvers(pc);
    PC elastic,mass;
    EONSIM_PETSC(KSPGetPC(parts[0],&elastic));
    EONSIM_PETSC(KSPGetPC(parts[1],&mass));
    for(KSP solver:parts) EONSIM_PETSC(KSPSetType(solver,KSPPREONLY));
    EONSIM_PETSC(PCSetType(mass,PCJACOBI));
    EONSIM_PETSC(PCSetType(elastic,PCGAMG));
    // Re-selecting the current type destroys the aggregation data in PETSc.
    PCGAMGType aggregation=nullptr;
    EONSIM_PETSC(PCGAMGGetType(elastic,&aggregation));
    if(!aggregation||std::strcmp(aggregation,PCGAMGAGG))
        EONSIM_PETSC(PCGAMGSetType(elastic,PCGAMGAGG));
    PetscReal threshold=0.;
    EONSIM_PETSC(PCGAMGSetThreshold(elastic,&threshold,1));
    Mat block=nullptr;
    EONSIM_PETSC(KSPGetOperators(parts[0],nullptr,&block));
    return block;
}

PetscErrorCode report_iteration(SNES,PetscInt iteration,PetscReal norm,void* pointer) {
    auto& diagnostics=*static_cast<LinearDiagnostics*>(pointer);
    auto& d=diagnostics;
    if(d.correction_report&&d.active&&d.active->current) {
        const auto now=MPI_Wtime();
        const auto assembly=d.active->current->jacobian_seconds;
        if(iteration>0) {
            const auto jac=assembly-d.cycle_assembly;
            PetscCall(PetscPrintf(d.active->current->comm,
                "correction_time step=%d newton=%d pc_attempt=%d jacobian=%.12g pre_ksp_other=%.12g linear_window=%.12g search_window=%.12g total=%.12g norm=%.16e\n",
                int(d.step),int(iteration),int(d.pc_attempt),jac,d.linear_start-d.cycle_start-jac,
                d.linear_finish-d.linear_start,now-d.linear_finish,now-d.cycle_start,double(norm)));
        }
        d.cycle_start=now;
        d.cycle_assembly=assembly;
    }
    if(diagnostics.progress) diagnostics.progress->iteration(iteration,norm);
    return PETSC_SUCCESS;
}

void require_prediction_jacobian(MPI_Comm comm,SNES snes,Mat assembled,Mat action,const ActiveContext& callbacks,const FsiNest& nest) {
    Mat a=nullptr,p=nullptr;
    decltype(&jacobian) effective=nullptr;
    void* context=nullptr;
    PetscBool mf_operator=PETSC_FALSE,mf=PETSC_FALSE;
    EONSIM_PETSC(SNESGetJacobian(snes,&a,&p,&effective,&context));
    EONSIM_PETSC(SNESGetUseMatrixFree(snes,&mf_operator,&mf));
    const int invalid=effective!=jacobian||context!=&callbacks||a!=(nest.root()?nest.a():(action?action:assembled))||p!=(nest.root()?nest.p():assembled)||
        (nest.root()&&nest.source!=assembled)||mf_operator||mf;
    int any=0;
    if(MPI_Allreduce(&invalid,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Step prediction Jacobian provenance check failed");
    if(any) throw std::runtime_error("Step prediction requires the registered analytic Jacobian and current assembled A/P");
}
}

NonlinearSystem::NonlinearSystem(MPI_Comm comm,const AlgebraLayout& l,PetscOwner<Mat,MatDestroy> pattern,Storage storage)
    :communicator_(comm),layout_(l),storage_(storage),matrix_(std::move(pattern)),local_trial_(l.local_to_global.size())
{
    PetscInt selected=0;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_matnest",&selected,nullptr));
    split_only_=selected==5;
    const bool diagonal=storage==Storage::vector_jacobi;
    const bool scalar=storage==Storage::mixed_gamg_scalar;
    const bool mixed=storage==Storage::mixed_gamg||scalar;
    const bool gamg=storage==Storage::gamg||mixed;
    int local=(split_only_?1:2)|(matrix_.get()?4:8)|(diagonal?16:32)|(gamg?64:128)|(mixed?256:512)|(scalar?1024:2048),global=0;
    collective::check(comm,MPI_Allreduce(&local,&global,1,MPI_INT,MPI_BOR,comm));
    if((global&3)==3||(global&12)==12) throw std::runtime_error("Inconsistent M5 selection or pattern ownership");
    if((global&48)==48) throw std::runtime_error("Inconsistent vector Jacobi selection");
    if((global&192)==192||(global&768)==768||(global&3072)==3072||(gamg&&split_only_)) throw std::runtime_error("Inconsistent gamg selection or MatNest conflict");
    if(diagonal) {
        if(split_only_||matrix_.get()) throw std::runtime_error("Vector Jacobi cannot use MatNest or an assembled pattern");
        EONSIM_PETSC(VecCreateMPI(comm,l.owned,l.global,pc_diagonal_.put()));
        EONSIM_PETSC(MatCreateShell(comm,l.owned,l.owned,l.global,l.global,pc_diagonal_.get(),matrix_.put()));
        EONSIM_PETSC(MatShellSetOperation(matrix_.get(),MATOP_GET_DIAGONAL,
            reinterpret_cast<void(*)(void)>(copy_pc_diagonal)));
    } else if(split_only_) {
        if(matrix_.get()) throw std::runtime_error("M5 needs COO without a monolithic pattern");
        // Layout only, replaced by the exact Nest before any evaluation.
        EONSIM_PETSC(MatCreateShell(comm,l.owned,l.owned,l.global,l.global,nullptr,matrix_.put()));
    } else if(matrix_.get()) {
        int comparison;
        MPI_Comm_compare(comm,PetscObjectComm(reinterpret_cast<PetscObject>(matrix_.get())),&comparison);
        PetscInt rows,columns,begin,end,column_begin,column_end;
        PetscBool assembled;
        EONSIM_PETSC(MatGetSize(matrix_.get(),&rows,&columns));
        EONSIM_PETSC(MatGetOwnershipRange(matrix_.get(),&begin,&end));
        EONSIM_PETSC(MatGetOwnershipRangeColumn(matrix_.get(),&column_begin,&column_end));
        EONSIM_PETSC(MatAssembled(matrix_.get(),&assembled));
        int invalid=(comparison!=MPI_IDENT&&comparison!=MPI_CONGRUENT)||!assembled||
            rows!=l.global||columns!=l.global||begin!=l.begin||end!=l.begin+l.owned||
            column_begin!=l.begin||column_end!=l.begin+l.owned,any_invalid=0;
        MPI_Allreduce(&invalid,&any_invalid,1,MPI_INT,MPI_MAX,comm);
        if(any_invalid) throw std::runtime_error("Preassembled Jacobian pattern does not match algebra layout");
        // Preallocation has established locations, not only spare row capacity.
        EONSIM_PETSC(MatSetOption(matrix_.get(),MAT_NEW_NONZERO_LOCATION_ERR,PETSC_TRUE));
    } else {
        EONSIM_PETSC(MatCreateAIJ(comm,l.owned,l.owned,l.global,l.global,
            0,l.diagonal.empty()?nullptr:l.diagonal.data(),
            0,l.off_diagonal.empty()?nullptr:l.off_diagonal.data(),matrix_.put()));
        EONSIM_PETSC(MatSetOption(matrix_.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
    }
    const auto ghosts=l.local_to_global.size()-l.owned;
    EONSIM_PETSC(VecCreateGhost(comm,l.owned,l.global,ghosts,l.local_to_global.data()+l.owned,solution_.put()));
    EONSIM_PETSC(VecDuplicate(solution_.get(),residual_.put()));
    EONSIM_PETSC(VecDuplicate(solution_.get(),scratch_.put()));
    EONSIM_PETSC(VecSetOption(residual_.get(),VEC_IGNORE_NEGATIVE_INDICES,PETSC_TRUE));
    EONSIM_PETSC(VecSetOption(scratch_.get(),VEC_IGNORE_NEGATIVE_INDICES,PETSC_TRUE));
    if(!split_only_&&!diagonal) EONSIM_PETSC(MatSetOption(matrix_.get(),MAT_KEEP_NONZERO_PATTERN,PETSC_TRUE));
}
void NonlinearSystem::validate_constraints(const SolverConfig& config,const std::vector<PetscInt>& constraints) const
{
    const FieldAcceptance acceptance(communicator_,layout_,config,constraints);
}
void NonlinearSystem::set_jacobian_coo(const std::vector<PetscInt>& rows,const std::vector<PetscInt>& columns,CooRemap remap)
{
    int invalid=pc_diagonal_.get()||coo_enabled_||solve_started_||rows.size()!=columns.size(),any_invalid=0;
    const auto limit=static_cast<std::uintmax_t>(std::numeric_limits<PetscCount>::max());
    if(rows.size()>limit-static_cast<std::uintmax_t>(layout_.owned) ||
       rows.size()>coo_values_.max_size()-static_cast<std::size_t>(layout_.owned)) invalid=1;
    for(auto row:rows) if(row<0||row>=layout_.global) invalid=1;
    for(auto column:columns) if(column<0||column>=layout_.global) invalid=1;
    MPI_Allreduce(&invalid,&any_invalid,1,MPI_INT,MPI_MAX,communicator_);
    if(any_invalid) throw std::runtime_error("Invalid COO Jacobian pattern or configuration after first solve");
    // PETSc may reorder the index arrays. Never expose those mutated arrays to the callback.
    auto i=rows,j=columns;
    for(PetscInt row=layout_.begin;row<layout_.begin+layout_.owned;++row) {
        i.push_back(row); j.push_back(row);
    }
    coo_values_.assign(i.size(),0.);
    PetscInt nest_mode=0;
    EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-fsi_matnest",&nest_mode,nullptr));
    if(split_only_) {
        int missing=!remap;
        collective::check(communicator_,MPI_Allreduce(MPI_IN_PLACE,&missing,1,MPI_INT,MPI_MAX,communicator_));
        if(missing) throw std::runtime_error("M5 requires a physical leaf scatter");
        nest_rows_=std::move(i);
        nest_columns_=std::move(j);
        coo_remap_=std::move(remap);
        coo_enabled_=true;
        return;
    }
    if(nest_mode==3||nest_mode==4) {
        // MatSetPreallocationCOO can permute both arguments in place.
        nest_rows_=i; nest_columns_=j;
    }
    pc_detail::solid_bddc::capture(matrix_.get(),rows,columns,coo_values_);
    EONSIM_PETSC(MatSetPreallocationCOO(matrix_.get(),static_cast<PetscCount>(i.size()),i.data(),j.data()));
    EONSIM_PETSC(MatSetOption(matrix_.get(),MAT_KEEP_NONZERO_PATTERN,PETSC_TRUE));
    EONSIM_PETSC(MatSetOption(matrix_.get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_TRUE));
    coo_enabled_=true;
}
void NonlinearSystem::set_matrix_free_pc_wrapper(std::function<void(KSP)> install)
{
    int invalid=storage_!=Storage::assembled||solve_started_||pc_wrapper_||!install;
    collective::check(communicator_,MPI_Allreduce(MPI_IN_PLACE,&invalid,1,MPI_INT,MPI_MAX,communicator_));
    if(invalid) throw std::invalid_argument("Register one matrix-free PC wrapper with assembled P before the first solve");
    pc_wrapper_=std::move(install);
}
void NonlinearSystem::set_residual_coo(const std::vector<PetscInt>& rows)
{
    const auto limit=static_cast<std::uintmax_t>(std::numeric_limits<PetscCount>::max());
    int invalid=pc_diagonal_.get()||residual_coo_enabled_||solve_started_||rows.size()>limit||
        rows.size()>residual_coo_values_.max_size(),any_invalid=0;
    for(auto row:rows) if(row>=layout_.global) invalid=1;
    MPI_Allreduce(&invalid,&any_invalid,1,MPI_INT,MPI_MAX,communicator_);
    if(any_invalid) throw std::runtime_error("Invalid COO residual pattern or configuration after first solve");
    residual_coo_rows_=rows;
    residual_coo_values_.assign(rows.size(),0.);
    // Only the persistent function target is published. Jacobian-only scratch
    // values are unused; SNES-owned line-search targets are prepared on first
    // use because VecDuplicate does not promise to copy COO state.
    prepare_residual_coo(residual_.get(),residual_coo_rows_,residual_coo_vectors_);
    residual_coo_enabled_=true;
}
NonlinearResult NonlinearSystem::solve_blocks(const SolverConfig& config,
    const std::vector<double>& initial,const std::vector<PetscInt>& constraints,
    const std::vector<double>& prescribed,const std::function<void(const std::vector<double>&,Vec,Mat)>& assemble,
    const BlockIteration& iteration)
{
    if(storage_!=Storage::assembled) throw std::runtime_error("Vector Jacobi and gamg require a matrix-free Newton solve");
    if(split_only_) throw std::runtime_error("M5 requires the monolithic FSI Newton solve");
    if(gpu::options(communicator_).enabled) throw std::runtime_error("-eon_gpu requires a monolithic Newton solve");
    if(solving_) throw std::runtime_error("NonlinearSystem is not reentrant");
    if(pc_wrapper_) throw std::runtime_error("A matrix-free PC wrapper requires a monolithic Newton solve");
    solving_=true; solve_started_=true;
    struct Scope { bool& active; ~Scope() { active=false; } } scope{solving_};
    workspace_.reset();
    const auto& l=layout_;
    const auto comm=communicator_;
    int invalid=initial.size()!=l.local_to_global.size()||constraints.size()!=prescribed.size()||
        !iteration.advance||(iteration.project&&!l.fields.count(iteration.projected_field)),any=0;
    if(!config.fields.empty()) {
        if(config.fields.size()!=l.fields.size()) invalid=1;
        for(const auto& f:l.fields) if(!config.fields.count(f.first))invalid=1;
    }
    if(MPI_Allreduce(&invalid,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any)
        throw std::runtime_error("Invalid block iteration, solver fields or state layout");
    FieldAcceptance acceptance(comm,l,config,constraints);
    // The same globally reduced residual must lead all ranks to the same
    // collective (next predictor, projection, final assembly or rejection).
    std::vector<double> policy{double(config.maximum_iterations)};
    for(const auto& f:acceptance.values) {
        const auto& t=f.tolerance;
        policy.insert(policy.end(),{double(iteration.project&&iteration.projected_field==f.name),
            t.residual_scale,t.absolute_tolerance,t.relative_tolerance,t.constraint_scale,t.constraint_tolerance});
    }
    auto reference=policy;
    if(MPI_Bcast(reference.data(),reference.size(),MPI_DOUBLE,0,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Block iteration policy broadcast failed");
    invalid=reference!=policy;
    if(MPI_Allreduce(&invalid,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any)
        throw std::runtime_error("Block iteration policy differs between ranks");
    std::vector<double> state,direction;
    Context context{comm,l,constraints,prescribed,assemble,acceptance,scratch_.get(),local_trial_,
        coo_enabled_?&coo_values_:nullptr,residual_coo_enabled_?&residual_coo_rows_:nullptr,
        residual_coo_enabled_?&residual_coo_values_:nullptr,residual_coo_vectors_,state,direction,{}};
    context.progress=config.progress;
    struct Profile {
        Context& c;
        std::chrono::steady_clock::time_point start=std::chrono::steady_clock::now();
        double linear=0;
        ~Profile() {
            if(c.progress&&c.progress->profiling())c.progress->nonlinear(
                std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count(),
                c.assembly_seconds,c.callback_seconds,c.ghost_seconds,c.assembly_finalize_seconds,
                c.constraint_seconds,linear,c.jacobian_seconds,c.residual_seconds);
        }
    } profile{context};
    Vec x=solution_.get(),r=residual_.get();
    Mat j=matrix_.get();
    PetscScalar* a;
    EONSIM_PETSC(VecGetArray(x,&a));
    std::copy_n(initial.begin(),l.owned,a);
    for(std::size_t i=0;i<constraints.size();++i) a[constraints[i]-l.begin]=prescribed[i];
    EONSIM_PETSC(VecRestoreArray(x,&a));
    NonlinearResult result;
    const auto apply=[&](const BlockIteration::Update& update) {
        const auto start=std::chrono::steady_clock::now();
        result.linear_iterations+=update(j,r,x,local_trial_);
        profile.linear+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        // Iterative subsolves can introduce roundoff on identity rows.
        EONSIM_PETSC(VecGetArray(x,&a));
        for(std::size_t i=0;i<constraints.size();++i) a[constraints[i]-l.begin]=prescribed[i];
        EONSIM_PETSC(VecRestoreArray(x,&a));
    };
    for(;;) {
        context.evaluate(x,r,j,false);
        context.apply_constraints(r,nullptr);
        acceptance.measure(r,result.iterations==0);
        EONSIM_PETSC(VecNorm(r,NORM_2,&result.residual_norm));
        if(!std::isfinite(result.residual_norm)) throw StepRejected("Nonfinite block residual");
        const bool ready=std::all_of(acceptance.values.begin(),acceptance.values.end(),[&](const auto& f){
            return (iteration.project&&f.name==iteration.projected_field)||accepted(f);
        });
        if(config.progress&&!(ready&&iteration.project))
            config.progress->iteration(result.iterations,result.residual_norm);
        if(ready&&!iteration.project) break;
        // The physical lift is already in x. Every block solves for a
        // homogeneous increment, including at off-rank constrained columns.
        if(acceptance.has_constraints)
            EONSIM_PETSC(MatZeroRowsColumns(j,constraints.size(),constraints.data(),1.,nullptr,nullptr));
        if(ready) {
            apply(iteration.project);
            acceptance.measure(r);
            EONSIM_PETSC(VecNorm(r,NORM_2,&result.residual_norm));
            if(!acceptance.passes()||!std::isfinite(result.residual_norm))
                throw StepRejected("Projection equation failed field acceptance");
            if(config.progress) config.progress->iteration(result.iterations,result.residual_norm);
            break;
        }
        if(result.iterations>=config.maximum_iterations) {
            acceptance.report(std::cout);
            throw StepRejected("Block iteration limit reached before field convergence");
        }
        apply(iteration.advance);
        ++result.iterations;
    }
    // Report actual reactions even for fractional steps, where the final
    // unsplit residual measures the splitting defect, not solver convergence.
    context.evaluate(x,r,nullptr,false);
    local_values(r,result.raw_residual);
    context.apply_constraints(r,nullptr);
    EONSIM_PETSC(VecNorm(r,NORM_2,&result.unsplit_residual_norm));
    if(!std::isfinite(result.unsplit_residual_norm)) throw StepRejected("Nonfinite final block residual");
    if(!iteration.project) {
        acceptance.measure(r);
        if(!acceptance.passes()) throw StepRejected("Final block residual failed field acceptance");
        result.residual_norm=result.unsplit_residual_norm;
    }
    if(!config.table_interval&&!config.fields.empty()) acceptance.report(std::cout);
    if(config.progress&&config.progress->file()) acceptance.report(*config.progress->file());
    result.field_residuals=acceptance.values;
    result.values=context.values;
    result.jacobian_assemblies=context.jacobian_assemblies;
    return result;
}

NonlinearResult NonlinearSystem::solve(const SolverConfig& config,
    const std::vector<double>& initial,const std::vector<PetscInt>& constraints,
    const std::vector<double>& prescribed,const std::function<void(const std::vector<double>&,Vec,Mat)>& assemble,
    const NonlinearAssemblyPhases& phases)
{
    const auto setup_begin=std::chrono::steady_clock::now();
    if(solving_) throw std::runtime_error("NonlinearSystem::solve is not reentrant");
    solving_=true; solve_started_=true;
    struct SolveScope {
        bool& running;
        std::unique_ptr<Workspace>& workspace;
        SolveProgress* profile;
        std::chrono::steady_clock::time_point begin;
        double assembly=0,callback=0,ghost=0,finalize_assembly=0,constraints=0,linear=0,jacobian=0,residual=0;
        bool captured=false;
        bool keep_workspace=false;
        // Capture before the final reaction check, exactly like solver_report.
        // On rejection snapshot the completed evaluations before Context expires.
        void capture(const Context& c) noexcept {
            if(!profile||captured) return;
            captured=true;
            assembly=c.assembly_seconds;
            callback=c.callback_seconds;
            ghost=c.ghost_seconds;
            finalize_assembly=c.assembly_finalize_seconds;
            constraints=c.constraint_seconds;
            jacobian=c.jacobian_seconds;
            residual=c.residual_seconds;
            const auto& d=workspace->diagnostics;
            linear=d.solve_seconds;
            // A PETSc error may skip the post-solve hook.
            if(d.started>d.completed)
                linear+=std::chrono::duration<double>(std::chrono::steady_clock::now()-d.begin).count();
        }
        ~SolveScope() {
            if(workspace) {
                workspace->callbacks.current=nullptr;
                workspace->diagnostics.progress=nullptr;
            }
            // A failure may leave PETSc algorithm/PC state or callback locks.
            // Keep the graph and owned work vectors, rebuild the solver next time.
            if(!keep_workspace) workspace.reset();
            if(profile) {
                const auto wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
                profile->nonlinear(wall,assembly,callback,ghost,finalize_assembly,constraints,linear,jacobian,residual);
            }
            running=false;
        }
    } scope{solving_,workspace_,config.progress&&config.progress->profiling()?config.progress:nullptr,setup_begin};
    if(config.progress) config.progress->stage("nonlinear setup");
    const auto comm=communicator_;
    const auto& l=layout_;
    auto& x=solution_; auto& r=residual_; auto& scratch=scratch_; auto& j=matrix_;
    PetscBool reuse=PETSC_TRUE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_reuse",&reuse,nullptr));
    char pressure_approximation[32]{};
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_schur_approx",pressure_approximation,
        sizeof(pressure_approximation),nullptr));
    const bool physical_pcd=std::strcmp(pressure_approximation,"pcd")==0;
    PetscBool matrix_free_interval_set=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,"-nonlinear_matrix_free_pc_interval",&matrix_free_interval_set));
    const auto options=petsc_options_snapshot();
    int local[]={initial.size()!=l.local_to_global.size()||constraints.size()!=prescribed.size()||
        bool(phases.owned)!=bool(phases.halo)||
        bool(phases.jacobian_action_owned)!=bool(phases.jacobian_action_halo)||
        ((phases.jacobian_action_owned||phases.prepare_jacobian_action)&&!phases.jacobian_action),
        !reuse||!workspace_||!workspace_->reusable||workspace_->options!=options||
        !same_solver_config(workspace_->config,config)||workspace_->constraint_rows!=constraints||
        workspace_->matrix_free!=bool(phases.jacobian_action),
        bool(phases.owned),!phases.owned,bool(phases.after_jacobian),!phases.after_jacobian,
        physical_pcd&&!phases.after_jacobian,bool(phases.jacobian_action),!phases.jacobian_action,
        matrix_free_interval_set&&!phases.jacobian_action,
        bool(phases.jacobian_action_owned),!phases.jacobian_action_owned,
        bool(phases.prepare_jacobian_action),!phases.prepare_jacobian_action,
        bool(phases.residual_and_diagonal)!=bool(pc_diagonal_.get())||
            (pc_diagonal_.get()&&(!phases.jacobian_action||phases.owned||phases.after_jacobian))};
    int global[15]{};
    collective::check(comm,MPI_Allreduce(local,global,15,MPI_INT,MPI_MAX,comm));
    if(global[14]) throw std::runtime_error("Vector Jacobi requires matching diagonal and matrix-free callbacks without split or auxiliary assembly");
    if(global[0]) throw std::runtime_error("Invalid nonlinear state/constraint layout");
    if(global[2]&&global[3]) throw std::runtime_error("Nonlinear assembly phases must agree on every rank");
    if(global[4]&&global[5]) throw std::runtime_error("Auxiliary Jacobian callback must agree on every rank");
    // Root Mat compositions retain their handles across solves. Without a
    // current producer, a retained PCD recipe could silently reuse old physical
    // coefficients, including when the new initial residual is already zero.
    // Standalone algebra callers may still compose static auxiliary operators
    // explicitly; this requirement belongs to the nonlinear update contract.
    if(global[6]) throw std::runtime_error("Physical PCD requires an after_jacobian auxiliary update callback for every nonlinear solve");
    if(global[7]&&global[8]) throw std::runtime_error("Matrix-free action must be supplied on every rank or none");
    const bool mixed_gamg=storage_==Storage::mixed_gamg||storage_==Storage::mixed_gamg_scalar;
    const bool gamg=storage_==Storage::gamg||mixed_gamg;
    if(gamg&&(global[8]||global[5]))
        throw std::runtime_error("gamg requires an exact matrix-free action and near-null-space callback");
    if(global[9]) throw std::runtime_error("-nonlinear_matrix_free_pc_interval requires a matrix-free Jacobian action");
    if(global[10]&&global[11]) throw std::runtime_error("Matrix-free action phases must agree on every rank");
    if(global[12]&&global[13]) throw std::runtime_error("Matrix-free preparation must agree on every rank");
    if(pc_wrapper_&&!phases.jacobian_action)
        throw std::runtime_error("A matrix-free PC wrapper requires a Jacobian action");
    const bool solver_reused=!global[1];
    if(!solver_reused) {
        workspace_.reset();
        workspace_=std::make_unique<Workspace>(comm,l,config,constraints);
        ++solver_generation_;
        workspace_->initialize(comm,l,r.get(),j.get(),bool(phases.jacobian_action),storage_);
        auto& split=workspace_->nest;
        if(split_only_!=(split.mode==5)) throw std::runtime_error("M5 layout selection changed after graph creation");
        if(split_only_) {
            if(!coo_enabled_) throw std::runtime_error("Native MatNest requires -fsi_coo true");
            std::vector<std::uint32_t> permutation;
            split.init_split(j.get(),workspace_->plan,nest_rows_,nest_columns_,coo_values_,constraints,permutation);
            // The physical graph and physical field ordering are immutable
            // even across a rejected step that retires the solver workspace.
            collective::local_stage(comm,"Route FSI element contributions",[&] {
                if(coo_remap_) coo_remap_(permutation);
            });
            coo_remap_={};
            EONSIM_PETSC(PetscObjectReference((PetscObject)split.a()));
            j={};
            *j.put()=split.a();
            EONSIM_PETSC(SNESSetJacobian(workspace_->snes.get(),split.a(),split.p(),jacobian,&workspace_->callbacks));
        }
        if(residual_coo_enabled_) {
            // A failed MatShell action retires the KSP's locked residual too.
            // VecDuplicate preserves its ghost layout, but not the COO plan.
            // Retain preparation only for this persistent target after the old
            // SNES work vectors have been destroyed.
            prepare_residual_coo(r.get(),residual_coo_rows_,residual_coo_vectors_);
            PetscObjectId residual_id=0;
            EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(r.get()),&residual_id));
            residual_coo_vectors_={residual_id};
        }
    }
    auto& workspace=*workspace_;
    auto& snes=workspace.snes;
    auto& acceptance=workspace.acceptance;
    acceptance.reduction_calls=0;
    auto& diagnostics=workspace.diagnostics;
    diagnostics.reset();
    diagnostics.step=phases.step;
    diagnostics.attempt=phases.attempt;
    workspace.adaptive_pc.begin_solve(phases.preconditioner_context);
    const auto schur=workspace.schur,report=workspace.report;
    const bool semantic=workspace.semantic;
    KSP ksp; PC pc;
    EONSIM_PETSC(SNESGetKSP(snes.get(),&ksp)); EONSIM_PETSC(KSPGetPC(ksp,&pc));
    diagnostics.enabled=report||scope.profile;
    diagnostics.progress=config.progress;
    // SNES owns a list of monitors. Append once to the retained workspace
    // and resolve its borrowed observer afresh for each solve.
    if((config.progress||diagnostics.correction_report)&&!diagnostics.monitor_installed) {
        EONSIM_PETSC(SNESMonitorSet(snes.get(),report_iteration,&diagnostics,nullptr));
        if(!report&&!workspace.linear_policy.active())
            EONSIM_PETSC(KSPSetPreSolve(ksp,linear_begin,&diagnostics));
        diagnostics.monitor_installed=true;
    }
    workspace.linear_policy.begin_solve(ksp);
    if(workspace.linear_policy.krylov_predict) {
        // A physical step can still be rejected after a successful SNES solve.
        // Discard predictions on a retry, a gap, or an unnumbered solve.
        auto& policy=workspace.linear_policy;
        int adjacent=phases.attempt==1&&phases.step>1&&policy.stored_step==phases.step-1&&
            policy.previous_time==phases.preconditioner_context;
        policy.previous_time=phases.preconditioner_context;
        int keep=0;
        if(MPI_Allreduce(&adjacent,&keep,1,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS)
            throw std::runtime_error("Krylov history agreement failed");
        if(!keep) policy.invalidate_prediction();
    }
    if(workspace.linear_policy.predict_newton)
        workspace.linear_policy.begin_prediction(comm,phases,prescribed);
    if(solver_reused) {
        SNESLineSearch line_search;
        EONSIM_PETSC(SNESGetLineSearch(snes.get(),&line_search));
        EONSIM_PETSC(SNESLineSearchSetLambda(line_search,workspace.initial_lambda));
    }
    PetscScalar* a;
    EONSIM_PETSC(VecGetArray(x.get(),&a));
    for(PetscInt i=0;i<l.owned;++i) a[i]=initial[i];
    for(std::size_t i=0;i<constraints.size();++i) a[constraints[i]-l.begin]=prescribed[i];
    EONSIM_PETSC(VecRestoreArray(x.get(),&a));
    workspace.operator_state.clear();
    Context context{comm,l,constraints,prescribed,assemble,acceptance,scratch.get(),local_trial_,
        coo_enabled_?&coo_values_:nullptr,residual_coo_enabled_?&residual_coo_rows_:nullptr,
        residual_coo_enabled_?&residual_coo_values_:nullptr,residual_coo_vectors_,
        workspace.operator_state,workspace.direction,{}};
    context.phases=&phases;
    std::optional<NonlinearAssemblyPhases> split_phases;
    if(mixed_gamg) {
        split_phases=phases;
        split_phases->after_jacobian=[&](const auto& state,Mat metric) {
            auto displacement=prepare_mixed_metric(pc,workspace.action_matrix.get(),metric);
            phases.after_jacobian(state,displacement);
        };
        context.phases=&*split_phases;
    }
    context.pc_diagonal=pc_diagonal_.get();
    context.symmetric_pc_constraints=gamg;
    context.progress=config.progress;
    context.adaptive_pc=&workspace.adaptive_pc;
    context.forcing=&workspace.linear_policy;
    if(phases.attempt>1||phases.step<=1) workspace.linear_policy.loose_budget=.001;
    if(split_only_) context.nest=&workspace.nest;
    context.matrix_free=workspace.matrix_free;
    if(!workspace.matrix_free) context.blocked_action=workspace.action_matrix.get();
    context.direction_ghost=workspace.direction_ghost.get();
    context.assembled_pc_interval=workspace.assembled_pc_interval;
    if(workspace.matrix_free) EONSIM_PETSC(SNESSetLagPreconditioner(snes.get(),1));
    struct CallbackScope {
        ActiveContext& callbacks;
        SolveScope& solve;
        CallbackScope(ActiveContext& target,Context& value,SolveScope& scope):callbacks(target),solve(scope) { callbacks.current=&value; }
        ~CallbackScope() { solve.capture(*callbacks.current); callbacks.current=nullptr; }
    } callback_scope{workspace.callbacks,context,scope};
    if(workspace.linear_policy.predict_newton||workspace.linear_policy.krylov_predict) {
        require_prediction_jacobian(comm,snes.get(),j.get(),context.blocked_action,workspace.callbacks,workspace.nest);
        if(!solver_reused) {
            // SNES setup can still install MFFD or change the Jacobian on the shared DM.
            // Bind this solve's solution before setup, as SNESSolve normally does.
            EONSIM_PETSC(SNESSetSolution(snes.get(),x.get()));
            EONSIM_PETSC(SNESSetUp(snes.get()));
            require_prediction_jacobian(comm,snes.get(),j.get(),context.blocked_action,workspace.callbacks,workspace.nest);
        }
    }
    if(workspace.pc_configured&&semantic) context.pc_updates=&workspace.pc_updates;
    const auto solve_begin=std::chrono::steady_clock::now();
    const double setup_seconds=std::chrono::duration<double>(solve_begin-setup_begin).count();
    PetscBool verify_permutation=PETSC_FALSE;
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-verify_operator_permutation",&verify_permutation,nullptr));
    // The collective workspace vote above already invalidates every rank
    // on a changed options snapshot, layout policy, or non-reusable SNES.
    // A retained Schur solver can therefore keep its unanimous policy.
    // Configuration still rechecks eligibility before arming a fresh token.
    if((schur||semantic)&&!solver_reused) {
        PetscBool requested=PETSC_TRUE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_initial_jacobian_reuse",&requested,nullptr));
        const int local=requested&&workspace.reusable&&!verify_permutation;
        int all=0;
        if(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS)
            throw std::runtime_error("Initial Jacobian policy communication failed");
        workspace.allow_initial_reuse=all!=0;
    }
    const bool reuse_initial_jacobian=workspace.allow_initial_reuse;
    const bool initial_jacobian_deferred=(schur||semantic)&&workspace.pc_configured&&reuse_initial_jacobian;
    const bool initial_jacobian_assembled=verify_permutation||((schur||semantic)&&!initial_jacobian_deferred);
    // A retained PC already knows its symbolic blocks. Its numerical update
    // belongs to the first Newton Jacobian callback, after this fresh residual.
    context.evaluate(x.get(),r.get(),initial_jacobian_assembled?j.get():nullptr,true);
    if(verify_permutation) verify_operator_permutation(comm,j.get(),r.get());
    acceptance.measure(r.get(),true);
    EONSIM_PETSC(SNESSetInitialFunction(snes.get(),r.get()));
    const auto schur_begin=std::chrono::steady_clock::now();
    PetscReal initial_norm=0;
    if(schur||semantic) EONSIM_PETSC(VecNorm(r.get(),NORM_2,&initial_norm));
    // An exactly converged initial state must not factor an unused/singular PC.
    if((schur||semantic)&&initial_norm>0) {
        if(config.progress) config.progress->stage("preconditioner setup");
        if(!workspace.pc_configured) {
            // Default options may be inserted while preparing child solvers.
            // A callback's unrelated options change must still invalidate reuse.
            const bool options_unchanged=petsc_options_snapshot()==workspace.options;
            if(schur) configure_schur_solver(comm,ksp,l,j.get());
            else {
                if(workspace.nest.from_coo()) {
                    if(!coo_enabled_) throw std::runtime_error("Native MatNest requires -fsi_coo true");
                    workspace.nest.init_native(j.get(),workspace.plan,nest_rows_,nest_columns_,coo_values_,constraints);
                    workspace.pc_updates.native_block=[&nest=workspace.nest](PcSchurUpdates::Leaf leaf) {
                        return nest.native->get(leaf);
                    };
                }
                if(split_only_) configure_split_fsi(comm,ksp,j.get(),workspace.nest.p(),workspace.plan,workspace.pc_updates);
                else configure_pc_plan(comm,ksp,j.get(),workspace.plan,&workspace.pc_updates);
                if(!split_only_&&workspace.pc_updates.advance&&!workspace.adaptive_pc.enabled)
                    throw std::runtime_error("independent block refresh requires -nonlinear_adaptive_pc true");
                // Interface load elimination can wrap the original FieldSplit PC.
                EONSIM_PETSC(KSPGetPC(ksp,&pc));
                context.user_schur_updates+=static_cast<PetscInt>(workspace.pc_updates.refreshers.size());
            }
            workspace.options=petsc_options_snapshot();
            workspace.reusable=workspace.reusable&&options_unchanged&&
                workspace.options.text.find("_reuse_preconditioner")==std::string::npos;
            workspace.pc_configured=true;
        } else if(semantic&&initial_jacobian_assembled&&!workspace.adaptive_pc.enabled&&!workspace.nest.native) {
            // Native leaves are published together in the Jacobian callback.
            // A pre-solve refresh here would still read the preceding generation.
            context.refresh_user_schur(j.get());
        }
        if(semantic) context.pc_updates=&workspace.pc_updates;
    }
    // Only startup PC configuration needs a tangent before SNESSolve. The
    // first callback may use it once if no intervening evaluation or owner
    // value change occurred; later Newton steps always assemble their own J.
    if(reuse_initial_jacobian&&initial_jacobian_assembled&&initial_norm>0) {
        // Configuring a child PC may insert options or reveal an incompatible
        // reuse policy. Recheck collectively before arming a collective token.
        const int local=workspace.reusable;
        int all=0;
        if(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS)
            throw std::runtime_error("Initial Jacobian configuration communication failed");
        if(all) context.remember_initial_jacobian(x.get(),j.get());
    }
    const double schur_setup_seconds=(schur||semantic)?std::chrono::duration<double>(std::chrono::steady_clock::now()-schur_begin).count():0.;
    if(workspace.action_matrix.get()) {
        // Recipe setup inspects assembled P. Restore the distinct exact action
        // only after all child submatrices have been configured.
        EONSIM_PETSC(KSPSetOperators(ksp,workspace.action_matrix.get(),j.get()));
        EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
        if(workspace.matrix_free) bind_exact_multigrid_action(ksp,workspace.action_matrix.get());
    }
    auto& nest=workspace.nest;
    if(nest.mode&&workspace.pc_configured) {
        if(!nest.root()||nest.startup) {
            PetscObject split=nullptr;
            EONSIM_PETSC(PetscObjectQuery((PetscObject)pc,"EONSimTraceFields",&split));
            if(!split) throw std::runtime_error("FSI MatNest needs the compact trace shell");
            if(!nest.root()) nest.init(j.get(),workspace.plan);
            EONSIM_PETSC(SNESSetJacobian(snes.get(),nest.a(),nest.p(),jacobian,&workspace.callbacks));
            EONSIM_PETSC(KSPSetOperators(ksp,nest.a(),nest.p()));
            EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
        }
        context.nest=&nest;
        if(nest.mode==4&&workspace.adaptive_pc.enabled&&!nest.check) {
            int observe=bool(phases.after_jacobian)||bool(workspace.pc_updates.inspect);
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&observe,1,MPI_INT,MPI_MAX,comm));
            context.defer_root=!observe;
        }
    }
    // A zero initial residual may defer the inner recipe beyond the first
    // solve. Wrap it exactly once, after its final KSPSetFromOptions.
    const bool configure_outer=!workspace.outer_configured&&(!(schur||semantic)||workspace.pc_configured);
    if(pc_wrapper_&&configure_outer) {
        pc_wrapper_(ksp);
        EONSIM_PETSC(KSPGetPC(ksp,&pc));
    }
    if(workspace.linear_policy.deflation_capacity) {
        configure_deflated_fgmres(ksp,workspace.linear_policy.deflation_capacity);
        EONSIM_PETSC(KSPGetPC(ksp,&pc));
    }
    // A stationary first step may defer all FieldSplit setup. Install only
    // after its final KSPSetFromOptions, otherwise it would undo our method.
    if(configure_outer) {
        configure_outer_fgmres(ksp,workspace.verify_true_residual&&!workspace.matrix_free&&
            !diagnostics.postsolve_gate&&!workspace.linear_policy.deflation_capacity,
            workspace.linear_policy.bipn_fields,workspace.linear_policy.base_rtol);
        gpu::configure(ksp,workspace.gpu_options);
        workspace.outer_configured=true;
    }
    if(workspace.matrix_free||(workspace.verify_true_residual&&!diagnostics.postsolve_gate)) {
        // Recipe setup can call KSPSetFromOptions, so wrap only its final
        // configured convergence test and retain the wrapper on session reuse.
        decltype(KrylovConvergence::original) current=nullptr;
        EONSIM_PETSC(KSPGetConvergenceTest(ksp,&current,nullptr,nullptr));
        if(current!=guarded_krylov_convergence) {
            // Transfer without destroying the original context; KSP owns the
            // wrapper and calls its original destructor exactly once.
            auto guarded=std::make_unique<KrylovConvergence>();
            guarded->callbacks=&workspace.callbacks;
            guarded->verify_residual=workspace.verify_true_residual;
            guarded->rhs_gate=!diagnostics.protocol_hash.empty()||workspace.linear_policy.krylov_predict||workspace.linear_policy.inexact;
            EONSIM_PETSC(KSPGetAndClearConvergenceTest(ksp,&guarded->original,
                &guarded->original_context,&guarded->original_destroy));
            EONSIM_PETSC(KSPSetConvergenceTest(ksp,guarded_krylov_convergence,guarded.get(),
                destroy_krylov_convergence));
            guarded.release();
        }
    }
    if(config.progress) config.progress->stage("nonlinear solve");
    auto error=traced_solve(snes.get(),ksp,x.get());
    PetscInt pc_rebuild_retries=0,prior_nonlinear_iterations=0,prior_linear_iterations=0;
    if(workspace.adaptive_pc.enabled) {
        SNESConvergedReason first_reason; KSPConvergedReason first_linear_reason; PCFailedReason first_pc_failure;
        EONSIM_PETSC(SNESGetConvergedReason(snes.get(),&first_reason));
        EONSIM_PETSC(KSPGetConvergedReason(ksp,&first_linear_reason));
        EONSIM_PETSC(PCGetFailedReason(pc,&first_pc_failure));
        const int local_retry=!error&&context.error.empty()&&workspace.adaptive_pc.failed_reuse&&
            first_reason==SNES_DIVERGED_LINEAR_SOLVE&&first_linear_reason==KSP_DIVERGED_ITS&&
            first_pc_failure==PC_NOERROR&&!diagnostics.collective_pc_failure;
        int retry=0; MPI_Allreduce(&local_retry,&retry,1,MPI_INT,MPI_MIN,comm);
        if(retry) {
            // The unsuccessful linear correction was never committed to the
            // Newton iterate. Keep the original physical acceptance baseline,
            // evaluate that last accepted iterate afresh, and retry once with
            // a rebuilt PC. No tolerance, iteration budget or state is relaxed.
            EONSIM_PETSC(SNESGetIterationNumber(snes.get(),&prior_nonlinear_iterations));
            EONSIM_PETSC(SNESGetLinearSolveIterations(snes.get(),&prior_linear_iterations));
            PetscInt prior_function_evaluations=0;
            EONSIM_PETSC(SNESGetNumberFunctionEvals(snes.get(),&prior_function_evaluations));
            struct RetryBudget {
                SNES solver;
                PetscReal absolute=0,relative=0,step=0;
                PetscInt iterations=0,functions=0;
                bool active=false;
                ~RetryBudget() {
                    // Restore even if a callback throws; a successful session
                    // is retained for the next time step with its original limits.
                    if(active) (void)SNESSetTolerances(solver,absolute,relative,step,iterations,functions);
                }
            } budget{snes.get()};
            // Query the effective values, including -snes_max_it/max_funcs.
            // SNESSolve resets both counters, so only the unspent allowances
            // belong to this retry. The function count is PETSc's, excluding
            // the explicit initial/final physical checks as before. A negative
            // function limit means unlimited.
            EONSIM_PETSC(SNESGetTolerances(snes.get(),&budget.absolute,&budget.relative,
                &budget.step,&budget.iterations,&budget.functions));
            const PetscInt remaining_iterations=std::max(PetscInt{0},budget.iterations-prior_nonlinear_iterations);
            const PetscInt remaining_functions=budget.functions<0?budget.functions:
                std::max(PetscInt{0},budget.functions-prior_function_evaluations);
            budget.active=true;
            EONSIM_PETSC(SNESSetTolerances(snes.get(),budget.absolute,budget.relative,budget.step,
                remaining_iterations,remaining_functions));
            workspace.adaptive_pc.force=true; workspace.adaptive_pc.ready=false;
            workspace.adaptive_pc.failed_reuse=false;
            EONSIM_PETSC(SNESSetLagPreconditioner(snes.get(),1));
            EONSIM_PETSC(KSPSetReusePreconditioner(ksp,PETSC_FALSE));
            context.evaluate(x.get(),r.get(),nullptr,true);
            EONSIM_PETSC(SNESSetInitialFunction(snes.get(),r.get()));
            EONSIM_PETSC(PetscPrintf(comm,"pc_rebuild_retry previous_ksp_reason=%d retained_acceptance=1"
                " newton_used=%" PetscInt_FMT " newton_remaining=%" PetscInt_FMT
                " snes_functions_used=%" PetscInt_FMT " snes_functions_remaining=%" PetscInt_FMT "\n",
                static_cast<int>(first_linear_reason),prior_nonlinear_iterations,remaining_iterations,
                prior_function_evaluations,remaining_functions));
            ++pc_rebuild_retries;
            ++diagnostics.pc_attempt;
            workspace.linear_policy.invalidate_prediction();
            workspace.linear_policy.reset_forcing(ksp);
            error=traced_solve(snes.get(),ksp,x.get());
            EONSIM_PETSC(SNESSetTolerances(snes.get(),budget.absolute,budget.relative,budget.step,
                budget.iterations,budget.functions));
            budget.active=false;
        }
    }
    const auto finalize_begin=std::chrono::steady_clock::now();
    scope.capture(context);
    if(config.progress) config.progress->stage("nonlinear acceptance");
    const double solve_seconds=std::chrono::duration<double>(finalize_begin-solve_begin).count();
    const double assembly_seconds=context.assembly_seconds,ghost_seconds=context.ghost_seconds;
    // Freeze before final physical acceptance/reaction assembly, matching existing assembly timers.
    const double callback_seconds=context.callback_seconds,failure_sync_seconds=context.failure_sync_seconds;
    const double assembly_finalize_seconds=context.assembly_finalize_seconds,constraint_seconds=context.constraint_seconds;
    if(diagnostics.lu_rejected&&!error) throw std::runtime_error(diagnostics.policy_error);
    if(!context.action_error.empty()) { context.error=context.action_error; context.recoverable=false; }
    if(!diagnostics.policy_error.empty()&&context.error.empty()) {
        context.error=diagnostics.policy_error; context.recoverable=false;
    }
    if((error||!context.action_error.empty())&&(!context.error.empty()||workspace.gpu_options.enabled)) {
        // SNESComputeJacobian/Function can return from a failing callback before
        // VecLockReadPop (PETSc 3.23.7). A MatShell or CUDA error can return
        // from KSPSolve_Private before it pops the read lock on its RHS, which
        // is our persistent residual. Retire both affected Vecs rather than
        // editing PETSc's lock stack. Normally the deferred action error above
        // exits through KSP convergence and leaves no locks, but an independent
        // PETSc error may still return early. SNES/KSP retain old references until
        // normal workspace destruction; the next solve overwrites owned data,
        // updates ghosts and prepares the replacement residual's COO plan.
        PetscOwner<Vec,VecDestroy> fresh_trial,fresh_residual;
        EONSIM_PETSC(VecDuplicate(x.get(),fresh_trial.put()));
        const bool retire_rhs=context.matrix_free||workspace.gpu_options.enabled||!diagnostics.policy_error.empty();
        if(retire_rhs) EONSIM_PETSC(VecDuplicate(r.get(),fresh_residual.put()));
        std::swap(*x.put(),*fresh_trial.put());
        if(retire_rhs) std::swap(*r.put(),*fresh_residual.put());
        if(!context.error.empty()) {
            if(context.recoverable) throw StepRejected(context.error);
            throw std::runtime_error(context.error);
        }
    }
    SNESConvergedReason reason; EONSIM_PETSC(SNESGetConvergedReason(snes.get(),&reason));
    KSPConvergedReason linear_reason; EONSIM_PETSC(KSPGetConvergedReason(ksp,&linear_reason));
    if(diagnostics.collective_pc_failure||
       ((error||reason<=0)&&(linear_reason<0||reason==SNES_DIVERGED_LINEAR_SOLVE))) {
        PCFailedReason local_failure; EONSIM_PETSC(PCGetFailedReason(pc,&local_failure));
        int rank; MPI_Comm_rank(comm,&rank);
        const auto tree=local_solver_report(ksp,rank);
        // Failure diagnostics are rank-local: never add a collective or force PC setup.
        std::cerr<<tree<<std::flush;
        throw std::runtime_error("Linear solver failure: phase=linear_solve rank="+std::to_string(rank)+
            " petsc_error="+std::to_string(error)+" snes_reason="+std::to_string(reason)+
            " ksp_reason="+std::to_string(linear_reason)+" pc_reason="+std::to_string(local_failure)+
            " collective_pc_failure="+std::to_string(diagnostics.collective_pc_failure)+"\n"+tree);
    }
    EONSIM_PETSC(error);
    if(reason==SNES_DIVERGED_INNER||reason==SNES_CONVERGED_ITERATING)
        throw std::runtime_error("SNES solver failure: reason="+std::to_string(reason));
    if(reason<0) throw StepRejected("SNES did not converge: reason="+std::to_string(reason)+
        " ("+SNESConvergedReasons[reason]+")"+(context.error.empty()?"":": "+context.error));
    // Initial PC setup can invalidate old directions during the solve.
    // Associate the newly verified corrections with this completed step.
    if(workspace.linear_policy.krylov_predict) workspace.linear_policy.stored_step=phases.step;
    NonlinearResult result;
    result.domain_rejections=context.domain_rejections;
    result.solver_reused=solver_reused; result.solver_generation=solver_generation_;
    result.jacobian_assemblies=context.jacobian_assemblies;
    result.diagonal_updates=context.diagonal_updates;
    result.jacobian_callbacks=context.jacobian_callbacks;
    result.initial_jacobian_assemblies=initial_jacobian_assembled?1:0;
    result.initial_jacobian_reuses=context.initial_jacobian_reuses;
    result.user_schur_updates=context.user_schur_updates;
    result.pc_refreshes=workspace.adaptive_pc.rebuilds;
    result.pc_reuses=workspace.adaptive_pc.reuses;
    result.pc_rebuild_retries=pc_rebuild_retries;
    result.pc_drift_refreshes=workspace.adaptive_pc.drift_rebuilds;
    result.pc_age_refreshes=workspace.adaptive_pc.age_rebuilds;
    result.pc_iteration_refreshes=workspace.adaptive_pc.iteration_rebuilds;
    result.pc_context_refreshes=workspace.adaptive_pc.context_rebuilds;
    result.pc_matrix_probes=workspace.adaptive_pc.matrix_probes;
    result.pc_deferred_probes=workspace.adaptive_pc.deferred_probes;
    result.pc_monitor_seconds=workspace.adaptive_pc.monitor_seconds;
    result.initial_jacobian_deferred=initial_jacobian_deferred;
    result.matrix_free_actions=context.matrix_free_actions;
    result.assembled_pc_reuses=context.assembled_pc_reuses;
    result.matrix_free_seconds=context.matrix_free_seconds;
    result.matrix_free_preparations=context.matrix_free_preparations;
    result.matrix_free_overlapped_actions=context.matrix_free_overlapped_actions;
    result.matrix_free_overlap_seconds=context.matrix_free_overlap_seconds;
    result.matrix_free_ghost_seconds=context.matrix_free_ghost_seconds;
    result.true_residual_checks=context.true_residual_checks;
    result.true_residual_rejections=context.true_residual_rejections;
    result.true_residual_seconds=context.true_residual_seconds;
    if(workspace.linear_policy.strategy&&workspace.linear_policy.forcing_solves&&
       workspace.linear_policy.requested_rtol>workspace.linear_policy.base_rtol)
        throw StepRejected("Missing strict terminal Newton correction");
    if(workspace.pc_updates.split_statistics) {
        workspace.pc_updates.split_statistics();
        auto* op=NestProduct::find(workspace.nest.a());
        auto& traffic=op->traffic;
        double t[]={op->single_seconds,op->batch_seconds,op->refresh_seconds,op->wait_seconds,double(op->refreshes),
                    traffic.local,traffic.remote,traffic.wait};
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,t,8,MPI_DOUBLE,MPI_MAX,comm));
        unsigned long long bytes[]={traffic.skipped*sizeof(PetscScalar),traffic.shared*sizeof(PetscScalar),0,0,0,0};
        for(const auto& p:op->panels) bytes[5]+=p.col.size()*sizeof(PetscInt);
        for(auto& block:op->blocks) {
            bytes[2]+=block.compact_bytes();
            bytes[3]+=block.nnz*sizeof(PetscInt);
            if(block.compact_index_bits()==16) ++bytes[4];
        }
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,bytes,6,MPI_UNSIGNED_LONG_LONG,MPI_SUM,comm));
        EONSIM_PETSC(PetscPrintf(comm,
            "nest_traffic compact=%d calls=%llu local_max=%.12g remote_max=%.12g wait_max=%.12g skipped_bytes=%llu shared_bytes=%llu compact_index_bytes=%llu scalar_index_bytes=%llu narrow_sides=%llu retained_index_bytes=%llu\n",
            int(op->compact),static_cast<unsigned long long>(traffic.calls),t[5],t[6],t[7],
            bytes[0],bytes[1],bytes[2],bytes[3],bytes[4],bytes[5]));
        traffic={};
        EONSIM_PETSC(PetscPrintf(comm,
            "nest_cost aggregation=max_rank spmv=%.12g spmm=%.12g cache=%.12g wait=%.12g refreshes=%.0f single=%llu batch=%llu halos=%llu\n",
            t[0],t[1],t[2],t[3],t[4],static_cast<unsigned long long>(op->single),
            static_cast<unsigned long long>(op->batch),static_cast<unsigned long long>(op->exchanges)));
        op->single_seconds=op->batch_seconds=op->refresh_seconds=op->wait_seconds=0;
        op->refreshes=0;
    }
    workspace.linear_policy.finish_cost(comm,context.assembly_seconds,context.refresh_seconds);
    result.inexact_linear_solves=workspace.linear_policy.forcing_solves;
    result.recycle_projections=workspace.linear_policy.projections;
    result.recycle_vectors=static_cast<PetscInt>(workspace.linear_policy.basis.size());
    if(workspace.linear_policy.krylov_predict)
        for(const auto& slot:workspace.linear_policy.recent) if(slot.updated) result.recycle_vectors+=slot.count;
    result.recycle_dot_batches=workspace.linear_policy.dot_batches;
    result.recycle_dot_products=workspace.linear_policy.dot_products;
    result.recycle_vector_creations=workspace.linear_policy.vector_creations;
    result.recycle_seconds=workspace.linear_policy.seconds;
    if(diagnostics.correction_report) {
        double t[]={result.recycle_seconds,context.refresh_seconds,context.true_residual_seconds};
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,t,3,MPI_DOUBLE,MPI_MAX,comm));
        EONSIM_PETSC(PetscPrintf(comm,"correction_cost aggregation=max_rank history=%.12g pc_refresh=%.12g gate=%.12g\n",
            t[0],t[1],t[2]));
    }
    DeflatedFgmresStats deflated;
    if(query_deflated_fgmres_stats(pc,deflated)) {
        result.deflation_vectors=deflated.vectors;
        result.deflation_projections=deflated.projections;
        result.deflation_applications=deflated.projected_applications;
        result.deflation_spectral_updates=deflated.spectral_updates;
        result.deflation_operator_actions=deflated.operator_actions;
    }
    // Always assemble once afresh after SNESSolve. Save the unprojected owned
    // and ghost reactions before replacing constraint rows for acceptance.
    // Both outputs now describe this same evaluation, without a second kernel
    // pass or a repeated ghost update of the unchanged solution vector.
    context.evaluate(x.get(),r.get(),nullptr,false);
    local_values(r.get(),result.raw_residual);
    context.apply_constraints(r.get(),nullptr);
    EONSIM_PETSC(VecNorm(r.get(),NORM_2,&result.residual_norm));
    if(!std::isfinite(result.residual_norm)) throw std::runtime_error("Nonfinite nonlinear residual");
    acceptance.measure(r.get());
    if(report||(!config.table_interval&&!config.fields.empty())||!acceptance.passes()) acceptance.report(std::cout);
    if(config.progress&&config.progress->file()) acceptance.report(*config.progress->file());
    if(!acceptance.passes()) {
        const auto& failed=*std::find_if(acceptance.values.begin(),acceptance.values.end(),[](const auto& f){return !accepted(f);});
        throw StepRejected("Field acceptance failed: "+failed.name+" (SNES reason="+std::to_string(reason)+")");
    }
    result.field_residuals=acceptance.values;
    result.values=context.values;
    EONSIM_PETSC(SNESGetIterationNumber(snes.get(),&result.iterations));
    EONSIM_PETSC(SNESGetLinearSolveIterations(snes.get(),&result.linear_iterations));
    result.iterations+=prior_nonlinear_iterations;
    result.linear_iterations+=prior_linear_iterations+diagnostics.correction_iterations;
    const double finalize_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-finalize_begin).count();
    if(report) {
        EONSIM_PETSC(PetscPrintf(comm,
            "nonlinear_communication overlap=%d fused_reductions=%d ghost_exchanges=%" PetscInt_FMT
            " field_reduction_calls=%" PetscInt_FMT " rank0_overlap_seconds=%.17g\n",
            int(bool(phases.owned)),int(acceptance.fused_reductions),context.ghost_exchanges,
            acceptance.reduction_calls,context.ghost_overlap_seconds));
        MatInfo info{};
        if(split_only_) info=workspace.nest.top.aggregate;
        else if(!pc_diagonal_.get()) EONSIM_PETSC(MatGetInfo(j.get(),MAT_GLOBAL_SUM,&info));
        PetscLogDouble memory=0; EONSIM_PETSC(PetscMemoryGetCurrentUsage(&memory));
        double system_peak=memory;
#if defined(__linux__)
        struct rusage usage{};
        if(getrusage(RUSAGE_SELF,&usage)!=0) throw std::runtime_error("Cannot read peak RSS");
        // Linux's getrusage high-water counter and PETSc's /proc current RSS
        // estimate are sampled differently. A newly observed current value is
        // also a lower bound on peak usage, even before ru_maxrss catches up.
        system_peak=1024.0*usage.ru_maxrss;
#endif
        const double peak=std::max(double(memory),system_peak);
        double local[]={solve_seconds,assembly_seconds,ghost_seconds,memory,peak,setup_seconds,
            schur_setup_seconds,diagnostics.solve_seconds,diagnostics.diagnostic_seconds,finalize_seconds,
            callback_seconds,failure_sync_seconds,assembly_finalize_seconds,constraint_seconds},maxima[14]{};
        MPI_Allreduce(local,maxima,14,MPI_DOUBLE,MPI_MAX,comm);
        const double local_memory[]{memory,peak}; double memory_totals[2]{};
        MPI_Allreduce(local_memory,memory_totals,2,MPI_DOUBLE,MPI_SUM,comm);
        const double memory_sum=memory_totals[0],peak_sum=memory_totals[1];
        int rank,ranks; MPI_Comm_rank(comm,&rank); MPI_Comm_size(comm,&ranks);
        KSPType kt; EONSIM_PETSC(KSPGetType(ksp,&kt));
        PCType type; EONSIM_PETSC(PCGetType(pc,&type));
        std::ostringstream effective;
        if(workspace.linear_policy.krylov_predict)
            effective<<" krylov_predict=1 krylov_history="<<workspace.linear_policy.prediction_depth;
        if(gamg) {
            PetscInt levels=0,modes=0,block_size=0;
            MatNullSpace space=nullptr;
            Mat metric=j.get();
            PC elastic=pc;
            if(mixed_gamg) {
                metric=nullptr;
                if(result.linear_iterations>0) {
                    auto parts=mixed_solvers(pc);
                    EONSIM_PETSC(KSPGetPC(parts[0],&elastic));
                    EONSIM_PETSC(KSPGetOperators(parts[0],nullptr,&metric));
                }
                effective<<" pressure_mass="<<int(metric!=nullptr);
            }
            if(result.linear_iterations>0) EONSIM_PETSC(PCMGGetLevels(elastic,&levels));
            if(metric) {
                EONSIM_PETSC(MatGetNearNullSpace(metric,&space));
                if(space) EONSIM_PETSC(MatNullSpaceGetVecs(space,nullptr,&modes,nullptr));
                EONSIM_PETSC(MatGetBlockSize(metric,&block_size));
            }
            effective<<" gamg_levels="<<levels<<" gamg_modes="<<modes<<" gamg_block_size="<<block_size;
        }
        if(pc_diagonal_.get()) effective<<" diagonal_entries="<<l.global<<" diagonal_updates="<<result.diagonal_updates;
        if(workspace.linear_policy.batched_prediction) effective<<" krylov_batched=1";
        if(workspace.linear_policy.spmm_prediction)
            effective<<" krylov_spmm=1 krylov_spmm_calls="<<workspace.linear_policy.spmm_calls
                     <<" krylov_spmm_fallbacks="<<workspace.linear_policy.spmm_fallbacks;
        if(workspace.linear_policy.accel) {
            effective<<" fsi_accel="<<workspace.linear_policy.accel;
            for(int w=0;w<6;++w) effective<<" fused_h"<<w+1<<"="<<workspace.linear_policy.history_calls[w];
        }
        if(workspace.linear_policy.bipn_history)
            effective<<" bipn_history="<<workspace.linear_policy.bipn_history
                     <<" bipn_extensions="<<workspace.linear_policy.bipn_extensions
                     <<" bipn_columns="<<workspace.linear_policy.bipn_columns
                     <<" fused_h7="<<workspace.linear_policy.history_calls[6]
                     <<" fused_h8="<<workspace.linear_policy.history_calls[7];
        if(workspace.linear_policy.gram_prediction)
            effective<<" krylov_gram_batches="<<workspace.linear_policy.gram_batches
                     <<" krylov_gram_fallbacks="<<workspace.linear_policy.gram_fallbacks;
        if(workspace.linear_policy.prediction_ordinals!=2)
            effective<<" krylov_ordinals="<<workspace.linear_policy.prediction_ordinals;
        if(workspace.adaptive_pc.retain_history) effective<<" krylov_retain_on_refresh=1";
        if(workspace.linear_policy.predict_newton)
            effective<<std::setprecision(17)<<" predict_newton="<<workspace.linear_policy.predict_newton
                <<" predict_rhs_norm="<<workspace.linear_policy.prediction_rhs
                <<" predict_candidate_norm="<<workspace.linear_policy.prediction_residual;
        if(!diagnostics.protocol_hash.empty()) {
            PetscReal absolute,relative,stol,lambda;
            PetscInt max_it;
            SNESLineSearch search;
            SNESLineSearchType ls_type=nullptr;
            EONSIM_PETSC(SNESGetTolerances(snes.get(),&absolute,&relative,&stol,&max_it,nullptr));
            EONSIM_PETSC(SNESGetLineSearch(snes.get(),&search));
            EONSIM_PETSC(SNESLineSearchGetType(search,&ls_type));
            EONSIM_PETSC(SNESLineSearchGetLambda(search,&lambda));
            effective<<std::setprecision(17)<<" protocol_hash="<<diagnostics.protocol_hash
                <<" step="<<diagnostics.step<<" attempt="<<diagnostics.attempt
                <<" snes_atol="<<absolute<<" snes_rtol="<<relative<<" snes_stol="<<stol
                <<" snes_max_it="<<max_it<<" linesearch="<<(ls_type?ls_type:"unset")
                <<" final_lambda="<<lambda;
            if(diagnostics.capture_only) effective<<" identity_mode=capture";
        }
        const auto precision=std::cout.precision();
        if(rank==0&&config.table_interval) std::cout.precision(std::numeric_limits<double>::max_digits10);
        const auto write_report=[&](std::ostream& out) {
            out << "solver_report ranks=" << ranks << " dofs=" << l.global << " nnz=" << static_cast<PetscInt64>(info.nz_used)
            << " nnz_allocated=" << info.nz_allocated << " nnz_unneeded=" << info.nz_unneeded
            << " matrix_mallocs=" << info.mallocs << effective.str()
            << " solver_reused=" << result.solver_reused << " solver_generation=" << result.solver_generation
            << " jacobian_assemblies=" << result.jacobian_assemblies << " jacobian_callbacks=" << result.jacobian_callbacks
            << " initial_jacobian_assemblies=" << result.initial_jacobian_assemblies
            << " initial_jacobian_reuses=" << result.initial_jacobian_reuses
            << " initial_jacobian_deferred=" << result.initial_jacobian_deferred
            << " user_schur_updates=" << result.user_schur_updates
            << " matrix_free=" << workspace.matrix_free << " matrix_free_actions=" << result.matrix_free_actions
            << " assembled_pc_reuses=" << result.assembled_pc_reuses
            << " matrix_free_seconds_rank0=" << result.matrix_free_seconds
            << " matrix_free_preparations=" << result.matrix_free_preparations
            << " matrix_free_overlapped_actions=" << result.matrix_free_overlapped_actions
            << " matrix_free_overlap_seconds_rank0=" << result.matrix_free_overlap_seconds
            << " matrix_free_ghost_seconds_rank0=" << result.matrix_free_ghost_seconds
            << " true_residual_checks=" << result.true_residual_checks
            << " true_residual_rejections=" << result.true_residual_rejections
            << " true_residual_seconds_rank0=" << result.true_residual_seconds
            << " inexact_linear_solves=" << result.inexact_linear_solves
            << " recycle_projections=" << result.recycle_projections
            << " recycle_vectors=" << result.recycle_vectors
            << " recycle_dot_batches=" << result.recycle_dot_batches << " recycle_dot_products=" << result.recycle_dot_products
            << " recycle_vector_creations=" << result.recycle_vector_creations
            << " recycle_seconds_rank0=" << result.recycle_seconds
            << " deflation_vectors=" << result.deflation_vectors
            << " deflation_projections=" << result.deflation_projections
            << " deflation_applications=" << result.deflation_applications
            << " deflation_spectral_updates=" << result.deflation_spectral_updates
            << " deflation_operator_actions=" << result.deflation_operator_actions
            << " lu_reuse=" << workspace.adaptive_pc.lu_reuse
            << " pc_refreshes=" << result.pc_refreshes << " pc_reuses=" << result.pc_reuses
            << " pc_rebuild_retries=" << result.pc_rebuild_retries
            << " pc_drift_refreshes=" << result.pc_drift_refreshes << " pc_age_refreshes=" << result.pc_age_refreshes
            << " pc_iteration_refreshes=" << result.pc_iteration_refreshes << " pc_context_refreshes=" << result.pc_context_refreshes
            << " pc_matrix_probes=" << result.pc_matrix_probes << " pc_deferred_probes=" << result.pc_deferred_probes
            << " pc_monitor_seconds_rank0=" << result.pc_monitor_seconds
            << " ksp=" << kt << " pc=" << type << " linear_iterations=" << result.linear_iterations
            << " snes_reason=" << reason << " ksp_reason=" << linear_reason << " domain_rejections=" << result.domain_rejections
            << " solve_seconds=" << maxima[0] << " assembly_seconds=" << maxima[1] << " ghost_seconds=" << maxima[2]
            << " setup_seconds=" << maxima[5] << " schur_setup_seconds=" << maxima[6]
            << " linear_seconds=" << maxima[7] << " linear_diagnostic_seconds=" << maxima[8]
            << " callback_seconds=" << maxima[10] << " failure_sync_seconds=" << maxima[11]
            << " assembly_finalize_seconds=" << maxima[12] << " constraint_seconds=" << maxima[13]
            << " finalize_seconds=" << maxima[9] << " linear_started=" << diagnostics.started
            << " linear_completed=" << diagnostics.completed
            << " rss_max_bytes=" << maxima[3] << " rss_sum_bytes=" << memory_sum
            << " peak_rss_max_bytes=" << maxima[4] << " peak_rss_sum_bytes=" << peak_sum << '\n';
        };
        if(rank==0) write_report(std::cout);
        if(config.progress&&config.progress->file()) write_report(*config.progress->file());
        if(rank==0&&config.table_interval) std::cout.precision(precision);
        char processor[MPI_MAX_PROCESSOR_NAME+1]{}; int processor_length=0;
        MPI_Get_processor_name(processor,&processor_length);
        for(int i=0;i<processor_length;++i)
            if(processor[i]==' '||processor[i]=='\t'||processor[i]=='\n') processor[i]='_';
        if(workspace.rank_report) EONSIM_PETSC(PetscSynchronizedPrintf(comm,
            "solver_rank_report rank=%d owned=%" PetscInt_FMT " ghosts=%zu jacobian_assemblies=%" PetscInt_FMT
            " jacobian_callbacks=%" PetscInt_FMT " initial_jacobian_assemblies=%" PetscInt_FMT
            " initial_jacobian_reuses=%" PetscInt_FMT " initial_jacobian_deferred=%d user_schur_updates=%" PetscInt_FMT
            " callback_seconds=%.17g failure_sync_seconds=%.17g ghost_seconds=%.17g assembly_seconds=%.17g"
            " assembly_finalize_seconds=%.17g constraint_seconds=%.17g linear_seconds=%.17g"
            " host=%s rss_bytes=%.17g peak_rss_bytes=%.17g system_peak_rss_bytes=%.17g\n",
            rank,l.owned,l.local_to_global.size()-static_cast<std::size_t>(l.owned),
            result.jacobian_assemblies,result.jacobian_callbacks,result.initial_jacobian_assemblies,
            result.initial_jacobian_reuses,static_cast<int>(result.initial_jacobian_deferred),result.user_schur_updates,
            callback_seconds,failure_sync_seconds,ghost_seconds,assembly_seconds,
            assembly_finalize_seconds,constraint_seconds,diagnostics.solve_seconds,processor,memory,peak,system_peak));
        const auto tree=local_solver_report(ksp,rank);
        EONSIM_PETSC(PetscSynchronizedPrintf(comm,"%s",tree.c_str()));
        EONSIM_PETSC(PetscSynchronizedFlush(comm,PETSC_STDOUT));
    }
    // Destruction is collective too: local options may disable retention on
    // only one rank, even though the successful numerical solve was identical.
    const int keep=reuse&&workspace.reusable;
    int keep_global=0;
    MPI_Allreduce(&keep,&keep_global,1,MPI_INT,MPI_MIN,comm);
    scope.keep_workspace=keep_global;
    return result;
}
}
