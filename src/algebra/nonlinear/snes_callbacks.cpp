#include "../linear/linear_policy.hpp"
#include "snes_callbacks.hpp"
#include "fsi_nest.hpp"
#include "../linear/block_operator.hpp"
#include "../../core/collective_stage.hpp"
#include "../preconditioner/adaptive_pc.hpp"
#include "eonsim/pc_plan.hpp"
#include "eonsim/solve_progress.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <chrono>
#include <limits>
#include <stdexcept>

namespace eonsim::nonlinear_detail {
void local_values(Vec x,std::vector<double>& values)
{
    EONSIM_PETSC(VecGhostUpdateBegin(x,INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecGhostUpdateEnd(x,INSERT_VALUES,SCATTER_FORWARD));
    Vec local; const PetscScalar* a; PetscInt n;
    EONSIM_PETSC(VecGhostGetLocalForm(x,&local));
    EONSIM_PETSC(VecGetLocalSize(local,&n));
    EONSIM_PETSC(VecGetArrayRead(local,&a));
    if(n) values.assign(a,a+n);
    else values.clear();
    EONSIM_PETSC(VecRestoreArrayRead(local,&a));
    EONSIM_PETSC(VecGhostRestoreLocalForm(x,&local));
}

void prepare_residual_coo(Vec vector,const std::vector<PetscInt>& rows,
                          std::vector<PetscObjectId>& prepared)
{
    PetscObjectId id=0;
    EONSIM_PETSC(PetscObjectGetId(reinterpret_cast<PetscObject>(vector),&id));
    if(std::find(prepared.begin(),prepared.end(),id)!=prepared.end()) return;
    EONSIM_PETSC(VecSetOption(vector,VEC_IGNORE_NEGATIVE_INDICES,PETSC_TRUE));
    EONSIM_PETSC(VecSetPreallocationCOO(vector,static_cast<PetscCount>(rows.size()),rows.data()));
    // IDs cannot dangle and do not keep SNES work vectors alive. Every rank
    // sees the same sequence of callback-vector roles, even with no local COO.
    prepared.push_back(id);
}

void Context::remember_initial_jacobian(Vec x,Mat j) {
    // The already synchronized trial buffer is the snapshot. Any later
    // physical evaluation invalidates this one-use entry before changing it.
    initial_trial=x; initial_jacobian=j;
}

bool Context::consume_initial_jacobian(Vec x,Mat j) {
    if(!initial_jacobian) return false;
    int same=x==initial_trial&&j==initial_jacobian,all=0;
    initial_trial=nullptr; initial_jacobian=nullptr;
    if(same) {
        const PetscScalar* trial;
        EONSIM_PETSC(VecGetArrayRead(x,&trial));
        same=std::equal(values.begin(),values.begin()+layout.owned,trial);
        EONSIM_PETSC(VecRestoreArrayRead(x,&trial));
    }
    // A change on any owner invalidates every rank, including an empty
    // owner. No private PETSc state API or full-vector copy is required.
    if(MPI_Allreduce(&same,&all,1,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Initial Jacobian reuse communication failed");
    if(all) ++initial_jacobian_reuses;
    return all!=0;
}

void Context::refresh_user_schur(Mat j) {
    if(!pc_updates) return;
    pc_updates->refresh(j);
    user_schur_updates+=static_cast<PetscInt>(pc_updates->refreshers.size());
}

void Context::prepare_preconditioner(SNES snes,Mat j,bool user_current) {
    const auto start=MPI_Wtime();
    if(progress) progress->stage("preconditioner setup");
    bool refresh=true;
    if(adaptive_pc&&adaptive_pc->enabled) {
        // A rejected trial cannot authorize retaining its prior factors.
        if(domain_rejections) adaptive_pc->force=true;
        if(nest&&nest->mode!=5&&!nest->aij_current) {
            refresh=adaptive_pc->decide(j,[&] {
                EONSIM_PETSC(MatSetValuesCOO(j,coo_values->data(),INSERT_VALUES));
                apply_constraints(nullptr,j);
                nest->aij_current=true;
            });
        } else refresh=adaptive_pc->decide(j);
        EONSIM_PETSC(SNESSetLagPreconditioner(snes,refresh?1:-1));
    }
    if(nest&&nest->mode!=5) nest->refresh(refresh,user_current);
    if(refresh&&!user_current) refresh_user_schur(j);
    if(pc_updates&&pc_updates->advance) pc_updates->advance(j,refresh);
    if(pc_updates&&pc_updates->advance_split) pc_updates->advance_split(refresh,user_current);
    if(pc_updates&&pc_updates->inspect) pc_updates->inspect(j);
    if(nest) nest->record(refresh);
    refresh_seconds+=MPI_Wtime()-start;
}

void Context::apply_constraints(Vec r,Mat j) {
    if(!acceptance.has_constraints) return;
    // Only owned rows are replaced. A Jacobian-only callback has no
    // residual consumer, but its matrix still needs the constraint rows.
    if(r&&!constraints.empty()) {
        PetscScalar* entries;
        EONSIM_PETSC(VecGetArray(r,&entries));
        for(std::size_t i=0;i<constraints.size();++i) {
            const auto row=constraints[i]-layout.begin;
            entries[row]=values[row]-prescribed[i];
        }
        EONSIM_PETSC(VecRestoreArray(r,&entries));
    }
    if(j&&pc_diagonal) {
        PetscScalar* entries;
        EONSIM_PETSC(VecGetArray(pc_diagonal,&entries));
        for(auto row:constraints) entries[row-layout.begin]=1.;
        EONSIM_PETSC(VecRestoreArray(pc_diagonal,&entries));
    } else if(j&&symmetric_pc_constraints) {
        // Only the preconditioner is modified here. The exact shell keeps
        // the physical columns and replaces the essential rows as usual.
        EONSIM_PETSC(MatZeroRowsColumns(j,constraints.size(),constraints.data(),1.,nullptr,nullptr));
    } else if(j) EONSIM_PETSC(MatZeroRows(j,constraints.size(),constraints.data(),1,nullptr,nullptr));
}

void Context::evaluate(Vec x, Vec r, Mat j, bool constrain,bool publish_residual) {
    if(!action_error.empty()) throw std::runtime_error(action_error);
    if(progress) progress->stage(j?"assembly Jacobian":"assembly residual");
    // A residual evaluation, rejected trial or new tangent must not leave
    // a startup Jacobian eligible for a later line-search/Newton state.
    initial_trial=nullptr; initial_jacobian=nullptr;
    const auto begin=std::chrono::steady_clock::now();
    EONSIM_PETSC(VecSetOption(r,VEC_IGNORE_NEGATIVE_INDICES,PETSC_TRUE));
    // 极小残量的 PETSc NORM_2 可能下溢并缓存为零，VecSet(0) 会据此跳过清零。
    // 始终覆盖 owned 数据，保证重复评价不累加旧残量；最终 raw_residual 的 ghost 由 local_values 同步。
    PetscScalar* residual;
    EONSIM_PETSC(VecGetArrayWrite(r,&residual));
    std::fill_n(residual,layout.owned,0.);
    EONSIM_PETSC(VecRestoreArrayWrite(r,&residual));
    if(residual_coo_values) std::fill(residual_coo_values->begin(),residual_coo_values->end(),0.);
    const bool diagonal=j&&pc_diagonal;
    if(diagonal) {
        PetscScalar* entries;
        EONSIM_PETSC(VecGetArrayWrite(pc_diagonal,&entries));
        std::fill_n(entries,layout.owned,0.);
        EONSIM_PETSC(VecRestoreArrayWrite(pc_diagonal,&entries));
    } else if(j) {
        if(coo_values) std::fill(coo_values->begin(),coo_values->end(),0.);
        else EONSIM_PETSC(MatZeroEntries(j));
    }
    int failed=0, any_failed=0;
    error.clear(); recoverable=false;
    double callback_time=0;
    const auto call_local=[&](const auto& callback) {
        const auto start=std::chrono::steady_clock::now();
        try { callback(values,r,j); }
        catch(const StepRejected& e) { error=e.what(); failed=1; }
        catch(const std::exception& e) { error=e.what(); failed=2; }
        catch(...) { error="Unknown local assembly failure"; failed=2; }
        const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        callback_time+=elapsed;
        return elapsed;
    };
    const auto ghost_begin=std::chrono::steady_clock::now();
    ++ghost_exchanges;
    if(phases&&phases->owned) {
        // Copy the send-side state before Begin; neither PETSc storage nor
        // the receive-side ghost values are accessed by the owned phase.
        const PetscScalar* owned;
        EONSIM_PETSC(VecGetArrayRead(x,&owned));
        if(layout.owned) std::copy_n(owned,layout.owned,values.begin());
        EONSIM_PETSC(VecRestoreArrayRead(x,&owned));
        EONSIM_PETSC(VecGhostUpdateBegin(x,INSERT_VALUES,SCATTER_FORWARD));
        const auto posted=std::chrono::steady_clock::now();
        ghost_seconds+=std::chrono::duration<double>(posted-ghost_begin).count();
        ghost_overlap_seconds+=call_local(phases->owned);
        const auto wait_begin=std::chrono::steady_clock::now();
        // Complete outstanding communication even if a local kernel failed.
        // Other ranks may still be computing; error collectives come later.
        EONSIM_PETSC(VecGhostUpdateEnd(x,INSERT_VALUES,SCATTER_FORWARD));
        Vec local; const PetscScalar* entries;
        EONSIM_PETSC(VecGhostGetLocalForm(x,&local));
        EONSIM_PETSC(VecGetArrayRead(local,&entries));
        if(values.size()>static_cast<std::size_t>(layout.owned))
            std::copy_n(entries+layout.owned,values.size()-layout.owned,values.begin()+layout.owned);
        EONSIM_PETSC(VecRestoreArrayRead(local,&entries));
        EONSIM_PETSC(VecGhostRestoreLocalForm(x,&local));
        ghost_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-wait_begin).count();
        if(!failed) call_local(phases->halo);
    } else {
        local_values(x,values);
        ghost_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-ghost_begin).count();
        if(diagonal) call_local([&](const auto& state,Vec residual,Mat) {
            phases->residual_and_diagonal(state,residual,pc_diagonal);
        });
        else call_local(assemble);
    }
    const auto sync_begin=std::chrono::steady_clock::now();
    collective::check(comm,MPI_Allreduce(&failed,&any_failed,1,MPI_INT,MPI_MAX,comm));
    const auto assembly_begin=std::chrono::steady_clock::now();
    const double sync_time=std::chrono::duration<double>(assembly_begin-sync_begin).count();
    // 被拒试探点可能已留下远程插入；先共同完成部分装配，清空 stash，下一次评价才能重新开始。
    if(!residual_coo_values) {
        // Independent Vec/Mat stashes can communicate concurrently. Keep
        // the same Begin/End order on every rank, including rejected trials.
        EONSIM_PETSC(VecAssemblyBegin(r));
        if(diagonal) EONSIM_PETSC(VecAssemblyBegin(pc_diagonal));
        else if(j&&!coo_values) EONSIM_PETSC(MatAssemblyBegin(j,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(VecAssemblyEnd(r));
        if(diagonal) EONSIM_PETSC(VecAssemblyEnd(pc_diagonal));
        else if(j&&!coo_values) EONSIM_PETSC(MatAssemblyEnd(j,MAT_FINAL_ASSEMBLY));
    } else {
        if(!any_failed&&publish_residual) {
            // A line search may supply its own VecDuplicate of the residual;
            // prepare that actual target once rather than assuming inheritance.
            prepare_residual_coo(r,*residual_coo_rows,residual_coo_vectors);
            EONSIM_PETSC(VecSetValuesCOO(r,residual_coo_values->data(),INSERT_VALUES));
        } else if(any_failed) {
            EONSIM_PETSC(VecAssemblyBegin(r)); EONSIM_PETSC(VecAssemblyEnd(r));
        }
        if(j&&!coo_values) {
            EONSIM_PETSC(MatAssemblyBegin(j,MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(j,MAT_FINAL_ASSEMBLY));
        }
    }
    // COO publication is collective and only follows successful callbacks.
    // Initial setup, physical observers and diagnostic parity always see a
    // fresh AIJ. Only a Jacobian-only callback may defer it to the PC probe.
    const bool lazy=j&&coo_values&&defer_root&&!publish_residual;
    const bool split=nest&&nest->mode==5;
    if(j&&nest) nest->aij_current=!lazy&&!split;
    if(j&&coo_values&&!lazy&&!any_failed) {
        if(split) nest->publish_split();
        else EONSIM_PETSC(MatSetValuesCOO(j,coo_values->data(),INSERT_VALUES));
    }
    const auto constraint_begin=std::chrono::steady_clock::now();
    const double assembly_time=std::chrono::duration<double>(constraint_begin-assembly_begin).count();
    if(any_failed) {
        int rank,origin; collective::check(comm,MPI_Comm_rank(comm,&rank));
        const int source=failed==any_failed?rank:std::numeric_limits<int>::max();
        collective::check(comm,MPI_Allreduce(&source,&origin,1,MPI_INT,MPI_MIN,comm));
        int length=static_cast<int>(error.size()); collective::check(comm,MPI_Bcast(&length,1,MPI_INT,origin,comm));
        error.resize(length); collective::check(comm,MPI_Bcast(error.data(),length,MPI_CHAR,origin,comm));
        error="callback phase="+std::string(j?"jacobian":"residual")+
              " origin_rank="+std::to_string(origin)+": "+error;
        if(any_failed==1) { recoverable=true; throw StepRejected(error); }
        throw std::runtime_error(error);
    }
    if(constrain) apply_constraints(publish_residual?r:nullptr,(lazy||split)?nullptr:j);
    if(diagonal) {
        // Advance the shell state only after successful reduction and constraints.
        // PETSc's Jacobi setup must see a new diagonal at every requested refresh.
        EONSIM_PETSC(MatAssemblyBegin(j,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(j,MAT_FINAL_ASSEMBLY));
    }
    if(j&&phases&&phases->after_jacobian) phases->after_jacobian(values,j);
    const auto end=std::chrono::steady_clock::now();
    // These phase totals cover only evaluations that completed successfully, like assembly_seconds.
    callback_seconds+=callback_time;
    failure_sync_seconds+=sync_time;
    assembly_finalize_seconds+=assembly_time;
    constraint_seconds+=std::chrono::duration<double>(end-constraint_begin).count();
    const auto elapsed=std::chrono::duration<double>(end-begin).count();
    assembly_seconds+=elapsed;
    // Fused residual + tangent evaluations count once as Jacobian assembly.
    if(progress) {
        if(progress->profiling()) (j?jacobian_seconds:residual_seconds)+=elapsed;
        progress->stage("nonlinear solve");
    }
    if(diagonal) ++diagonal_updates;
    else if(j) ++jacobian_assemblies;
}

PetscErrorCode function(SNES snes,Vec x,Vec r,void* pointer)
{
    auto* active=static_cast<ActiveContext*>(pointer);
    if(!active||!active->current) return PETSC_ERR_ARG_WRONGSTATE;
    auto& c=*active->current;
    try { c.evaluate(x,r,nullptr,true); return PETSC_SUCCESS; }
    catch(const StepRejected& e) { c.error=e.what(); ++c.domain_rejections; return SNESSetFunctionDomainError(snes); }
    catch(const std::exception& e) { c.error=e.what(); return PETSC_ERR_LIB; }
}

PetscErrorCode jacobian(SNES snes,Vec x,Mat j,Mat p,void* pointer)
{
    auto* active=static_cast<ActiveContext*>(pointer);
    if(!active||!active->current) return PETSC_ERR_ARG_WRONGSTATE;
    auto& c=*active->current;
    try {
        ++c.jacobian_callbacks;
        if(c.progress) c.progress->stage("Jacobian update");
        if(c.matrix_free) {
            if(c.pc_updates&&(c.pc_updates->inspect||c.pc_updates->advance))
                throw std::runtime_error("selective refresh or trace audit requires an assembled Newton tangent");
            const bool startup=c.consume_initial_jacobian(x,p);
            const bool refresh=startup||c.jacobian_callbacks==1||c.domain_rejections||
                (c.jacobian_callbacks-1)%c.assembled_pc_interval==0;
            if(!startup&&refresh) c.evaluate(x,c.scratch,p,true,false);
            if(startup||refresh) c.operator_state=c.values;
            else {
                local_values(x,c.operator_state);
                ++c.assembled_pc_reuses;
            }
            c.prepare_direction();
            if(c.progress) c.progress->stage("preconditioner setup");
            if(refresh&&!startup) c.refresh_user_schur(p);
            EONSIM_PETSC(SNESSetLagPreconditioner(snes,refresh?1:-1));
            // Increase shell state after a new linearization even when P is
            // retained. Its action always consumes the new frozen state.
            EONSIM_PETSC(MatAssemblyBegin(j,MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(j,MAT_FINAL_ASSEMBLY));
            return PETSC_SUCCESS;
        }
        if(c.nest) {
            if(j!=c.nest->a()||p!=c.nest->p()) throw std::runtime_error("Unexpected FSI operator substitution");
            j=c.nest->source;
        } else if(c.blocked_action) {
            if(j!=c.blocked_action||j==p) throw std::runtime_error("Unexpected blocked SNES operator");
            const bool startup=c.consume_initial_jacobian(x,p);
            if(!startup) c.evaluate(x,c.scratch,p,true,false);
            blocked::refresh(j,p);
            c.prepare_preconditioner(snes,p,startup);
            return PETSC_SUCCESS;
        }
        if(c.consume_initial_jacobian(x,j)) {
            c.prepare_preconditioner(snes,j,true);
            return PETSC_SUCCESS;
        }
        // The fused physical callback may compute residual values while forming
        // J, but SNES consumes only J here. Ordinary Vec stashes still drain;
        // COO needs neither a scratch communication plan nor a publication.
        c.evaluate(x,c.scratch,j,true,false);
        // Refresh only after successful assembly, including constraint row replacement.
        c.prepare_preconditioner(snes,j);
        return PETSC_SUCCESS;
    }
    catch(const StepRejected& e) { c.error=e.what(); ++c.domain_rejections; return SNESSetJacobianDomainError(snes); }
    catch(const std::exception& e) { c.error=e.what(); return PETSC_ERR_LIB; }
}

PetscErrorCode convergence(SNES snes,PetscInt iteration,PetscReal xnorm,PetscReal stepnorm,
                          PetscReal fnorm,SNESConvergedReason* reason,void* pointer)
{
    auto* active=static_cast<ActiveContext*>(pointer);
    if(!active||!active->current) return PETSC_ERR_ARG_WRONGSTATE;
    auto& c=*active->current;
    try {
        EONSIM_PETSC(SNESConvergedDefault(snes,iteration,xnorm,stepnorm,fnorm,reason,nullptr));
        if(*reason>0) {
            Vec r; EONSIM_PETSC(SNESGetFunction(snes,&r,nullptr,nullptr));
            c.acceptance.measure(r);
            if(!c.acceptance.passes()) *reason=SNES_CONVERGED_ITERATING;
            else if(iteration>0&&c.forcing&&c.forcing->strategy&&
                    c.forcing->requested_rtol>c.forcing->base_rtol) {
                // The next normal Newton pass must recompute the exact tangent
                // and pass the original-equation guard. Never relabel a loose step.
                c.forcing->terminal_guard=c.forcing->strict=true;
                *reason=SNES_CONVERGED_ITERATING;
            }
        }
        return PETSC_SUCCESS;
    } catch(const std::exception& e) { c.error=e.what(); return PETSC_ERR_LIB; }
}
}
