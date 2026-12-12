#include "snes_callbacks.hpp"
#include "../../core/collective_stage.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <chrono>
#include <limits>
#ifdef EONSIM_TRACE_JV
#include <cstdio>
#endif
#include <stdexcept>

namespace eonsim::nonlinear_detail {
void Context::prepare_direction() {
    if(!phases||!phases->prepare_jacobian_action) return;
    int failed=0,any_failed=0;
    std::string detail;
    try { phases->prepare_jacobian_action(operator_state); }
    catch(const StepRejected& e) { failed=1; detail=e.what(); }
    catch(const std::exception& e) { failed=2; detail=e.what(); }
    catch(...) { failed=2; detail="Unknown frozen-state setup failure"; }
    collective::check(comm,MPI_Allreduce(&failed,&any_failed,1,MPI_INT,MPI_MAX,comm));
    if(any_failed) {
        int rank=0,origin=0; collective::check(comm,MPI_Comm_rank(comm,&rank));
        const int candidate=failed==any_failed?rank:std::numeric_limits<int>::max();
        collective::check(comm,MPI_Allreduce(&candidate,&origin,1,MPI_INT,MPI_MIN,comm));
        int length=static_cast<int>(detail.size()); collective::check(comm,MPI_Bcast(&length,1,MPI_INT,origin,comm));
        detail.resize(length); collective::check(comm,MPI_Bcast(detail.data(),length,MPI_CHAR,origin,comm));
        detail="Matrix-free setup origin_rank="+std::to_string(origin)+": "+detail;
        if(any_failed==1) throw StepRejected(detail);
        throw std::runtime_error(detail);
    }
    ++matrix_free_preparations;
}

void Context::apply_direction(Vec input,Vec output) {
    if(!phases||!phases->jacobian_action||operator_state.size()!=layout.local_to_global.size())
        throw std::runtime_error("Matrix-free operator has no current Newton state/action");
    const auto begin=std::chrono::steady_clock::now();
#ifdef EONSIM_TRACE_JV
    // Diagnostic builds only. No I/O or additional collectives inside timed stages.
    const auto capacity_before=direction.capacity();
    auto previous=begin;
    const auto mark=[&](double& seconds) {
        const auto now=std::chrono::steady_clock::now();
        seconds=std::chrono::duration<double>(now-previous).count();
        previous=now;
    };
    double copy=0,zero=0,resize=0,tail=0,owned_copy=0,start=0,work=0,end=0,
           acquire=0,halo_copy=0,restore=0,sync=0,halo=0,vote_start=0,assemble=0,wait=0;
#define EONSIM_JV_MARK(name) mark(name)
#else
#define EONSIM_JV_MARK(name) ((void)0)
#endif
    EONSIM_PETSC(VecCopy(input,direction_ghost));
    EONSIM_JV_MARK(copy);
    PetscScalar* entries=nullptr;
    EONSIM_PETSC(VecGetArrayWrite(output,&entries));
    std::fill_n(entries,layout.owned,0.);
    EONSIM_PETSC(VecRestoreArrayWrite(output,&entries));
    EONSIM_PETSC(VecSetOption(output,VEC_IGNORE_NEGATIVE_INDICES,PETSC_TRUE));
    EONSIM_JV_MARK(zero);
    int failed=0,any_failed=0;
    std::string detail;
    const auto call=[&](const auto& action) {
        try { action(operator_state,direction,output); }
        catch(const std::exception& e) { failed=1; detail=e.what(); }
        catch(...) { failed=1; detail="Unknown directional kernel failure"; }
    };
    const auto ghost_begin=std::chrono::steady_clock::now();
    if(phases->jacobian_action_owned) {
        const auto owned_count=static_cast<std::size_t>(layout.owned);
        direction.resize(layout.local_to_global.size());
        EONSIM_JV_MARK(resize);
        // A retained buffer must never expose ghosts from the preceding
        // action to the owned callback. Its owned entries are overwritten.
        std::fill(direction.begin()+owned_count,direction.end(),0.);
        EONSIM_JV_MARK(tail);
        const PetscScalar* owned=nullptr;
        EONSIM_PETSC(VecGetArrayRead(direction_ghost,&owned));
        if(owned_count) std::copy_n(owned,owned_count,direction.data());
        EONSIM_PETSC(VecRestoreArrayRead(direction_ghost,&owned));
        EONSIM_JV_MARK(owned_copy);
        EONSIM_PETSC(VecGhostUpdateBegin(direction_ghost,INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_JV_MARK(start);
        const auto work_begin=std::chrono::steady_clock::now();
        matrix_free_ghost_seconds+=std::chrono::duration<double>(work_begin-ghost_begin).count();
        call(phases->jacobian_action_owned);
        EONSIM_JV_MARK(work);
        const auto wait_begin=std::chrono::steady_clock::now();
        matrix_free_overlap_seconds+=std::chrono::duration<double>(wait_begin-work_begin).count();
        // An owned-phase exception cannot leave a forward exchange pending.
        EONSIM_PETSC(VecGhostUpdateEnd(direction_ghost,INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_JV_MARK(end);
        Vec local=nullptr; const PetscScalar* all=nullptr;
        EONSIM_PETSC(VecGhostGetLocalForm(direction_ghost,&local));
        EONSIM_PETSC(VecGetArrayRead(local,&all));
        EONSIM_JV_MARK(acquire);
        if(direction.size()>owned_count)
            std::copy_n(all+owned_count,direction.size()-owned_count,direction.begin()+owned_count);
        EONSIM_JV_MARK(halo_copy);
        EONSIM_PETSC(VecRestoreArrayRead(local,&all));
        EONSIM_PETSC(VecGhostRestoreLocalForm(direction_ghost,&local));
        EONSIM_JV_MARK(restore);
        matrix_free_ghost_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-wait_begin).count();
        if(!failed) call(phases->jacobian_action_halo);
        ++matrix_free_overlapped_actions;
    } else {
        local_values(direction_ghost,direction);
        EONSIM_JV_MARK(sync);
        matrix_free_ghost_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-ghost_begin).count();
        call(phases->jacobian_action);
    }
    EONSIM_JV_MARK(halo);
    // Off-rank contributions must drain even after a kernel failure. They
    // do not depend on the error vote. Always complete that vote before
    // propagating a PETSc error or starting the origin-rank diagnostic.
    MPI_Request vote=MPI_REQUEST_NULL;
    collective::check(comm,MPI_Iallreduce(&failed,&any_failed,1,MPI_INT,MPI_MAX,comm,&vote));
    EONSIM_JV_MARK(vote_start);
    PetscErrorCode assembly=VecAssemblyBegin(output);
    if(!assembly) assembly=VecAssemblyEnd(output);
    EONSIM_JV_MARK(assemble);
    collective::check(comm,MPI_Wait(&vote,MPI_STATUS_IGNORE));
    EONSIM_JV_MARK(wait);
#undef EONSIM_JV_MARK
    EONSIM_PETSC(assembly);
    if(any_failed) {
        int rank=0,origin=0; collective::check(comm,MPI_Comm_rank(comm,&rank));
        const int candidate=failed?rank:std::numeric_limits<int>::max();
        collective::check(comm,MPI_Allreduce(&candidate,&origin,1,MPI_INT,MPI_MIN,comm));
        int length=static_cast<int>(detail.size()); collective::check(comm,MPI_Bcast(&length,1,MPI_INT,origin,comm));
        detail.resize(length); collective::check(comm,MPI_Bcast(detail.data(),length,MPI_CHAR,origin,comm));
        throw std::runtime_error("Matrix-free action origin_rank="+std::to_string(origin)+": "+detail);
    }
    if(!constraints.empty()) {
        EONSIM_PETSC(VecGetArray(output,&entries));
        for(const auto row:constraints) entries[row-layout.begin]=direction[row-layout.begin];
        EONSIM_PETSC(VecRestoreArray(output,&entries));
    }
    ++matrix_free_actions;
    matrix_free_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
#ifdef EONSIM_TRACE_JV
    int rank=0;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    // In synchronous mode sync covers local_values and halo is the entire action.
    std::fprintf(stderr,"jv_trace rank=%d action=%lld phased=%d n=%zu g=%zu c=%zu scalar=%zu "
        "capacity_before=%zu capacity_after=%zu copy=%g zero=%g resize=%g tail=%g owned_copy=%g "
        "start=%g work=%g end=%g acquire=%g halo_copy=%g restore=%g sync=%g halo=%g "
        "vote_start=%g assembly=%g wait=%g\n",
        rank,static_cast<long long>(matrix_free_actions),phases->jacobian_action_owned?1:0,
        static_cast<std::size_t>(layout.owned),direction.size()-layout.owned,constraints.size(),
        sizeof(PetscScalar),capacity_before,direction.capacity(),copy,zero,resize,tail,owned_copy,
        start,work,end,acquire,halo_copy,restore,sync,halo,vote_start,assemble,wait);
#endif
}

PetscErrorCode matrix_free_multiply(Mat matrix,Vec input,Vec output) {
    ActiveContext* active=nullptr;
    PetscCall(MatShellGetContext(matrix,&active));
    if(!active||!active->current) return PETSC_ERR_ARG_WRONGSTATE;
    auto& c=*active->current;
    if(c.action_error.empty()) {
        try { c.apply_direction(input,output); return PETSC_SUCCESS; }
        catch(const std::exception& e) {
            c.action_error=e.what(); c.error=c.action_error; c.recoverable=false;
        }
    }
    // PIPEFGMRES may have an outstanding VecMDotBegin around this action.
    // Returning an error here would skip its VecMDotEnd and poison subsequent
    // solves on the communicator. Supply finite temporary data so PETSc drains
    // the reduction, then terminate at its convergence callback. The sticky
    // error also prevents further physical kernels and any accepted result.
    PetscScalar* entries=nullptr;
    PetscCall(VecGetArrayWrite(output,&entries));
    std::fill_n(entries,c.layout.owned,0.);
    PetscCall(VecRestoreArrayWrite(output,&entries));
    return PETSC_SUCCESS;
}
}
