#include "linear_callbacks.hpp"
#include "linear_policy.hpp"
#include "iterative_refinement.hpp"
#include "../preconditioner/adaptive_pc.hpp"
#include <petscviewer.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace eonsim::nonlinear_detail {
namespace {
void write_linear_evidence(const LinearDiagnostics& diagnostics, Vec rhs, Vec correction, Vec action) {
    const auto path=diagnostics.evidence_prefix+".step-"+std::to_string(diagnostics.step)+
        ".attempt-"+std::to_string(diagnostics.attempt)+".solve-"+
        std::to_string(diagnostics.completed)+".petsc";
    Vec state=nullptr;
    EONSIM_PETSC(SNESGetSolution(diagnostics.snes,&state));
    PetscOwner<PetscViewer,PetscViewerDestroy> viewer;
    EONSIM_PETSC(PetscViewerBinaryOpen(diagnostics.fields->comm,path.c_str(),FILE_MODE_WRITE,viewer.put()));
    EONSIM_PETSC(PetscViewerBinarySetSkipInfo(viewer.get(),PETSC_TRUE));
    // The PETSc stream order is shared by assembled and shell operators.
    for(Vec vector:{state,rhs,correction,action}) EONSIM_PETSC(VecView(vector,viewer.get()));
    EONSIM_PETSC(PetscViewerFlush(viewer.get()));
}
}

void LinearDiagnostics::reset() {
    solve_seconds=diagnostic_seconds=0.;
    started=completed=0; pc_attempt=1; collective_pc_failure=0; policy_error.clear(); lu_rejected=false;
}

PetscErrorCode check_refined_step(SNESLineSearch search,Vec state,Vec step,PetscBool* changed,void* pointer) {
    auto& d=*static_cast<LinearDiagnostics*>(pointer);
    if(!d.lu_rejected)
        return d.prior_precheck?d.prior_precheck(search,state,step,changed,d.prior_precheck_data):PETSC_SUCCESS;
    // KSPSolve has now unwound and optional PETSc viewers have saved the actual
    // rejected iterate. Keep the Newton trial at its previous state.
    SNES snes;
    PetscCall(SNESLineSearchGetSNES(search,&snes));
    PetscCall(SNESSetConvergedReason(snes,SNES_DIVERGED_LINEAR_SOLVE));
    PetscCall(VecSet(step,0));
    *changed=PETSC_TRUE;
    return PETSC_SUCCESS;
}

PetscErrorCode linear_begin(KSP ksp,Vec b,Vec x,void* pointer)
{
    auto& d=*static_cast<LinearDiagnostics*>(pointer);
    ++d.started; d.begin=std::chrono::steady_clock::now();
    try {
        if(!d.evidence_prefix.empty()&&d.step<1)
            throw std::runtime_error("Linear evidence requires a positive physical step number");
        if(d.policy) d.policy->before(ksp,b,x);
        if(!d.protocol_hash.empty()) {
            EONSIM_PETSC(SNESGetIterationNumber(d.snes,&d.newton));
            ++d.newton;
            EONSIM_PETSC(KSPGetInitialGuessNonzero(ksp,&d.nonzero));
            if(d.lu_refinement_steps) { d.actual_rtol=d.lu_rtol; d.actual_atol=d.lu_atol; }
            else EONSIM_PETSC(KSPGetTolerances(ksp,&d.actual_rtol,&d.actual_atol,nullptr,nullptr));
        }
    }
    catch(const std::exception& e) { d.policy_error=e.what(); return PETSC_ERR_LIB; }
    return PETSC_SUCCESS;
}

PetscErrorCode linear_end(KSP ksp,Vec b,Vec x,void* pointer)
{
    auto& d=*static_cast<LinearDiagnostics*>(pointer);
    const auto end=std::chrono::steady_clock::now();
    const double linear_seconds=std::chrono::duration<double>(end-d.begin).count();
    d.solve_seconds+=linear_seconds;
    ++d.completed;
    if(!d.fields) return PETSC_SUCCESS;
    // 使用实际 KSP 算子和右端项；独立副本不改变非线性验收基线。
    // An exhausted KSP returns its last iterate. Other failures may leave x undefined; diagonal scaling changes coordinates.
    try {
        KSPConvergedReason reason; PetscBool scaled;
        EONSIM_PETSC(KSPGetConvergedReason(ksp,&reason));
        EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scaled));
        int rank; MPI_Comm_rank(d.fields->comm,&rank);
        const bool tagged=!d.protocol_hash.empty();
        std::ostringstream identity;
        if(tagged) identity<<" protocol_hash="<<d.protocol_hash<<" step="<<d.step
            <<" newton="<<d.newton<<" attempt="<<d.attempt<<" pc_attempt="<<d.pc_attempt;
        const bool iteration_limit=reason==KSP_DIVERGED_ITS;
        if((reason<=0&&!iteration_limit)||scaled) {
            if(rank==0) std::cout<<"linear_residual_unavailable solve="<<d.completed<<identity.str()
                <<" ksp_reason="<<int(reason)
                <<" reason="<<(scaled?"diagonal_scaling":"unconverged")<<'\n';
        } else {
            Mat a; EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
            EONSIM_PETSC(MatMult(a,x,d.residual.get()));
            if(!d.evidence_prefix.empty()) write_linear_evidence(d,b,x,d.residual.get());
            EONSIM_PETSC(VecAXPY(d.residual.get(),-1.,b));
            PetscReal norm,rhs;
            EONSIM_PETSC(VecNorm(d.residual.get(),NORM_2,&norm));
            EONSIM_PETSC(VecNorm(b,NORM_2,&rhs));
            d.fields->measure(d.residual.get());
            PetscInt iterations=0;
            EONSIM_PETSC(KSPGetIterationNumber(ksp,&iterations));
            double wide=0,backward=0;
            if(d.componentwise) wide=OriginalRows(a,x).measure(b,x,nullptr,&backward);
            const double limit=std::max(d.actual_atol,d.actual_rtol*rhs);
            if(rank==0) {
                std::ostringstream out; out<<std::setprecision(17);
                const char* prefix=iteration_limit?"linear_iteration_limit":"linear";
                out<<prefix<<"_residual solve="<<d.completed<<" norm="<<norm<<" rhs_norm="<<rhs;
                if(tagged) {
                    out<<identity.str()<<" requested_rtol="<<d.actual_rtol<<" requested_atol="<<d.actual_atol
                       <<" base_rtol="<<(d.lu_refinement_steps?d.lu_rtol:d.policy->base_rtol)
                       <<" forcing="<<d.policy->inexact<<" ksp_reason="<<int(reason)<<" ksp_iterations="<<iterations
                       <<" linear_seconds="<<linear_seconds<<" nonzero_guess="<<int(d.nonzero)
                       <<" roundoff_slack=0 limit="<<limit;
                    if(d.policy->inexact) out<<" eta_initial="<<d.policy->initial_eta<<" eta_max="<<d.policy->maximum_eta
                        <<" eta_gamma="<<d.policy->gamma<<" eta_alpha="<<d.policy->alpha;
                    if(d.componentwise) out<<" wide_norm="<<wide<<" backward_error="<<backward;
                } else if(d.policy&&d.policy->active()) out<<" requested_rtol="<<d.policy->requested_rtol
                    <<" requested_atol="<<d.policy->base_atol<<" forcing="<<d.policy->inexact;
                out<<'\n';
                for(const auto& f:d.fields->values)
                    out<<prefix<<"_field_residual solve="<<d.completed<<" name="<<f.name<<identity.str()
                       <<" rms="<<f.rms<<" constraint_max="<<f.constraint_max
                       <<" equation_rows="<<f.equation_rows<<" constraint_rows="<<f.constraint_rows
                       <<" residual_scale="<<f.tolerance.residual_scale
                       <<" constraint_scale="<<f.tolerance.constraint_scale<<'\n';
                std::cout<<out.str();
            }
            if(tagged&&reason>0&&!d.lu_rejected&&(!std::isfinite(norm)||!std::isfinite(rhs)||!std::isfinite(limit)||
               norm>limit||(d.componentwise&&(!std::isfinite(wide)||!std::isfinite(backward)))))
                throw std::runtime_error("Returned correction failed original-equation protocol");
        }
    } catch(const std::exception& e) {
        // C++ 异常不能穿越 PETSc 回调；诊断不改变原有求解失败分类。
        int rank; MPI_Comm_rank(d.fields->comm,&rank);
        if(rank==0) std::cout<<"linear_residual_unavailable solve="<<d.completed<<" detail="<<e.what()<<'\n';
        if(!d.protocol_hash.empty()||!d.evidence_prefix.empty()) {
            d.policy_error=e.what(); return PETSC_ERR_NOT_CONVERGED;
        }
    }
    d.diagnostic_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-end).count();
    return PETSC_SUCCESS;
}

PetscErrorCode linear_complete(KSP ksp,Vec b,Vec x,void* pointer)
{
    auto& d=*static_cast<LinearDiagnostics*>(pointer);
#if PETSC_VERSION_LT(3,20,0)
    PC pc; PCFailedReason failure;
    PetscCall(KSPGetPC(ksp,&pc));
    PetscCall(PCGetFailedReasonRank(pc,&failure));
    // PC_SETUP_ERROR is negative in 3.19: reduce a flag, not the enum value.
    const int local=failure!=PC_NOERROR;
    PetscCallMPI(MPI_Allreduce(&local,&d.collective_pc_failure,1,MPI_INT,MPI_MAX,
                              PetscObjectComm(reinterpret_cast<PetscObject>(ksp))));
    if(d.collective_pc_failure) return PETSC_ERR_NOT_CONVERGED;
#endif
    if(d.adaptive_pc) PetscCall(d.adaptive_pc->complete(ksp));
    if(d.lu_refinement_steps) {
        KSPConvergedReason reason;
        PetscCall(KSPGetConvergedReason(ksp,&reason));
        if(reason>0) {
            try { refine_direct_correction(ksp,b,x,d.lu_refinement_steps,d.lu_rtol,d.lu_atol); }
            catch(const std::exception& e) {
                d.policy_error=e.what(); d.lu_rejected=true;
                return d.enabled?linear_end(ksp,b,x,pointer):PETSC_SUCCESS;
            }
        }
    }
    try { if(d.policy) d.policy->after(ksp,b,x); }
    catch(const std::exception& e) {
        d.policy_error=e.what();
        if(!d.protocol_hash.empty()) (void)linear_end(ksp,b,x,pointer);
        return PETSC_ERR_LIB;
    }
    if(d.enabled) return linear_end(ksp,b,x,pointer);
    return PETSC_SUCCESS;
}
}
