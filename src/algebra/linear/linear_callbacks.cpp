#include "krylov_convergence.hpp"
#include "linear_callbacks.hpp"
#include "eonsim/pc_plan.hpp"
#include "../nonlinear/fsi_nest.hpp"
#include "../nonlinear/snes_callbacks.hpp"
#include "linear_policy.hpp"
#include "iterative_refinement.hpp"
#include "../preconditioner/adaptive_pc.hpp"
#include "eonsim/solve_progress.hpp"
#include <petscviewer.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <locale>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace eonsim::nonlinear_detail {
namespace {
// Sparse owner rows for one requested physical step. A complete capture
// also requires the unchanged four-vector file, published last.
void write_operator_rows(const LinearDiagnostics& d,KSP ksp,const std::string& path,int rank) {
    MPI_Comm comm=d.fields->comm;
    const auto target=path+".rank-"+std::to_string(rank)+".rows";
    const auto partial=target+".partial";
    auto agree=[&](bool ok) {
        int local=ok,all=0;
        if(MPI_Allreduce(&local,&all,1,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS||!all)
            throw std::runtime_error("Incomplete linear operator capture: "+path);
    };
    Mat a=nullptr,p=nullptr;
    EONSIM_PETSC(KSPGetOperators(ksp,&a,&p));
    bool ok=true;
    try {
        if(std::filesystem::exists(target)||std::filesystem::exists(partial))
            throw std::runtime_error("Refusing to replace operator evidence");
        PetscInt lo,hi,n;
        EONSIM_PETSC(VecGetOwnershipRange(d.initial_guess.get(),&lo,&hi));
        EONSIM_PETSC(VecGetSize(d.initial_guess.get(),&n));
        std::ofstream out(partial);
        out.imbue(std::locale::classic());
        out<<std::setprecision(17)<<"EONSimRows1 "<<n<<" "<<lo<<" "<<hi<<" "<<(p==a)<<"\n";
        const PetscScalar* guess=nullptr;
        EONSIM_PETSC(VecGetArrayRead(d.initial_guess.get(),&guess));
        for(PetscInt i=lo;i<hi;++i) out<<guess[i-lo]<<"\n";
        EONSIM_PETSC(VecRestoreArrayRead(d.initial_guess.get(),&guess));
        auto emit=[&](Mat matrix) {
            PetscInt first,last,m,k;
            PetscBool supported=PETSC_FALSE,assembled=PETSC_FALSE;
            EONSIM_PETSC(MatHasOperation(matrix,MATOP_GET_ROW,&supported));
            EONSIM_PETSC(MatAssembled(matrix,&assembled));
            EONSIM_PETSC(MatGetOwnershipRange(matrix,&first,&last));
            EONSIM_PETSC(MatGetSize(matrix,&m,&k));
            if(!supported||!assembled||lo!=first||hi!=last||n!=m||n!=k)
                throw std::runtime_error("Expected assembled square matrices on solution rows");
            for(PetscInt i=lo;i<hi;++i) {
                const PetscInt* columns=nullptr;
                const PetscScalar* values=nullptr;
                PetscInt nz;
                EONSIM_PETSC(MatGetRow(matrix,i,&nz,&columns,&values));
                out<<i<<" "<<nz;
                for(PetscInt j=0;j<nz;++j) out<<" "<<columns[j]<<" "<<values[j];
                out<<"\n";
                EONSIM_PETSC(MatRestoreRow(matrix,i,&nz,&columns,&values));
            }
        };
        emit(a);
        if(p!=a) emit(p);
        out.close();
        ok=out.good();
    } catch(...) { ok=false; }
    agree(ok);
    std::error_code error;
    std::filesystem::rename(partial,target,error);
    agree(!error);
}
void write_linear_evidence(const LinearDiagnostics& diagnostics,KSP ksp, Vec rhs, Vec correction, Vec action) {
    const auto path=diagnostics.evidence_prefix+".step-"+std::to_string(diagnostics.step)+
        ".attempt-"+std::to_string(diagnostics.attempt)+".solve-"+
        std::to_string(diagnostics.completed)+".petsc";
    const auto partial=path+".partial";
    MPI_Comm comm=diagnostics.fields->comm;
    int rank=0;
    if(MPI_Comm_rank(comm,&rank)!=MPI_SUCCESS) throw std::runtime_error("Linear evidence rank query failed");
    const auto write_on_root=[&](const auto& operation) {
        std::string error;
        if(rank==0) {
            try { operation(); }
            catch(const std::exception& e) { error=e.what(); }
        }
        int length=static_cast<int>(error.size());
        if(MPI_Bcast(&length,1,MPI_INT,0,comm)!=MPI_SUCCESS)
            throw std::runtime_error("Linear evidence write status broadcast failed");
        if(length) {
            error.resize(length);
            if(MPI_Bcast(error.data(),length,MPI_CHAR,0,comm)!=MPI_SUCCESS)
                throw std::runtime_error("Linear evidence write error broadcast failed");
            throw std::runtime_error(error);
        }
    };
    Vec state=nullptr;
    EONSIM_PETSC(SNESGetSolution(diagnostics.snes,&state));
    PetscOwner<VecScatter,VecScatterDestroy> gather;
    PetscOwner<Vec,VecDestroy> snapshot;
    PetscOwner<PetscViewer,PetscViewerDestroy> viewer;
    EONSIM_PETSC(VecScatterCreateToZero(rhs,gather.put(),snapshot.put()));
    write_on_root([&] {
        if(std::filesystem::exists(path)||std::filesystem::exists(partial))
            throw std::runtime_error("Linear evidence already exists for "+path);
        EONSIM_PETSC(PetscViewerCreate(PETSC_COMM_SELF,viewer.put()));
        EONSIM_PETSC(PetscViewerSetType(viewer.get(),PETSCVIEWERBINARY));
        EONSIM_PETSC(PetscViewerBinarySetSkipInfo(viewer.get(),PETSC_TRUE));
        EONSIM_PETSC(PetscViewerFileSetMode(viewer.get(),FILE_MODE_WRITE));
        EONSIM_PETSC(PetscViewerFileSetName(viewer.get(),partial.c_str()));
    });
    if(diagnostics.operator_step&&diagnostics.step==diagnostics.operator_step)
        write_operator_rows(diagnostics,ksp,path,rank);
    // The sequential copy isolates solver vectors from PETSc binary I/O failures.
    for(Vec vector:{state,rhs,correction,action}) {
        EONSIM_PETSC(VecScatterBegin(gather.get(),vector,snapshot.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecScatterEnd(gather.get(),vector,snapshot.get(),INSERT_VALUES,SCATTER_FORWARD));
        write_on_root([&] { EONSIM_PETSC(VecView(snapshot.get(),viewer.get())); });
    }
    write_on_root([&] {
        EONSIM_PETSC(PetscViewerDestroy(viewer.put()));
        std::filesystem::rename(partial,path);
    });
}
}

void LinearDiagnostics::reset() {
    correction_iterations=0;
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
    if(d.policy&&(d.policy->accel&2)) {
        decltype(KrylovConvergence::original) test=nullptr;
        void* ptr=nullptr;
        PetscCall(KSPGetConvergenceTest(ksp,&test,&ptr,nullptr));
        if(test==guarded_krylov_convergence) {
            auto& gate=*static_cast<KrylovConvergence*>(ptr);
            gate.verified=nullptr;
            PetscBool custom;
            PetscCall(PetscObjectTypeCompare((PetscObject)ksp,"eon_arnoldi",&custom));
            gate.memoize=custom&&d.enabled&&d.fields&&d.protocol_hash.empty()&&d.evidence_prefix.empty();
        }
    }
    if(d.correction_report||(d.policy&&d.policy->strategy==8)) d.linear_start=MPI_Wtime();
    if(d.progress) d.progress->stage("linear solve");
    if(d.enabled) { ++d.started; d.begin=std::chrono::steady_clock::now(); }
    try {
        if(!d.evidence_prefix.empty()&&d.step<1)
            throw std::runtime_error("Linear evidence requires a positive physical step number");
        if(d.policy&&(d.policy->predict_newton||d.policy->krylov_predict||d.policy->guarded)) {
            if(d.adaptive_pc&&d.adaptive_pc->enabled&&d.adaptive_pc->pending_rebuild&&
               (!d.policy->krylov_predict||d.adaptive_pc->reset_history))
                d.policy->invalidate_prediction();
            PetscInt index=0;
            EONSIM_PETSC(SNESGetIterationNumber(d.snes,&index));
            d.policy->ordinal=index;
            d.policy->selected=d.policy->writing_step>0&&index==d.policy->predict_newton-1;
        }
        if(d.policy) {
            if(d.policy->guarded&&(d.pc_attempt>1||d.attempt>1||
               (d.active&&d.active->current&&d.active->current->domain_rejections))) {
                d.policy->strict=true;
                d.policy->invalidate_prediction();
            }
            d.policy->pc_changed=d.adaptive_pc&&d.adaptive_pc->pending_rebuild;
            d.policy->before(ksp,b,x);
            PetscBool accepted=PETSC_FALSE;
            EONSIM_PETSC(KSPGetInitialGuessNonzero(ksp,&accepted));
            d.policy->adapt_guess(ksp,x,accepted);
            if(d.policy->strategy==9) EONSIM_PETSC(KSPGetInitialGuessNonzero(ksp,&accepted));
            d.policy->used_guess=accepted;
        }
        if(d.operator_step) {
            const int selected=d.step==d.operator_step;
            int ranks=0,count=0;
            if(MPI_Comm_size(d.fields->comm,&ranks)!=MPI_SUCCESS||
               MPI_Allreduce(&selected,&count,1,MPI_INT,MPI_SUM,d.fields->comm)!=MPI_SUCCESS||
               (count!=0&&count!=ranks))
                throw std::runtime_error("Inconsistent operator capture step");
            if(selected) {
                PetscBool nonzero=PETSC_FALSE;
                EONSIM_PETSC(KSPGetInitialGuessNonzero(ksp,&nonzero));
                if(!d.initial_guess.get()) EONSIM_PETSC(VecDuplicate(x,d.initial_guess.put()));
                if(nonzero) EONSIM_PETSC(VecCopy(x,d.initial_guess.get()));
                else EONSIM_PETSC(VecSet(d.initial_guess.get(),0.));
            }
        }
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
    if(d.progress) d.progress->stage("nonlinear solve");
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
            Mat a,p;
            EONSIM_PETSC(KSPGetOperators(ksp,&a,&p));
            MatType at,pt;
            EONSIM_PETSC(MatGetType(a,&at)); EONSIM_PETSC(MatGetType(p,&pt));
            // Use an independent AIJ whenever it is current. With a
            // retained M4 preconditioner the exact operator is the Nest.
            auto* active=d.active?d.active->current:nullptr;
            if(active&&active->nest) {
                if(a!=active->nest->a()||p!=active->nest->p())
                    throw std::runtime_error("KSP changed the registered FSI operator pair");
                if(active->nest->aij_current) a=active->nest->source;
            }
            PetscReal norm=0,rhs;
            bool hit=false;
            if(reason>0&&d.policy&&(d.policy->accel&2)&&!tagged&&d.evidence_prefix.empty()) {
                decltype(KrylovConvergence::original) test=nullptr;
                void* ptr=nullptr;
                EONSIM_PETSC(KSPGetConvergenceTest(ksp,&test,&ptr,nullptr));
                if(test==guarded_krylov_convergence) {
                    auto& gate=*static_cast<KrylovConvergence*>(ptr);
                    PetscObjectState now;
                    EONSIM_PETSC(MatGetState(a,&now));
                    int valid=gate.verified==a&&now==gate.generation;
                    collective::check(d.fields->comm,MPI_Allreduce(MPI_IN_PLACE,&valid,1,MPI_INT,MPI_MIN,d.fields->comm));
                    if(valid) {
                        PetscBool sx,sb;
                        EONSIM_PETSC(VecEqual(x,gate.solution_work.get(),&sx));
                        EONSIM_PETSC(VecEqual(b,gate.rhs_copy.get(),&sb));
                        if(sx&&sb) {
                            EONSIM_PETSC(VecCopy(gate.residual.get(),d.residual.get()));
                            EONSIM_PETSC(VecScale(d.residual.get(),-1.));
                            norm=gate.verified_norm;
                            hit=true;
                        }
                    }
                    gate.verified=nullptr;
                }
            }
            if(!hit) {
                EONSIM_PETSC(MatMult(a,x,d.residual.get()));
                if(!d.evidence_prefix.empty()) write_linear_evidence(d,ksp,b,x,d.residual.get());
                EONSIM_PETSC(VecAXPY(d.residual.get(),-1.,b));
                EONSIM_PETSC(VecNorm(d.residual.get(),NORM_2,&norm));
            }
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
                if(d.policy&&(d.policy->accel&2)) out<<" residual_reuse="<<int(hit);
                if(d.capture_only) {
                    out<<identity.str()<<" identity_mode=capture ksp_reason="<<int(reason)
                       <<" ksp_iterations="<<iterations;
                } else if(tagged) {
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
                if(d.policy&&d.correction_report&&!tagged) {
                    PetscInt index=0;
                    EONSIM_PETSC(SNESGetIterationNumber(d.snes,&index));
                    const auto fixed=std::max(d.policy->base_atol,d.policy->base_rtol*rhs);
                    const auto target=std::max(d.policy->base_atol,d.policy->requested_rtol*rhs);
                    if(!d.policy->active()) out<<" requested_rtol="<<d.policy->base_rtol
                        <<" requested_atol="<<d.policy->base_atol<<" forcing=0";
                    out<<" step="<<d.step<<" attempt="<<d.attempt<<" pc_attempt="<<d.pc_attempt
                       <<" newton="<<index+1<<" nonzero_guess="<<d.policy->used_guess
                       <<" ksp_iterations="<<iterations<<" ksp_reason="<<int(reason)
                       <<" limit="<<target<<" fixed_limit="<<fixed<<" ratio="<<(target?norm/target:0)
                       <<" fixed_ratio="<<(fixed?norm/fixed:0)<<" tightening="<<d.policy->tightening
                       <<" A="<<at<<" P="<<pt<<" staged="<<int(d.policy->staged)<<" guard="<<int(d.policy->guarded)
                       <<" active_history="<<d.policy->active_depth()<<" strategy="<<d.policy->strategy<<" basis_used="<<d.policy->depth_used
                       <<" predicted_norm="<<(d.policy->used_guess?d.policy->prediction_residual:rhs)
                       <<" prediction_ratio="<<d.policy->prediction_ratio<<" pc_changed="<<d.policy->pc_changed
                       <<" cost_budget="<<d.policy->loose_budget<<" previous_assembly="<<d.policy->assembly_cost
                       <<" previous_setup="<<d.policy->setup_cost<<" strict_review="<<d.policy->terminal_guard
                       <<" history="<<(d.policy->krylov_predict?d.policy->prediction_depth:0)
                       <<" linear_seconds="<<linear_seconds;
                }
                out<<'\n';
                for(const auto& f:d.fields->values)
                    out<<prefix<<"_field_residual solve="<<d.completed<<" name="<<f.name<<identity.str()
                       <<" rms="<<f.rms<<" constraint_max="<<f.constraint_max
                       <<" equation_rows="<<f.equation_rows<<" constraint_rows="<<f.constraint_rows
                       <<" residual_scale="<<f.tolerance.residual_scale
                       <<" constraint_scale="<<f.tolerance.constraint_scale<<'\n';
                std::cout<<out.str();
            }
            if(tagged&&!d.capture_only&&reason>0&&!d.lu_rejected&&(!std::isfinite(norm)||!std::isfinite(rhs)||!std::isfinite(limit)||
               norm>limit||(d.componentwise&&(!std::isfinite(wide)||!std::isfinite(backward)))))
                throw std::runtime_error("Returned correction failed original-equation protocol");
        }
    } catch(const std::exception& e) {
        // C++ 异常不能穿越 PETSc 回调；诊断不改变原有求解失败分类。
        int rank; MPI_Comm_rank(d.fields->comm,&rank);
        if(rank==0) std::cout<<"linear_residual_unavailable solve="<<d.completed<<" detail="<<e.what()<<'\n';
        if(d.correction_report||!d.protocol_hash.empty()||!d.evidence_prefix.empty()) {
            d.policy_error=e.what(); return PETSC_ERR_NOT_CONVERGED;
        }
    }
    d.diagnostic_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-end).count();
    return PETSC_SUCCESS;
}

PetscErrorCode linear_complete(KSP ksp,Vec b,Vec x,void* pointer)
{
    auto& d=*static_cast<LinearDiagnostics*>(pointer);
    if(d.postsolve_gate) {
        KSPConvergedReason reason;
        PetscCall(KSPGetConvergedReason(ksp,&reason));
        if(reason>0) {
            if(!d.postsolve_gate->current) return PETSC_ERR_ARG_WRONGSTATE;
            auto& ctx=*d.postsolve_gate->current;
            const auto start=std::chrono::steady_clock::now();
            Mat A=nullptr;
            PetscReal rtol,atol,rhs,actual;
            PetscCall(KSPGetOperators(ksp,&A,nullptr));
            if(!d.final_residual.get()) PetscCall(VecDuplicate(b,d.final_residual.put()));
            PetscCall(MatMult(A,x,d.final_residual.get()));
            PetscCall(VecAYPX(d.final_residual.get(),-1.,b));
            PetscCall(VecNorm(d.final_residual.get(),NORM_2,&actual));
            PetscCall(VecNorm(b,NORM_2,&rhs));
            PetscCall(KSPGetTolerances(ksp,&rtol,&atol,nullptr,nullptr));
            const PetscReal limit=std::max(atol,rtol*rhs);
            ++ctx.true_residual_checks;
            // At most one repair. Reuse the operator and PC, never recurse into
            // the outer KSP. Spend only the unused portion of its iteration cap.
            if(d.refine_krylov&&std::isfinite(actual)&&actual>limit&&limit>0) {
                PetscInt cap,used;
                PetscCall(KSPGetTolerances(ksp,nullptr,nullptr,nullptr,&cap));
                PetscCall(KSPGetIterationNumber(ksp,&used));
                if(used>=0&&used<cap) {
                    const auto comm=PetscObjectComm((PetscObject)ksp);
                    PetscOwner<KSP,KSPDestroy> repair;
                    PetscOwner<Vec,VecDestroy> delta;
                    PC pc=nullptr;
                    PetscCall(KSPGetPC(ksp,&pc));
                    PetscCall(KSPCreate(comm,repair.put()));
                    PetscCall(KSPSetType(repair.get(),KSPFGMRES));
                    PetscCall(KSPSetPC(repair.get(),pc));
                    PetscCall(KSPSetPCSide(repair.get(),PC_RIGHT));
                    PetscCall(KSPSetNormType(repair.get(),KSP_NORM_UNPRECONDITIONED));
                    PetscCall(KSPSetTolerances(repair.get(),0.,.25*limit,PETSC_DEFAULT,cap-used));
                    PetscCall(VecDuplicate(x,delta.put()));
                    PetscCall(KSPSolve(repair.get(),d.final_residual.get(),delta.get()));
                    PetscInt extra;
                    KSPConvergedReason repaired;
                    PetscCall(KSPGetConvergedReason(repair.get(),&repaired));
                    PetscCall(KSPGetIterationNumber(repair.get(),&extra));
                    d.correction_iterations+=extra;
                    const auto initial=actual;
                    if(repaired>0) {
                        PetscCall(VecAXPY(x,1.,delta.get()));
                        PetscCall(MatMult(A,x,d.final_residual.get()));
                        PetscCall(VecAYPX(d.final_residual.get(),-1.,b));
                        PetscCall(VecNorm(d.final_residual.get(),NORM_2,&actual));
                        ++ctx.true_residual_checks;
                    }
                    PetscCall(PetscPrintf(comm,"krylov_repair iterations=%" PetscInt_FMT
                        " before=%.12e after=%.12e limit=%.12e\n",extra,double(initial),double(actual),double(limit)));
                }
            }
            ctx.true_residual_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            if(!std::isfinite(rhs)||!std::isfinite(actual)||!std::isfinite(limit)||actual>limit) {
                ++ctx.true_residual_rejections;
                d.policy_error="Final Krylov correction failed original residual verification";
                PetscCall(PetscPrintf(PetscObjectComm((PetscObject)ksp),"krylov_rejected residual=%.16e limit=%.16e\n",
                                     double(actual),double(limit)));
                return PETSC_ERR_NOT_CONVERGED;
            }
        }
    }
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
    try {
        if(d.policy) {
            if(d.active&&d.active->current&&d.active->current->pc_updates&&
               d.active->current->pc_updates->accepted_load) {
                PetscInt iterations;
                KSPConvergedReason why;
                EONSIM_PETSC(KSPGetIterationNumber(ksp,&iterations));
                EONSIM_PETSC(KSPGetConvergedReason(ksp,&why));
                if(why>0) d.active->current->pc_updates->accepted_load(x,iterations,
                    d.policy->previous_rhs/std::max(1.e-30,d.policy->first_rhs));
            }
            if(d.policy->strategy==8) {
                PetscInt iterations;
                EONSIM_PETSC(KSPGetIterationNumber(ksp,&iterations));
                d.policy->iteration_cost+=iterations;
                d.policy->linear_cost+=MPI_Wtime()-d.linear_start;
            }
            d.policy->after(ksp,b,x);
            // H4 commits by rotating Vec handles and returns before the
            // generic recycling epilogue. Never leak eta into another solve.
            if(d.policy->inexact&&d.policy->krylov_predict)
                EONSIM_PETSC(KSPSetTolerances(ksp,d.policy->base_rtol,d.policy->base_atol,
                    d.policy->base_dtol,d.policy->maximum_iterations));
        }
    }
    catch(const std::exception& e) {
        if(!d.protocol_hash.empty()||!d.evidence_prefix.empty()) (void)linear_end(ksp,b,x,pointer);
        d.policy_error=e.what();
        return PETSC_ERR_LIB;
    }
    if(d.enabled) {
        const auto result=linear_end(ksp,b,x,pointer);
        if(d.correction_report) d.linear_finish=MPI_Wtime();
        return result;
    }
    if(d.progress) d.progress->stage("nonlinear solve");
    return PETSC_SUCCESS;
}
}
