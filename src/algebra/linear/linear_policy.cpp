#include "../../core/collective_stage.hpp"
#include "linear_policy.hpp"
#include "history_gram.hpp"
#include "eonsim/deflated_fgmres.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace eonsim::nonlinear_detail {
namespace {
constexpr PetscInt max_recycle=KrylovSpace::capacity_limit;
using VecHandles=std::array<Vec,max_recycle>;
using DotValues=std::array<PetscScalar,max_recycle>;
}

bool LinearPolicy::active() const { return inexact||capacity>0||deflation_capacity>0||predict_newton>0||krylov_predict; }

void LinearPolicy::initialize(MPI_Comm comm,KSP ksp,Vec prototype,bool eligible,bool prediction_eligible,
                              const AlgebraLayout* layout) {
    PetscBool requested=PETSC_FALSE,predict=PETSC_FALSE,depth_set=PETSC_FALSE;
    PetscBool batched=PETSC_FALSE,ordinals_set=PETSC_FALSE,spmm=PETSC_FALSE,gram=PETSC_FALSE;
    PetscInt bipn_mode=0;
    KSPType type=nullptr;
    collective::local_stage(comm,"Krylov policy options",[&] {
        EONSIM_PETSC(KSPGetType(ksp,&type));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_krylov_predict",&predict,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_krylov_history",&prediction_depth,&depth_set));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_bipn_history",&bipn_history,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-eon_bipn_mode",&bipn_mode,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_forcing_strategy",&strategy,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_krylov_strict_history",&strict_depth,nullptr));
        if(!depth_set) prediction_depth=2;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_krylov_batched",&batched,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_krylov_spmm",&spmm,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_krylov_gram",&gram,nullptr));
        accel=fsi_kernels();
        if(spmm) spmm_prediction=std::make_unique<HistoryProduct>();
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_krylov_ordinals",&prediction_ordinals,&ordinals_set));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_inexact_newton",&requested,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_forcing_guard",&guarded,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_forcing_staged",&staged,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_step_predict_newton",&predict_newton,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_krylov_recycle",&capacity,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_krylov_deflation",&deflation_capacity,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_forcing_initial",&initial_eta,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_forcing_max",&maximum_eta,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_forcing_gamma",&gamma,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_forcing_alpha",&alpha,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_p0_ew",&early,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_early_low",&early_low,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_early_high",&early_high,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_stagnation",&stagnation,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_terminal_ratio",&terminal_ratio,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_stage_close",&stage_close,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_stage_slow",&stage_slow,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_stage_target",&stage_target,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_stage_cap",&stage_cap,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_history_good",&history_good,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_history_poor",&history_poor,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_history_reject",&history_reject,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_safeguard_floor",&safeguard_floor,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_budget_min",&budget_min,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_budget_max",&budget_max,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_budget_fraction",&budget_fraction,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_budget_low",&budget_low,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_budget_high",&budget_high,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_history_tighten",&history_tighten,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-eon_budget_initial",&loose_budget,nullptr));
        EONSIM_PETSC(KSPGetTolerances(ksp,&base_rtol,&base_atol,&base_dtol,&maximum_iterations));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_step_predict_history",&history_depth,nullptr));
    });
    const double values[]={double(requested),double(capacity),initial_eta,maximum_eta,gamma,alpha,
                           double(deflation_capacity),double(predict_newton),double(history_depth),
                           double(predict),double(prediction_depth),double(depth_set),
                           double(batched),double(prediction_ordinals),double(ordinals_set),double(spmm),
                           double(type&&std::strcmp(type,KSPPIPEFGMRES)==0),double(gram),double(guarded),double(staged),double(strategy),double(accel),
                           double(bipn_history),double(bipn_mode),double(strict_depth),
                           double(early),early_low,early_high,stagnation,terminal_ratio,stage_close,stage_slow,
                           stage_target,stage_cap,history_good,history_poor,history_reject,safeguard_floor,
                           budget_min,budget_max,budget_fraction,history_tighten,loose_budget,
                           budget_low,budget_high,base_rtol};
    constexpr int n=sizeof(values)/sizeof(values[0]);
    double low[n]{},high[n]{};
    collective::check(comm,MPI_Allreduce(values,low,n,MPI_DOUBLE,MPI_MIN,comm));
    collective::check(comm,MPI_Allreduce(values,high,n,MPI_DOUBLE,MPI_MAX,comm));
    // BIPN and strict history use slots 22..24. Only the real thresholds
    // following the EW switch are restricted to (0, 1].
    constexpr int ew_switch=25;
    if(!std::equal(low+ew_switch,low+n,high+ew_switch)||
       !(budget_min<=loose_budget&&loose_budget<=budget_max&&budget_max<1&&
         budget_low>0&&budget_low<budget_high&&std::isfinite(budget_high))||
       !std::all_of(values+ew_switch+1,values+n-3,[](double v){return std::isfinite(v)&&v>0&&v<=1;})||
       early_low>=early_high||stage_close>=stage_slow||history_good>=history_poor||history_poor>=history_reject)
        throw std::runtime_error("Invalid or rank-inconsistent EW / history thresholds");
    if(low[21]!=high[21]||low[21]<0||high[21]>65535) throw std::runtime_error("Inconsistent -eon_fsi_accel [0,65535]");
    if(low[10]!=high[10]||low[10]<1||high[10]>max_history||(high[11]&&!low[9]))
        throw std::runtime_error("-nonlinear_krylov_history requires -nonlinear_krylov_predict and a consistent depth in 1..6");
    if(low[12]!=high[12]||(high[12]&&!low[9]))
        throw std::runtime_error("-nonlinear_krylov_batched requires consistent Krylov prediction");
    if(low[13]!=high[13]||low[13]<1||high[13]>max_ordinals||(high[14]&&!low[9]))
        throw std::runtime_error("-nonlinear_krylov_ordinals requires -nonlinear_krylov_predict and a consistent count in 1..4");
    if(low[15]!=high[15]||(high[15]&&!low[12]))
        throw std::runtime_error("-nonlinear_krylov_spmm requires consistent batched Krylov prediction");
    if(low[17]!=high[17]||(high[17]&&!low[12]))
        throw std::runtime_error("-nonlinear_krylov_gram requires consistent batched Krylov prediction");
    if(low[22]!=high[22]||low[22]<0||high[22]>4||(high[22]&&(!low[12]||low[10]!=4)))
        throw std::runtime_error("-eon_bipn_history requires a consistent mode 0..4 and batched H4 prediction when enabled");
    if(low[24]!=high[24]||low[24]<0||high[24]>max_history||
       (high[24]&&(!low[0]||!low[9]||!low[12]||!low[18]||high[20]||high[22]||high[23])))
        throw std::runtime_error("Strict history needs guarded batched EW-II without BIPN, depth 1..6 or 0 (off)");
    if(low[23]!=high[23]) throw std::runtime_error("Inconsistent -eon_bipn_mode");
    if(bipn_history||bipn_mode) collective::local_stage(comm,"BIPN physical layout",[&] {
        PetscInt first=0,end=0;
        EONSIM_PETSC(VecGetOwnershipRange(prototype,&first,&end));
        if(!layout||!eligible||!prediction_eligible||layout->begin!=first||layout->owned!=end-first)
            throw std::runtime_error("BIPN requires an unpermuted assembled FSI operator and true residual checks");
        bipn_fields.assign(layout->owned,4);
        constexpr const char* names[]={"velocity","pressure","structure","mesh"};
        for(unsigned char f=0;f<4;++f) {
            const auto field=layout->fields.find(names[f]);
            if(field==layout->fields.end()) throw std::runtime_error("BIPN needs all four FSI field labels");
            for(const auto id:field->second) {
                if(id<first||id>=end||bipn_fields[id-first]!=4)
                    throw std::runtime_error("BIPN fields overlap or contain non-owned rows");
                bipn_fields[id-first]=f;
            }
        }
        split_offsets.clear();
        for(PetscInt i=0;i<layout->owned;++i) {
            const auto field=bipn_fields[i];
            if(field==4) throw std::runtime_error("BIPN fields do not cover all owned rows");
            if(bipn_history&&(bipn_history==4?field>=2:field==1)) split_offsets.push_back(i);
        }
    });
    PetscBool scaled=PETSC_FALSE,nonzero=PETSC_FALSE,knoll=PETSC_FALSE;
    EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scaled));
    EONSIM_PETSC(KSPGetInitialGuessNonzero(ksp,&nonzero)); EONSIM_PETSC(KSPGetInitialGuessKnoll(ksp,&knoll));
    bool other_guess=false;
    for(const char* name:{"-ksp_guess_type","-ksp_fischer_guess"}) {
        PetscBool found=PETSC_FALSE; EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,name,&found));
        other_guess=other_guess||found;
    }
    bool valid=std::equal(low,low+10,high)&&(history_depth==1||(history_depth==2&&predict_newton>0))&&
        capacity>=0&&capacity<=max_recycle&&
        deflation_capacity>=0&&deflation_capacity<=max_recycle&&!(capacity&&deflation_capacity)&&
        std::isfinite(initial_eta)&&std::isfinite(maximum_eta)&&std::isfinite(gamma)&&std::isfinite(alpha)&&
        initial_eta>0&&initial_eta<=maximum_eta&&maximum_eta<1&&gamma>0&&gamma<=1&&alpha>1&&alpha<=2;
    if(requested||capacity||deflation_capacity||predict_newton||predict) valid=valid&&eligible&&!scaled&&type&&
        (std::strcmp(type,KSPFGMRES)==0||std::strcmp(type,KSPPIPEFGMRES)==0);
    if(deflation_capacity) valid=valid&&type&&std::strcmp(type,KSPFGMRES)==0;
    valid=valid&&predict_newton>=0&&predict_newton<=std::numeric_limits<int>::max()&&(!predict_newton||
        (prediction_eligible&&!requested&&!capacity&&!deflation_capacity));
    valid=valid&&low[18]==high[18]&&low[19]==high[19]&&(!staged||guarded)&&
        (!guarded||(prediction_eligible&&requested));
    valid=valid&&low[20]==high[20]&&(!strategy||
        (strategy>=7&&strategy<=9&&requested&&guarded&&staged&&initial_eta<=budget_max&&maximum_eta<=budget_max&&
         (strategy!=9||(predict&&batched))));
    if(requested) valid=valid&&base_rtol>0&&base_rtol<=initial_eta;
    if(predict) valid=valid&&prediction_eligible&&!capacity&&!deflation_capacity&&!predict_newton&&
        low[16]==high[16];
    if(capacity||deflation_capacity||predict_newton||predict) valid=valid&&!nonzero&&!knoll&&!other_guess;
    int invalid=!valid,any=0; collective::check(comm,MPI_Allreduce(&invalid,&any,1,MPI_INT,MPI_MAX,comm));
    if(any&&high[9]) throw std::runtime_error("-nonlinear_krylov_predict requires fresh assembled FGMRES or PIPEFGMRES, original-residual verification, identical options and no competing guess or PETSc EW");
    if(any&&(high[8]!=1||low[8]!=1)) throw std::runtime_error("History depth two requires a consistent eligible step predictor");
    if(any&&(high[7]!=0||low[7]!=0)) throw std::runtime_error("Step prediction requires one consistent positive Newton index, fresh assembled unscaled flexible GMRES with original-residual verification and no competing forcing/guess");
    if(any) throw std::runtime_error("Inexact Newton/recycling requires ordinary fresh Newton, flexible GMRES, identical bounded forcing options, no diagonal scaling or conflicting initial-guess policy; deflation requires fgmres and cannot combine with correction warm starts");
    inexact=requested;
    krylov_predict=predict;
    batched_prediction=batched;
    gram_prediction=gram;
    if(active()) EONSIM_PETSC(VecDuplicate(prototype,residual.put()));
}

void LinearPolicy::reset_forcing(KSP ksp) {
    previous_rhs=0; previous_eta=initial_eta;
    requested_rtol=base_rtol;
    if(inexact) EONSIM_PETSC(KSPSetTolerances(ksp,base_rtol,base_atol,base_dtol,maximum_iterations));
}

void LinearPolicy::begin_solve(KSP ksp) {
    forcing_solves=projections=dot_batches=dot_products=vector_creations=0; seconds=0;
    bipn_extensions=bipn_columns=0;
    history_calls.fill(0);
    gram_batches=gram_fallbacks=spmm_calls=spmm_fallbacks=0;
    if(krylov_predict) for(auto& slot:recent) {
        slot.advance();
    }
    strict=false; terminal_guard=false; first_rhs=0;
    linear_cost=0; iteration_cost=0;
    reset_forcing(ksp);
    if(deflation_capacity) { PC pc=nullptr; EONSIM_PETSC(KSPGetPC(ksp,&pc)); reset_deflated_fgmres_stats(pc); }
}

void LinearPolicy::invalidate_prediction() {
    depth_target.fill(4);
    writing_step=stored_step=0;
    can_predict=selected=keep_previous=have_pair=false;
    for(auto& slot:recent) slot.clear();
}

void LinearPolicy::begin_prediction(MPI_Comm comm,const NonlinearAssemblyPhases& phases,
                                    const std::vector<double>& prescribed) {
    const auto finite=[](const auto& values) {
        return std::all_of(values.begin(),values.end(),[](double value){return std::isfinite(value);});
    };
    const bool eligible=phases.step>0&&phases.attempt==1&&phases.prediction_context&&
        !phases.preconditioner_context.empty()&&finite(*phases.prediction_context)&&
        finite(phases.preconditioner_context)&&finite(prescribed);
    const bool adjacent=eligible&&stored_step>0&&stored_step==phases.step-1&&
        previous_time==phases.preconditioner_context&&previous_prescribed==prescribed&&
        previous_context==phases.prediction_context;
    const int local[]={eligible,adjacent,adjacent&&have_pair};
    int all[3]{};
    if(MPI_Allreduce(local,all,3,MPI_INT,MPI_MIN,comm)!=MPI_SUCCESS)
        throw std::runtime_error("Step prediction context check failed");
    invalidate_prediction();
    prediction_rhs=prediction_residual=-1;
    if(!all[0]) return;
    can_predict=all[1];
    keep_previous=history_depth==2&&can_predict;
    have_pair=all[2];
    writing_step=phases.step;
    previous_time=phases.preconditioner_context;
    previous_prescribed=prescribed;
    previous_context=phases.prediction_context;
}

void LinearPolicy::accept_guess(KSP ksp,Mat a,Vec b,Vec x,PetscReal rhs,bool have_direction) {
    // Prediction is screened against A*x, not the projected Gram estimate.
    // Convergence verification still performs an independent PETSc MatMult.
    auto* product=(accel&4)?NestProduct::find(a):nullptr;
    if(product) {
        Vec y=residual.get();
        product->apply<1>(&x,&y);
    } else EONSIM_PETSC(MatMult(a,x,residual.get()));
    EONSIM_PETSC(VecAXPY(residual.get(),-1.,b));
    PetscReal norm=0;
    EONSIM_PETSC(VecNorm(residual.get(),NORM_2,&norm));
    prediction_rhs=rhs; prediction_residual=norm;
    if(have_direction&&std::isfinite(norm)&&norm<rhs) {
        EONSIM_PETSC(KSPSetInitialGuessNonzero(ksp,PETSC_TRUE));
        ++projections;
    } else EONSIM_PETSC(VecSet(x,0.));
}

void LinearPolicy::finish_cost(MPI_Comm comm,double assembly,double setup) {
    if(strategy!=8||!forcing_solves) return;
    double cost[]={assembly,setup,linear_cost};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,cost,3,MPI_DOUBLE,MPI_MAX,comm));
    assembly_cost=cost[0]; setup_cost=cost[1];
    // An extra correction costs at least one residual/Jacobian and a
    // fraction of a solve. Ignore timing jitter inside the dead band.
    const double per_iteration=cost[2]/std::max<PetscInt>(1,iteration_cost);
    const double extra=(cost[0]+cost[1]+budget_fraction*cost[2])/forcing_solves;
    if(forcing_solves>2||terminal_guard||extra>budget_high*per_iteration) loose_budget*=.5;
    else if(extra<budget_low*per_iteration) loose_budget*=2;
    loose_budget=std::clamp(loose_budget,budget_min,budget_max);
}

void LinearPolicy::adapt_guess(KSP ksp,Vec x,bool accepted) {
    if(prediction_rhs>0&&prediction_residual>=0)
        prediction_ratio=prediction_residual/prediction_rhs;
    if(strategy!=9||ordinal<0||ordinal>=prediction_ordinals) return;
    int& goal=depth_target[ordinal];
    if(depth_used) {
        if(!accepted||!std::isfinite(prediction_ratio)||prediction_ratio>=history_reject) {
            if(accepted) {
                EONSIM_PETSC(KSPSetInitialGuessNonzero(ksp,PETSC_FALSE));
                EONSIM_PETSC(VecSet(x,0.));
                --projections;
            }
            goal=goal<=2?0:goal-2;
        } else if(prediction_ratio<history_good) goal=std::min<int>(prediction_depth,goal+2);
        else if(prediction_ratio>history_poor) goal=std::max(2,goal-2);
    }
    if(!strict&&ordinal==0&&(pc_changed||prediction_ratio>history_poor)) {
        requested_rtol=std::clamp(requested_rtol*history_tighten,base_rtol,maximum_eta);
        previous_eta=requested_rtol;
        tightening=pc_changed?"pc_change":"poor_history";
        EONSIM_PETSC(KSPSetTolerances(ksp,requested_rtol,base_atol,base_dtol,maximum_iterations));
    }
}

void LinearPolicy::before(KSP ksp,Vec b,Vec x) {
    if(!active()) return;
    // EW uses the original RHS, even when a history slot returns immediately.
    used_guess=false; prediction_ratio=1; depth_used=0;
    if(krylov_predict) prediction_rhs=prediction_residual=-1;
    tightening="fixed";
    PetscReal rhs=0;
    if(inexact||capacity||deflation_capacity) EONSIM_PETSC(VecNorm(b,NORM_2,&rhs));
    if(!std::isfinite(rhs)) throw std::runtime_error("Nonfinite inexact Newton right-hand side");
    if(inexact) {
        double eta=initial_eta;
        if(previous_rhs>0) {
            eta=gamma*std::pow(rhs/previous_rhs,alpha);
            // EW-II safeguard avoids an abrupt oversolve after a single
            // unusually successful Newton step; the original tolerance
            // is the lower bound, never a relaxed final acceptance gate.
            const double safeguard=gamma*std::pow(previous_eta,alpha);
            if(safeguard>safeguard_floor) eta=std::max(eta,safeguard);
        }
        requested_rtol=std::clamp(eta,base_rtol,maximum_eta);
        tightening=previous_rhs>0?"ew2":"initial";
        if(!forcing_solves) first_rhs=rhs;
        if(guarded) {
            if(previous_rhs>0&&rhs>=stagnation*previous_rhs) {
                strict=true;
                invalidate_prediction();
                tightening="stagnation";
            } else if(strict) tightening=terminal_guard?"strict_review":"recovery";
            else if(strategy&&ordinal==0&&strategy==8) {
                requested_rtol=std::clamp(loose_budget,base_rtol,maximum_eta);
                tightening="work_budget";
            } else if(strategy&&ordinal==1) {
                const double ratio=rhs/std::max(1.e-300,double(previous_rhs));
                // EW-II plus a bound on the predicted remaining nonlinear defect.
                // Avoid paying for a third assembly on already rapidly converging steps.
                if(rhs<=stage_close*first_rhs||ratio>=stage_slow||strategy==8) {
                    strict=true;
                    tightening="close_or_cost";
                } else {
                    requested_rtol=std::clamp(std::min(requested_rtol,stage_target/ratio),base_rtol,maximum_eta);
                    tightening="scaled_stage2";
                }
            }
            else if(ordinal==1&&!staged&&early&&(rhs<=early_low*first_rhs||rhs>=early_high*previous_rhs)) {
                strict=true;
                tightening="adaptive_strict";
            }
            else if(ordinal>=2||(!staged&&ordinal>0&&rhs<=terminal_ratio*first_rhs)) {
                strict=true;
                tightening="terminal";
            } else if(staged&&ordinal==1) {
                requested_rtol=std::min(requested_rtol,std::max(base_rtol,stage_cap));
                tightening="stage2";
            }
            if(strict) requested_rtol=base_rtol;
        }
        if(rhs==0) { requested_rtol=base_rtol; tightening="zero"; }
        previous_eta=requested_rtol; previous_rhs=rhs; ++forcing_solves;
        EONSIM_PETSC(KSPSetTolerances(ksp,requested_rtol,base_atol,base_dtol,maximum_iterations));
    }
    if(predict_newton||krylov_predict) {
        // Clear the flag even on other Newton ordinals and on a rebuild retry.
        EONSIM_PETSC(KSPSetInitialGuessNonzero(ksp,PETSC_FALSE));
        Vec first=nullptr,second=nullptr;
        if(krylov_predict) {
            if(ordinal<0||ordinal>=prediction_ordinals) return;
            auto& slot=recent[ordinal];
            depth_used=std::min<PetscInt>(slot.count,active_depth());
            if(strategy==9) {
                if(pc_changed) depth_target[ordinal]=std::min(2,depth_target[ordinal]);
                if(!depth_target[ordinal]) { depth_target[ordinal]=2; return; }
                depth_used=std::min<int>(slot.count,depth_target[ordinal]);
            }
            if(batched_prediction&&(depth_used>1||(depth_used==1&&(bipn_history||((accel&1)&&spmm_prediction))))) {
                const auto start=std::chrono::steady_clock::now();
                project_batched(ksp,b,x,slot);
                seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
                return;
            }
            if(depth_used>2) {
                // Older time steps may be almost dependent. Use the same
                // reorthogonalization as recycling, with a stricter rank cut.
                const auto start=std::chrono::steady_clock::now();
                PetscReal rhs=0;
                EONSIM_PETSC(VecNorm(b,NORM_2,&rhs));
                EONSIM_PETSC(VecSet(x,0.));
                if(std::isfinite(rhs)&&rhs>0)
                    project(ksp,b,x,rhs,slot.corrections.data(),depth_used,std::sqrt(PETSC_MACHINE_EPSILON));
                seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
                return;
            }
            if(depth_used) first=slot.corrections[0].get();
            if(depth_used==2) second=slot.corrections[1].get();
            // The very first time step has no prior second correction.
            // Try its first verified update under the new Newton Jacobian.
            if(!first&&ordinal==1&&recent[0].updated) first=recent[0].corrections[0].get();
            if(!first) return;
            depth_used=second?2:1;
        } else {
            if(!selected||!can_predict) return;
            can_predict=false;
            first=previous_step_direction.get();
            if(have_pair) second=older_direction.get();
        }
        const auto start=std::chrono::steady_clock::now();
        EONSIM_PETSC(VecSet(x,0.));
        Mat a=nullptr;
        EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
        EONSIM_PETSC(MatMult(a,first,residual.get()));
        PetscReal image_norm=0,rhs=0;
        EONSIM_PETSC(VecNorm(residual.get(),NORM_2,&image_norm));
        EONSIM_PETSC(VecNorm(b,NORM_2,&rhs));
        prediction_rhs=rhs;
        if(std::isfinite(rhs)&&rhs>0&&std::isfinite(image_norm)&&image_norm>=std::numeric_limits<PetscReal>::min()) {
            EONSIM_PETSC(VecScale(residual.get(),1./image_norm));
            PetscScalar dot=0;
            EONSIM_PETSC(VecDot(b,residual.get(),&dot));
            ++dot_batches; ++dot_products;
            const auto scale=dot/image_norm;
            if(!PetscIsInfOrNanScalar(scale)) {
                EONSIM_PETSC(VecCopy(first,x));
                EONSIM_PETSC(VecScale(x,scale));
                if(second) {
                    // Reapply the current A. Residual contains q1=A*d1/||A*d1||.
                    // Orthogonalize twice and accumulate the matching d1 coefficient.
                    if(!older_image.get()) {
                        EONSIM_PETSC(VecDuplicate(x,older_image.put()));
                        ++vector_creations;
                    }
                    Vec w=older_image.get();
                    EONSIM_PETSC(MatMult(a,second,w));
                    PetscReal original=0,length=0;
                    EONSIM_PETSC(VecNorm(w,NORM_2,&original));
                    if(std::isfinite(original)&&original>std::numeric_limits<PetscReal>::min()) {
                        PetscScalar beta=0;
                        for(int pass=0;pass<2;++pass) {
                            PetscScalar part=0;
                            EONSIM_PETSC(VecDot(w,residual.get(),&part));
                            ++dot_batches; ++dot_products;
                            beta+=part;
                            EONSIM_PETSC(VecAXPY(w,-part,residual.get()));
                        }
                        EONSIM_PETSC(VecNorm(w,NORM_2,&length));
                        if(std::isfinite(length)&&length>std::sqrt(PETSC_MACHINE_EPSILON)*original) {
                            EONSIM_PETSC(VecScale(w,1./length));
                            PetscScalar gamma=0;
                            EONSIM_PETSC(VecDot(b,w,&gamma));
                            ++dot_batches; ++dot_products;
                            gamma/=length;
                            const auto adjust=-gamma*(beta/image_norm);
                            if(!PetscIsInfOrNanScalar(gamma)&&!PetscIsInfOrNanScalar(adjust)) {
                                EONSIM_PETSC(VecAXPY(x,gamma,second));
                                EONSIM_PETSC(VecAXPY(x,adjust,first));
                            }
                        }
                    }
                }
                accept_guess(ksp,a,b,x,rhs,true);
            }
        }
        seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        return;
    }
    if(deflation_capacity) {
        const auto start=std::chrono::steady_clock::now();
        prepare_deflated_fgmres(ksp,b,x);
        seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        return;
    }
    if(!capacity) return;
    const auto start=std::chrono::steady_clock::now();
    EONSIM_PETSC(KSPSetInitialGuessNonzero(ksp,PETSC_FALSE));
    EONSIM_PETSC(VecSet(x,0.));
    if(rhs>0&&!basis.empty())
        project(ksp,b,x,rhs,basis.data(),static_cast<PetscInt>(basis.size()),128*std::numeric_limits<double>::epsilon());
    seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
}

// For retained corrections D, factor A*D = Q*R with two passes of classical
// Gram-Schmidt. Keeping the small R avoids constructing D*inv(R) explicitly
// and updating a second distributed vector on every orthogonalization pass.
void LinearPolicy::project_batched(KSP ksp,Vec b,Vec x,const Recent& slot) {
    Mat a=nullptr;
    EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
    EONSIM_PETSC(VecSet(x,0.));
    Vec q[max_columns]{},d[max_columns]{},ad[max_columns]{};
    PetscScalar r[max_columns][max_columns]{},weights[max_columns]{};
    PetscInt used=0;
    PetscReal rhs=0;
    // The current H4 span is retained. Adding Pi_f*d gives independent
    // coefficients for f and its complement, since d = Pi_f*d + (I-Pi_f)*d.
    // Do not alter depth_used: it counts real history samples for forcing.
    constexpr PetscInt extras[]={0,1,2,4,2};
    const PetscInt extra=std::min(depth_used,extras[bipn_history]);
    const PetscInt columns=depth_used+extra;
    for(PetscInt i=0;i<depth_used;++i) d[i]=slot.corrections[i].get();
    if(extra) {
        ++bipn_extensions;
        bipn_columns+=extra;
        for(PetscInt i=0;i<extra;++i) {
            auto& direction=split_directions[i];
            if(!direction.get()) {
                EONSIM_PETSC(VecDuplicate(x,direction.put()));
                ++vector_creations;
            }
            d[depth_used+i]=direction.get();
            const PetscScalar* src=nullptr;
            PetscScalar* dst=nullptr;
            EONSIM_PETSC(VecGetArrayRead(d[i],&src));
            EONSIM_PETSC(VecGetArrayWrite(direction.get(),&dst));
            std::fill_n(dst,bipn_fields.size(),PetscScalar(0));
            for(auto row:split_offsets) dst[row]=src[row];
            EONSIM_PETSC(VecRestoreArrayWrite(direction.get(),&dst));
            EONSIM_PETSC(VecRestoreArrayRead(d[i],&src));
        }
    }
    for(PetscInt i=0;i<columns;++i) {
        if(static_cast<std::size_t>(i)==images.size()) {
            images.emplace_back();
            EONSIM_PETSC(VecDuplicate(x,images.back().put()));
            ++vector_creations;
        }
        ad[i]=images[i].get();
    }
    const bool fused=spmm_prediction&&(columns==HistoryProduct::width||(accel&1)||extra);
    if(fused&&spmm_prediction->apply(a,d,ad,columns)) {
        ++spmm_calls;
        ++history_calls[columns-1];
    } else {
        if(fused) ++spmm_fallbacks;
        for(PetscInt i=0;i<columns;++i) EONSIM_PETSC(MatMult(a,d[i],ad[i]));
    }
    if(gram_prediction) {
        if(history_gram(*this,ksp,a,b,x,columns,d,ad)) return;
        ++gram_fallbacks;
    }
    for(PetscInt i=0;i<columns;++i) {
        Vec v=ad[i];
        // Batch the original column norm with its first projection, or with
        // the RHS norm on startup. Finish all operations before any rank drop.
        PetscReal original=0;
        PetscScalar part[max_columns]{};
        EONSIM_PETSC(VecNormBegin(v,NORM_2,&original));
        if(!i) EONSIM_PETSC(VecNormBegin(b,NORM_2,&rhs));
        if(used) EONSIM_PETSC(VecMDotBegin(v,used,q,part));
        EONSIM_PETSC(VecNormEnd(v,NORM_2,&original));
        if(!i) EONSIM_PETSC(VecNormEnd(b,NORM_2,&rhs));
        if(used) EONSIM_PETSC(VecMDotEnd(v,used,q,part));
        if(!std::isfinite(rhs)||rhs<=0) return;
        if(!std::isfinite(original)||original<std::numeric_limits<PetscReal>::min()) continue;
        PetscReal length=original;
        if(used) {
            for(int pass=0;pass<2;++pass) {
                if(pass) EONSIM_PETSC(VecMDot(v,used,q,part));
                ++dot_batches; dot_products+=used;
                for(PetscInt j=0;j<used;++j) {
                    r[j][used]=pass?r[j][used]+part[j]:part[j];
                    part[j]=-part[j];
                }
                EONSIM_PETSC(VecMAXPY(v,used,part,q));
            }
            // Compute this norm directly to preserve the rank test when
            // consecutive steps give nearly linearly dependent corrections.
            EONSIM_PETSC(VecNorm(v,NORM_2,&length));
            if(!std::isfinite(length)||length<std::numeric_limits<PetscReal>::min()||
               length<=std::sqrt(PETSC_MACHINE_EPSILON)*original) continue;
        }
        EONSIM_PETSC(VecScale(v,1./length));
        q[used]=v; d[used]=d[i];
        r[used][used]=length;
        ++used;
    }
    if(!used) return;
    EONSIM_PETSC(VecMDot(b,used,q,weights));
    ++dot_batches; dot_products+=used;
    for(PetscInt i=used;i-- >0;) {
        for(PetscInt j=i+1;j<used;++j) weights[i]-=r[i][j]*weights[j];
        weights[i]/=r[i][i];
        if(PetscIsInfOrNanScalar(weights[i])) return;
    }
    EONSIM_PETSC(VecMAXPY(x,used,weights,d));
    // Solving with R can amplify cancellation. Retain the same independent
    // check of ||A*x-b|| and zero-start fallback as the paired-vector path.
    accept_guess(ksp,a,b,x,rhs,true);
}

void LinearPolicy::project(KSP ksp,Vec b,Vec x,PetscReal rhs,const PetscOwner<Vec,VecDestroy>* history,
                           PetscInt count,double rank_tolerance) {
    Mat a=nullptr; EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
    const auto used=project_current(a,b,x,history,count,rank_tolerance,krylov_predict);
    // Reject a numerically harmful projection; this is only a starting
    // guess, so zero is always a safe fallback for the same equations.
    accept_guess(ksp,a,b,x,rhs,used>0);
}

void LinearPolicy::after(KSP ksp,Vec b,Vec x) {
    if(!active()) return;
    if(predict_newton&&!selected) return;
    if(krylov_predict&&(ordinal<0||ordinal>=prediction_ordinals)) return;
    KSPConvergedReason reason; EONSIM_PETSC(KSPGetConvergedReason(ksp,&reason));
    if(reason>0) {
        if(krylov_predict) {
            // The mandatory current-operator convergence guard already checked
            // this correction against max(atol, rtol*||b||). Avoid another SpMV.
            const auto start=std::chrono::steady_clock::now();
            auto& slot=recent[ordinal];
            if(slot.push(x,std::max(prediction_depth,strict_depth))) ++vector_creations;
            seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            return;
        }
        Mat a=nullptr; EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
        EONSIM_PETSC(MatMult(a,x,residual.get())); EONSIM_PETSC(VecAXPY(residual.get(),-1.,b));
        PetscReal error=0,rhs=0;
        EONSIM_PETSC(VecNorm(residual.get(),NORM_2,&error)); EONSIM_PETSC(VecNorm(b,NORM_2,&rhs));
        const double limit=std::max(base_atol,requested_rtol*rhs);
        if(!std::isfinite(error)||!std::isfinite(rhs)||!std::isfinite(limit)||
           error>limit)
            throw std::runtime_error("Inexact/recycled correction failed current-operator true residual gate");
        if(predict_newton) {
            // Only a verified correction on an adjacent trajectory may
            // promote its predecessor. A missing ordinal breaks the chain.
            have_pair=keep_previous;
            if(keep_previous) std::swap(previous_step_direction,older_direction);
            keep_previous=false;
            if(!previous_step_direction.get()) {
                EONSIM_PETSC(VecDuplicate(x,previous_step_direction.put()));
                ++vector_creations;
            }
            EONSIM_PETSC(VecCopy(x,previous_step_direction.get()));
            stored_step=writing_step;
            selected=false;
        }
        if(deflation_capacity) {
            const auto start=std::chrono::steady_clock::now();
            complete_deflated_fgmres(ksp,x);
            seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        }
        if(capacity) {
            const auto start=std::chrono::steady_clock::now();
            // Keep recent independent correction directions, with bounded
            // distributed vector storage. Failure retires the workspace.
            const bool full=basis.size()==static_cast<std::size_t>(capacity);
            if(!candidate.get()) { EONSIM_PETSC(VecDuplicate(x,candidate.put())); ++vector_creations; }
            EONSIM_PETSC(VecCopy(x,candidate.get()));
            PetscReal original=0; EONSIM_PETSC(VecNorm(candidate.get(),NORM_2,&original));
            VecHandles kept{};
            PetscInt count=0;
            for(std::size_t i=full?1:0;i<basis.size();++i) kept[count++]=basis[i].get();
            subtract_projection(candidate.get(),kept.data(),count);
            PetscReal norm=0; EONSIM_PETSC(VecNorm(candidate.get(),NORM_2,&norm));
            if(std::isfinite(norm)&&norm>128*std::numeric_limits<double>::epsilon()*original&&norm>0) {
                EONSIM_PETSC(VecScale(candidate.get(),1./norm));
                PetscOwner<Vec,VecDestroy> spare;
                if(full) { spare=std::move(basis.front()); basis.erase(basis.begin()); }
                basis.push_back(std::move(candidate)); candidate=std::move(spare);
            }
            seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
        }
    }
    if(inexact) EONSIM_PETSC(KSPSetTolerances(ksp,base_rtol,base_atol,base_dtol,maximum_iterations));
}
}
