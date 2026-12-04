#include "linear_policy.hpp"
#include "eonsim/deflated_fgmres.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace eonsim::nonlinear_detail {
void LinearPolicy::initialize(MPI_Comm comm,KSP ksp,Vec prototype,bool eligible) {
        PetscBool requested=PETSC_FALSE;
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_inexact_newton",&requested,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_krylov_recycle",&capacity,nullptr));
        EONSIM_PETSC(PetscOptionsGetInt(nullptr,nullptr,"-nonlinear_krylov_deflation",&deflation_capacity,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_forcing_initial",&initial_eta,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_forcing_max",&maximum_eta,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_forcing_gamma",&gamma,nullptr));
        EONSIM_PETSC(PetscOptionsGetReal(nullptr,nullptr,"-nonlinear_forcing_alpha",&alpha,nullptr));
        EONSIM_PETSC(KSPGetTolerances(ksp,&base_rtol,&base_atol,&base_dtol,&maximum_iterations));
        const double values[]={double(requested),double(capacity),initial_eta,maximum_eta,gamma,alpha,double(deflation_capacity)};
        double low[7]{},high[7]{};
        MPI_Allreduce(values,low,7,MPI_DOUBLE,MPI_MIN,comm);
        MPI_Allreduce(values,high,7,MPI_DOUBLE,MPI_MAX,comm);
        KSPType type=nullptr; PetscBool scaled=PETSC_FALSE,nonzero=PETSC_FALSE,knoll=PETSC_FALSE;
        EONSIM_PETSC(KSPGetType(ksp,&type)); EONSIM_PETSC(KSPGetDiagonalScale(ksp,&scaled));
        EONSIM_PETSC(KSPGetInitialGuessNonzero(ksp,&nonzero)); EONSIM_PETSC(KSPGetInitialGuessKnoll(ksp,&knoll));
        bool other_guess=false;
        for(const char* name:{"-ksp_guess_type","-ksp_fischer_guess"}) {
            PetscBool found=PETSC_FALSE; EONSIM_PETSC(PetscOptionsHasName(nullptr,nullptr,name,&found));
            other_guess=other_guess||found;
        }
        bool valid=std::equal(low,low+7,high)&&capacity>=0&&capacity<=32&&
            deflation_capacity>=0&&deflation_capacity<=32&&!(capacity&&deflation_capacity)&&
            std::isfinite(initial_eta)&&std::isfinite(maximum_eta)&&std::isfinite(gamma)&&std::isfinite(alpha)&&
            initial_eta>0&&initial_eta<=maximum_eta&&maximum_eta<1&&gamma>0&&gamma<=1&&alpha>1&&alpha<=2;
        if(requested||capacity||deflation_capacity) valid=valid&&eligible&&!scaled&&type&&
            (std::strcmp(type,KSPFGMRES)==0||std::strcmp(type,KSPPIPEFGMRES)==0);
        if(deflation_capacity) valid=valid&&type&&std::strcmp(type,KSPFGMRES)==0;
        if(requested) valid=valid&&base_rtol>0&&base_rtol<=initial_eta;
        if(capacity||deflation_capacity) valid=valid&&!nonzero&&!knoll&&!other_guess;
        int invalid=!valid,any=0; MPI_Allreduce(&invalid,&any,1,MPI_INT,MPI_MAX,comm);
        if(any) throw std::runtime_error("Inexact Newton/recycling requires ordinary fresh Newton, flexible GMRES, identical bounded forcing options, no diagonal scaling or conflicting initial-guess policy; deflation requires fgmres and cannot combine with correction warm starts");
        inexact=requested;
        if(active()) EONSIM_PETSC(VecDuplicate(prototype,residual.put()));
    }

void LinearPolicy::reset_forcing(KSP ksp) {
        previous_rhs=0; previous_eta=initial_eta;
        requested_rtol=base_rtol;
        if(inexact) EONSIM_PETSC(KSPSetTolerances(ksp,base_rtol,base_atol,base_dtol,maximum_iterations));
    }

void LinearPolicy::begin_solve(KSP ksp) {
        forcing_solves=projections=0; seconds=0;
        reset_forcing(ksp);
        if(deflation_capacity) { PC pc=nullptr; EONSIM_PETSC(KSPGetPC(ksp,&pc)); reset_deflated_fgmres_stats(pc); }
    }

void LinearPolicy::before(KSP ksp,Vec b,Vec x) {
        if(!active()) return;
        PetscReal rhs=0; EONSIM_PETSC(VecNorm(b,NORM_2,&rhs));
        if(!std::isfinite(rhs)) throw std::runtime_error("Nonfinite inexact Newton right-hand side");
        if(inexact) {
            double eta=initial_eta;
            if(previous_rhs>0) {
                eta=gamma*std::pow(rhs/previous_rhs,alpha);
                // EW-II safeguard avoids an abrupt oversolve after a single
                // unusually successful Newton step; the original tolerance
                // is the lower bound, never a relaxed final acceptance gate.
                const double safeguard=gamma*std::pow(previous_eta,alpha);
                if(safeguard>.1) eta=std::max(eta,safeguard);
            }
            requested_rtol=std::clamp(eta,base_rtol,maximum_eta);
            previous_eta=requested_rtol; previous_rhs=rhs; ++forcing_solves;
            EONSIM_PETSC(KSPSetTolerances(ksp,requested_rtol,base_atol,base_dtol,maximum_iterations));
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
        if(rhs>0&&!basis.empty()) {
            Mat a=nullptr; EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
            std::vector<PetscOwner<Vec,VecDestroy>> directions,images;
            for(const auto& stored:basis) {
                PetscOwner<Vec,VecDestroy> u,c;
                EONSIM_PETSC(VecDuplicate(x,u.put())); EONSIM_PETSC(VecDuplicate(x,c.put()));
                EONSIM_PETSC(VecCopy(stored.get(),u.get())); EONSIM_PETSC(MatMult(a,u.get(),c.get()));
                PetscReal original=0; EONSIM_PETSC(VecNorm(c.get(),NORM_2,&original));
                if(!std::isfinite(original)) throw std::runtime_error("Nonfinite current recycled operator image");
                for(int pass=0;pass<2;++pass) for(std::size_t i=0;i<images.size();++i) {
                    PetscScalar coefficient=0; EONSIM_PETSC(VecDot(images[i].get(),c.get(),&coefficient));
                    EONSIM_PETSC(VecAXPY(c.get(),-coefficient,images[i].get()));
                    EONSIM_PETSC(VecAXPY(u.get(),-coefficient,directions[i].get()));
                }
                PetscReal norm=0; EONSIM_PETSC(VecNorm(c.get(),NORM_2,&norm));
                if(!std::isfinite(norm)) throw std::runtime_error("Nonfinite orthogonalized recycled operator image");
                if(norm<=128*std::numeric_limits<double>::epsilon()*original||norm==0) continue;
                EONSIM_PETSC(VecScale(c.get(),1./norm)); EONSIM_PETSC(VecScale(u.get(),1./norm));
                PetscScalar coefficient=0; EONSIM_PETSC(VecDot(c.get(),b,&coefficient));
                EONSIM_PETSC(VecAXPY(x,coefficient,u.get()));
                directions.push_back(std::move(u)); images.push_back(std::move(c));
            }
            // Reject a numerically harmful projection; this is only a starting
            // guess, so zero is always a safe fallback for the same equations.
            EONSIM_PETSC(MatMult(a,x,residual.get())); EONSIM_PETSC(VecAXPY(residual.get(),-1.,b));
            PetscReal norm=0; EONSIM_PETSC(VecNorm(residual.get(),NORM_2,&norm));
            if(std::isfinite(norm)&&norm<rhs&&!images.empty()) {
                EONSIM_PETSC(KSPSetInitialGuessNonzero(ksp,PETSC_TRUE)); ++projections;
            } else EONSIM_PETSC(VecSet(x,0.));
        }
        seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    }

void LinearPolicy::after(KSP ksp,Vec b,Vec x) {
        if(!active()) return;
        KSPConvergedReason reason; EONSIM_PETSC(KSPGetConvergedReason(ksp,&reason));
        if(reason>0) {
            Mat a=nullptr; EONSIM_PETSC(KSPGetOperators(ksp,&a,nullptr));
            EONSIM_PETSC(MatMult(a,x,residual.get())); EONSIM_PETSC(VecAXPY(residual.get(),-1.,b));
            PetscReal error=0,rhs=0;
            EONSIM_PETSC(VecNorm(residual.get(),NORM_2,&error)); EONSIM_PETSC(VecNorm(b,NORM_2,&rhs));
            const double limit=std::max(base_atol,requested_rtol*rhs);
            if(!std::isfinite(error)||!std::isfinite(rhs)||!std::isfinite(limit)||
               error>limit)
                throw std::runtime_error("Inexact/recycled correction failed current-operator true residual gate");
            if(deflation_capacity) {
                const auto start=std::chrono::steady_clock::now();
                complete_deflated_fgmres(ksp,x);
                seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            }
            if(capacity) {
                const auto start=std::chrono::steady_clock::now();
                // Keep recent independent correction directions, with bounded
                // distributed vector storage. Failure retires the workspace.
                if(basis.size()==static_cast<std::size_t>(capacity)) basis.erase(basis.begin());
                PetscOwner<Vec,VecDestroy> candidate;
                EONSIM_PETSC(VecDuplicate(x,candidate.put())); EONSIM_PETSC(VecCopy(x,candidate.get()));
                PetscReal original=0; EONSIM_PETSC(VecNorm(candidate.get(),NORM_2,&original));
                for(int pass=0;pass<2;++pass) for(const auto& q:basis) {
                    PetscScalar coefficient=0; EONSIM_PETSC(VecDot(q.get(),candidate.get(),&coefficient));
                    EONSIM_PETSC(VecAXPY(candidate.get(),-coefficient,q.get()));
                }
                PetscReal norm=0; EONSIM_PETSC(VecNorm(candidate.get(),NORM_2,&norm));
                if(std::isfinite(norm)&&norm>128*std::numeric_limits<double>::epsilon()*original&&norm>0) {
                    EONSIM_PETSC(VecScale(candidate.get(),1./norm)); basis.push_back(std::move(candidate));
                }
                seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
            }
        }
        if(inexact) EONSIM_PETSC(KSPSetTolerances(ksp,base_rtol,base_atol,base_dtol,maximum_iterations));
    }

} // namespace eonsim::nonlinear_detail
