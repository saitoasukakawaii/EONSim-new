#include "linear_policy.hpp"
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
constexpr PetscInt max_recycle=32;
using VecHandles=std::array<Vec,max_recycle>;
using DotValues=std::array<PetscScalar,max_recycle>;
}

bool LinearPolicy::active() const { return inexact||capacity>0||deflation_capacity>0; }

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
    bool valid=std::equal(low,low+7,high)&&capacity>=0&&capacity<=max_recycle&&
        deflation_capacity>=0&&deflation_capacity<=max_recycle&&!(capacity&&deflation_capacity)&&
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
    forcing_solves=projections=dot_batches=dot_products=vector_creations=0; seconds=0;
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
        VecHandles u_basis{},c_basis{};
        PetscInt used=0;
        for(const auto& stored:basis) {
            if(static_cast<std::size_t>(used)==directions.size()) {
                directions.emplace_back(); images.emplace_back();
                EONSIM_PETSC(VecDuplicate(x,directions.back().put()));
                EONSIM_PETSC(VecDuplicate(x,images.back().put()));
                vector_creations+=2;
            }
            const Vec u=directions[used].get(),c=images[used].get();
            EONSIM_PETSC(VecCopy(stored.get(),u)); EONSIM_PETSC(MatMult(a,u,c));
            PetscReal original=0; EONSIM_PETSC(VecNorm(c,NORM_2,&original));
            if(!std::isfinite(original)) throw std::runtime_error("Nonfinite current recycled operator image");
            subtract_projection(c,c_basis.data(),used,u,u_basis.data());
            PetscReal norm=0; EONSIM_PETSC(VecNorm(c,NORM_2,&norm));
            if(!std::isfinite(norm)) throw std::runtime_error("Nonfinite orthogonalized recycled operator image");
            if(norm<=128*std::numeric_limits<double>::epsilon()*original||norm==0) continue;
            EONSIM_PETSC(VecScale(c,1./norm)); EONSIM_PETSC(VecScale(u,1./norm));
            c_basis[used]=c; u_basis[used]=u; ++used;
        }
        if(used) {
            DotValues coefficients{};
            EONSIM_PETSC(VecMDot(b,used,c_basis.data(),coefficients.data()));
            ++dot_batches; dot_products+=used;
            EONSIM_PETSC(VecMAXPY(x,used,coefficients.data(),u_basis.data()));
        }
        // Reject a numerically harmful projection; this is only a starting
        // guess, so zero is always a safe fallback for the same equations.
        EONSIM_PETSC(MatMult(a,x,residual.get())); EONSIM_PETSC(VecAXPY(residual.get(),-1.,b));
        PetscReal norm=0; EONSIM_PETSC(VecNorm(residual.get(),NORM_2,&norm));
        if(std::isfinite(norm)&&norm<rhs&&used>0) {
            EONSIM_PETSC(KSPSetInitialGuessNonzero(ksp,PETSC_TRUE)); ++projections;
        } else EONSIM_PETSC(VecSet(x,0.));
    }
    seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
}

// Twice-applied classical Gram-Schmidt batches all independent dot products in
// each pass. Apply identical coefficients to paired directions to preserve A*u=c.
void LinearPolicy::subtract_projection(Vec v,Vec* orthogonal,PetscInt count,Vec paired,Vec* partners) {
    if(!count) return;
    DotValues coefficients{};
    for(int pass=0;pass<2;++pass) {
        EONSIM_PETSC(VecMDot(v,count,orthogonal,coefficients.data()));
        ++dot_batches; dot_products+=count;
        for(PetscInt i=0;i<count;++i) coefficients[i]=-coefficients[i];
        EONSIM_PETSC(VecMAXPY(v,count,coefficients.data(),orthogonal));
        if(paired) EONSIM_PETSC(VecMAXPY(paired,count,coefficients.data(),partners));
    }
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
