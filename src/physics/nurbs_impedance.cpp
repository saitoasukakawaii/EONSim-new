#include "nurbs_impedance.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::iga::detail {

void ImpedancePc::begin_step(MPI_Comm comm,Vec prototype,const std::vector<unsigned char>& fixed,
                             const std::vector<int>& tags,std::vector<FixedOutlet>& outlets) {
    comm_=comm;
    updates_=applications_=0;
    ready_=false;
    PetscBool active=PETSC_TRUE;
    if(!tags.empty()) {
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-nurbs_rcr_pc",&active,nullptr));
        int modes=active?1:2;
        collective::check(comm_,MPI_Allreduce(MPI_IN_PLACE,&modes,1,MPI_INT,MPI_BOR,comm_));
        if(modes==3) throw std::invalid_argument("Inconsistent NURBS impedance PC option");
    }
    const auto n=active?tags.size():0;
    if(n && n>static_cast<std::size_t>(std::numeric_limits<int>::max())/2/n)
        throw std::length_error("NURBS RCR dense reduction exceeds MPI count range");
    if(!n) {
        support_.clear();
        responses_.clear();
        handles_.clear();
        input_={};
        return;
    }
    collective::local_stage(comm_,"Allocate NURBS port responses",[&] {
        support_.resize(n);
        responses_.resize(n);
        handles_.resize(n);
        gram_.resize(2*n*n);
        rhs_.resize(n);
        negative_.resize(n);
        dense_.resize(static_cast<PetscInt>(n));
    });
    if(!input_.get()) EONSIM_PETSC(VecDuplicate(prototype,input_.put()));
    for(std::size_t i=0;i<n;++i) {
        if(!responses_[i].get()) EONSIM_PETSC(VecDuplicate(prototype,responses_[i].put()));
        handles_[i]=responses_[i].get();
        const Vec v=input_.get();
        EONSIM_PETSC(VecSet(v,0.));
        for(auto& outlet:outlets) if(outlet.tag()==tags[i]) outlet.insert_column(v);
        EONSIM_PETSC(VecAssemblyBegin(v));
        EONSIM_PETSC(VecAssemblyEnd(v));
        collective::local_stage(comm_,"Extract owner NURBS port weights",[&] {
            auto& entries=support_[i];
            entries.clear();
            const PetscScalar* w=nullptr;
            EONSIM_PETSC(VecGetArrayRead(v,&w));
            try {
                for(std::size_t j=0;j<fixed.size();++j) if(!fixed[j] && w[j]!=0.) {
                    if(!std::isfinite(w[j])) throw std::invalid_argument("Nonfinite NURBS port weight");
                    entries.emplace_back(static_cast<PetscInt>(j),w[j]);
                }
            } catch(...) {
                (void)VecRestoreArrayRead(v,&w);
                throw;
            }
            EONSIM_PETSC(VecRestoreArrayRead(v,&w));
        });
    }
}

Vec ImpedancePc::column(PetscInt i) {
    const Vec v=input_.get();
    EONSIM_PETSC(VecSet(v,0.));
    PetscScalar* values=nullptr;
    EONSIM_PETSC(VecGetArray(v,&values));
    for(const auto& [row,w]:support_[i]) values[row]=w;
    EONSIM_PETSC(VecRestoreArray(v,&values));
    return v;
}

void ImpedancePc::factor() {
    // S = I + U^T W. Keep all cross-port entries and accumulate their
    // absolute bounds in the same reduction to detect cancellation.
    const auto n=support_.size(),square=n*n;
    std::fill(gram_.begin(),gram_.end(),0.);
    for(std::size_t j=0;j<n;++j) {
        const PetscScalar* y=nullptr;
        EONSIM_PETSC(VecGetArrayRead(handles_[j],&y));
        for(std::size_t i=0;i<n;++i) {
            long double dot=0.,bound=0.;
            for(const auto& [row,w]:support_[i]) {
                const long double t=static_cast<long double>(w)*y[row];
                dot+=t;
                bound+=std::abs(t);
            }
            gram_[i*n+j]=static_cast<double>(dot);
            gram_[square+i*n+j]=static_cast<double>(bound);
        }
        EONSIM_PETSC(VecRestoreArrayRead(handles_[j],&y));
    }
    collective::check(comm_,MPI_Allreduce(MPI_IN_PLACE,gram_.data(),static_cast<int>(gram_.size()),
                                           MPI_DOUBLE,MPI_SUM,comm_));
    for(std::size_t i=0;i<n;++i) {
        gram_[i*n+i]+=1.;
        gram_[square+i*n+i]+=1.;
    }
    dense_.factor(gram_);
    ready_=true;
    ++updates_;
}

void ImpedancePc::correct(Vec y) {
    // y <- y - W S^{-1} U^T y. One short reduction per outer PC apply.
    const PetscScalar* values=nullptr;
    EONSIM_PETSC(VecGetArrayRead(y,&values));
    for(std::size_t i=0;i<support_.size();++i) {
        long double dot=0.;
        for(const auto& [row,w]:support_[i]) dot+=static_cast<long double>(w)*values[row];
        rhs_[i]=static_cast<double>(dot);
    }
    EONSIM_PETSC(VecRestoreArrayRead(y,&values));
    collective::check(comm_,MPI_Allreduce(MPI_IN_PLACE,rhs_.data(),static_cast<int>(rhs_.size()),
                                           MPI_DOUBLE,MPI_SUM,comm_));
    if(!dense_.solve(rhs_,negative_)) throw LinearSolveFailure("Invalid NURBS port correction");
    EONSIM_PETSC(VecMAXPY(y,size(),negative_.data(),handles_.data()));
    ++applications_;
}

void ImpedancePc::report(FsiStepResult& result) const {
    result.rcr_pc_updates=updates_;
    result.rcr_pc_responses=size()*updates_;
    result.rcr_pc_applications=applications_;
}
} // namespace eonsim::iga::detail
