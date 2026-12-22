#pragma once
/** @file Distributed pressure corrections for the fixed-mesh stabilized fluid operator. */
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include <cmath>

namespace eonsim::fluid_detail {
using Coupling=FluidConfig::Coupling;
inline const char* coupling_name(Coupling method) {
    switch(method) {
    case Coupling::monolithic: return "monolithic";
    case Coupling::piso: return "piso";
    case Coupling::simple: return "simple";
    case Coupling::chorin: return "chorin";
    case Coupling::ipcs: return "ipcs";
    case Coupling::ripcs: return "ripcs";
    }
    throw std::runtime_error("Invalid fluid coupling");
}

using BlockVector=PetscOwner<Vec,VecDestroy>;
using BlockMatrix=PetscOwner<Mat,MatDestroy>;
inline BlockVector duplicate(Vec v) {
    BlockVector result;
    EONSIM_PETSC(VecDuplicate(v,result.put()));
    return result;
}

/// Keep a factorization for all pressure correctors of one frozen tangent.
/// Options are scoped independently, so a monolithic PC cannot replace a step.
class BlockSolver {
    PetscOwner<KSP,KSPDestroy> ksp_;
    Mat matrix_;
    std::string prefix_;
public:
    BlockSolver(MPI_Comm comm,Mat matrix,const char* prefix,Mat preconditioner=nullptr):matrix_(matrix),prefix_(prefix) {
        EONSIM_PETSC(KSPCreate(comm,ksp_.put()));
        auto ksp=ksp_.get();
        EONSIM_PETSC(KSPSetOptionsPrefix(ksp,prefix));
        Mat pc_matrix=preconditioner?preconditioner:matrix;
        EONSIM_PETSC(KSPSetOperators(ksp,matrix,pc_matrix));
        EONSIM_PETSC(KSPSetType(ksp,preconditioner?KSPFGMRES:KSPPREONLY));
        PC pc;
        EONSIM_PETSC(KSPGetPC(ksp,&pc));
        EONSIM_PETSC(PCSetType(pc,PCLU));
        PetscBool mumps=PETSC_FALSE;
        EONSIM_PETSC(MatGetFactorAvailable(pc_matrix,MATSOLVERMUMPS,MAT_FACTOR_LU,&mumps));
        if(mumps) EONSIM_PETSC(PCFactorSetMatSolverType(pc,MATSOLVERMUMPS));
        EONSIM_PETSC(KSPSetTolerances(ksp,preconditioner?1e-13:1e-11,preconditioner?1e-16:1e-14,PETSC_DEFAULT,PETSC_DEFAULT));
        EONSIM_PETSC(KSPSetFromOptions(ksp));
    }
    KSP get() const {return ksp_.get();}
    PetscInt solve(Vec rhs,Vec delta) const {
        auto ksp=ksp_.get();
        EONSIM_PETSC(VecZeroEntries(delta));
        EONSIM_PETSC(KSPSolve(ksp,rhs,delta));
        KSPConvergedReason reason;
        PetscInt count;
        EONSIM_PETSC(KSPGetConvergedReason(ksp,&reason));
        EONSIM_PETSC(KSPGetIterationNumber(ksp,&count));
        if(reason<=0) throw LinearSolveFailure(prefix_+" subsolve failed, KSP reason="+std::to_string(reason));
        // PREONLY with a non-factor PC can return success without solving.
        auto work=duplicate(rhs);
        EONSIM_PETSC(MatMult(matrix_,delta,work.get()));
        EONSIM_PETSC(VecAXPY(work.get(),-1.,rhs));
        PetscReal error,size,rtol,atol;
        EONSIM_PETSC(VecNorm(work.get(),NORM_2,&error));
        EONSIM_PETSC(VecNorm(rhs,NORM_2,&size));
        EONSIM_PETSC(KSPGetTolerances(ksp,&rtol,&atol,nullptr,nullptr));
        if(!std::isfinite(error)||!std::isfinite(size)||error>atol+rtol*size)
            throw LinearSolveFailure(prefix_+" subsolve failed true residual check");
        return count;
    }
};

/// IS order follows make_field_layout, including ranks with no local cells.
class PressureCorrection {
    MPI_Comm comm_;
    PetscOwner<IS,ISDestroy> u_,p_;
    const FluidConfig& config_;
    const std::size_t depth_;
    static BlockMatrix block(Mat j,IS rows,IS columns) {
        BlockMatrix result;
        EONSIM_PETSC(MatCreateSubMatrix(j,rows,columns,MAT_INITIAL_MATRIX,result.put()));
        return result;
    }
    static BlockVector field(Vec x,IS indices) {
        Vec part;
        EONSIM_PETSC(VecGetSubVector(x,indices,&part));
        auto result=duplicate(part);
        EONSIM_PETSC(VecCopy(part,result.get()));
        EONSIM_PETSC(VecRestoreSubVector(x,indices,&part));
        return result;
    }
    static void add(Vec x,IS indices,Vec delta,double factor=1.) {
        Vec part;
        EONSIM_PETSC(VecGetSubVector(x,indices,&part));
        EONSIM_PETSC(VecAXPY(part,factor,delta));
        EONSIM_PETSC(VecRestoreSubVector(x,indices,&part));
    }
    // R' = [A G; B C]. Use the actual SUPG/PSPG derivatives, including C.
    // Form H G and S = C - B H G, never A^{-1} or a global dense operator.
    struct Correction {
        BlockMatrix hg,s;
        Correction(Mat g,Mat b,Mat c,Vec h) {
            EONSIM_PETSC(MatDuplicate(g,MAT_COPY_VALUES,hg.put()));
            EONSIM_PETSC(MatDiagonalScale(hg.get(),h,nullptr));
            EONSIM_PETSC(MatMatMult(b,hg.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,s.put()));
            EONSIM_PETSC(MatScale(s.get(),-1.));
            EONSIM_PETSC(MatAXPY(s.get(),1.,c,DIFFERENT_NONZERO_PATTERN));
        }
    };
    // Restarted Anderson mixing of the outer pressure iteration. The norm
    // uses only pressure increments (no mixing of Pa and m/s). Apply the
    // same affine combination to the paired velocity and pressure states.
    // Store QR directions and their images instead of normal equations.
    struct Direction { BlockVector pressure,state; };
    std::vector<Direction> basis_;
    BlockVector previous_dp_,previous_state_;
    void mix(Vec dp,Vec x) {
        if(!depth_) return;
        if(!previous_dp_.get()) {
            previous_dp_=duplicate(dp);
            previous_state_=duplicate(x);
            EONSIM_PETSC(VecCopy(dp,previous_dp_.get()));
            EONSIM_PETSC(VecCopy(x,previous_state_.get()));
            return;
        }
        if(basis_.size()==depth_) basis_.clear();
        auto q=duplicate(dp),y=duplicate(x);
        EONSIM_PETSC(VecWAXPY(q.get(),-1.,previous_dp_.get(),dp));
        EONSIM_PETSC(VecWAXPY(y.get(),-1.,previous_state_.get(),x));
        EONSIM_PETSC(VecCopy(dp,previous_dp_.get()));
        EONSIM_PETSC(VecCopy(x,previous_state_.get()));
        PetscReal scale,norm;
        EONSIM_PETSC(VecNorm(q.get(),NORM_2,&scale));
        for(const auto& v:basis_) {
            PetscScalar alpha;
            EONSIM_PETSC(VecDot(v.pressure.get(),q.get(),&alpha));
            EONSIM_PETSC(VecAXPY(q.get(),-alpha,v.pressure.get()));
            EONSIM_PETSC(VecAXPY(y.get(),-alpha,v.state.get()));
        }
        EONSIM_PETSC(VecNorm(q.get(),NORM_2,&norm));
        if(norm>1e-8*scale&&std::isfinite(1./norm)) {
            EONSIM_PETSC(VecScale(q.get(),1./norm));
            EONSIM_PETSC(VecScale(y.get(),1./norm));
            basis_.push_back({std::move(q),std::move(y)});
        }
        for(const auto& v:basis_) {
            PetscScalar alpha;
            EONSIM_PETSC(VecDot(v.pressure.get(),dp,&alpha));
            EONSIM_PETSC(VecAXPY(x,-alpha,v.state.get()));
        }
    }
public:
    PetscInt momentum_solves=0,pressure_solves=0;
    PressureCorrection(MPI_Comm comm,const AlgebraLayout& layout,const FluidConfig& config,std::size_t depth)
        :comm_(comm),config_(config),depth_(depth) {
        const auto& u=layout.fields.at("velocity");
        const auto& p=layout.fields.at("pressure");
        EONSIM_PETSC(ISCreateGeneral(comm,u.size(),u.data(),PETSC_COPY_VALUES,u_.put()));
        EONSIM_PETSC(ISCreateGeneral(comm,p.size(),p.data(),PETSC_COPY_VALUES,p_.put()));
    }
    PetscInt advance(Mat j,Vec r,Vec x) {
        auto a=block(j,u_.get(),u_.get());
        auto ru=field(r,u_.get()),du=duplicate(ru.get());
        EONSIM_PETSC(VecScale(ru.get(),-1.));
        PetscInt count=BlockSolver(comm_,a.get(),"fluid_momentum_").solve(ru.get(),du.get());
        ++momentum_solves;
        if(config_.coupling!=Coupling::piso&&config_.coupling!=Coupling::simple) {
            add(x,u_.get(),du.get());
            return count;
        }
        auto g=block(j,u_.get(),p_.get()),b=block(j,p_.get(),u_.get()),c=block(j,p_.get(),p_.get());
        auto h=duplicate(ru.get());
        EONSIM_PETSC(MatGetDiagonal(a.get(),h.get()));
        PetscReal minimum;
        EONSIM_PETSC(VecMin(h.get(),nullptr,&minimum));
        if(!(minimum>0)) throw StepRejected("Nonpositive momentum diagonal in pressure correction");
        EONSIM_PETSC(VecReciprocal(h.get()));
        Correction correction(g.get(),b.get(),c.get(),h.get());
        BlockSolver pressure(comm_,correction.s.get(),"fluid_pressure_");
        auto rp=field(r,p_.get()),dp=duplicate(rp.get()),phi=duplicate(rp.get());
        auto rhs=duplicate(rp.get()),work=duplicate(du.get());
        EONSIM_PETSC(VecZeroEntries(dp.get()));
        const bool simple=config_.coupling==Coupling::simple;
        const int passes=simple?1:config_.piso_correctors;
        for(int i=0;i<passes;++i) {
            if(i) {
                // Recover the neighbour contribution omitted by the last
                // diagonal velocity correction, with the same frozen A.
                EONSIM_PETSC(MatMult(a.get(),du.get(),work.get()));
                EONSIM_PETSC(MatMultAdd(g.get(),dp.get(),work.get(),work.get()));
                EONSIM_PETSC(VecAYPX(work.get(),-1.,ru.get()));
                EONSIM_PETSC(VecPointwiseMult(work.get(),h.get(),work.get()));
                EONSIM_PETSC(VecAXPY(du.get(),1.,work.get()));
            }
            EONSIM_PETSC(MatMultAdd(b.get(),du.get(),rp.get(),rhs.get()));
            if(i) EONSIM_PETSC(MatMultAdd(c.get(),dp.get(),rhs.get(),rhs.get()));
            EONSIM_PETSC(VecScale(rhs.get(),-1.));
            count+=pressure.solve(rhs.get(),phi.get());
            ++pressure_solves;
            EONSIM_PETSC(MatMult(correction.hg.get(),phi.get(),work.get()));
            EONSIM_PETSC(VecAXPY(du.get(),-1.,work.get()));
            EONSIM_PETSC(VecAXPY(dp.get(),1.,phi.get()));
        }
        add(x,u_.get(),du.get());
        add(x,p_.get(),dp.get(),simple?config_.pressure_relaxation:1.);
        mix(dp.get(),x);
        return count;
    }
    /// Frozen stabilized FE projection. Match the consistent time mass in
    /// the predictor. Apply C - B M^{-1} G without forming a dense inverse.
    /// The lumped operator is only a sparse pressure preconditioner.
    template<class Weights>
    PetscInt project(Mat j,Vec r,Vec x,const Weights& weights) {
        auto g=block(j,u_.get(),p_.get()),b=block(j,p_.get(),u_.get()),c=block(j,p_.get(),p_.get());
        auto rhs=field(r,p_.get()),phi=duplicate(rhs.get()),applied=duplicate(rhs.get());
        BlockVector h,rotation;
        EONSIM_PETSC(MatCreateVecs(g.get(),nullptr,h.put()));
        if(config_.coupling==Coupling::ripcs) rotation=duplicate(rhs.get());
        auto mass=block(j,u_.get(),u_.get());
        EONSIM_PETSC(MatZeroEntries(mass.get()));
        weights(mass.get(),h.get(),rotation.get());
        BlockSolver inverse(comm_,mass.get(),"fluid_mass_");
        BlockMatrix poisson;
        EONSIM_PETSC(MatCreateSchurComplement(mass.get(),mass.get(),g.get(),b.get(),c.get(),poisson.put()));
        EONSIM_PETSC(MatSchurComplementSetKSP(poisson.get(),inverse.get()));
        Correction lumped(g.get(),b.get(),c.get(),h.get());
        EONSIM_PETSC(VecScale(rhs.get(),-1.));
        BlockSolver pressure(comm_,poisson.get(),"fluid_pressure_",lumped.s.get());
        auto count=pressure.solve(rhs.get(),phi.get());
        ++pressure_solves;
        auto gradient=duplicate(h.get()),du=duplicate(h.get());
        EONSIM_PETSC(MatMult(g.get(),phi.get(),gradient.get()));
        count+=inverse.solve(gradient.get(),du.get());
        add(x,u_.get(),du.get(),-1.);
        // Measure the pressure equation with the actual velocity update.
        EONSIM_PETSC(MatMult(c.get(),phi.get(),applied.get()));
        EONSIM_PETSC(MatMult(b.get(),du.get(),rhs.get()));
        EONSIM_PETSC(VecAXPY(applied.get(),-1.,rhs.get()));
        add(r,p_.get(),applied.get());
        // Only phi corrects velocity. RIPCS also removes the nodal projection
        // of mu div(u*) from the final physical pressure.
        if(rotation.get()) EONSIM_PETSC(VecAXPY(phi.get(),-1.,rotation.get()));
        add(x,p_.get(),phi.get());
        return count;
    }
};
} // namespace eonsim::fluid_detail
