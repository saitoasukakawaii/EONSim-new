#pragma once
// Inexact forcing and bounded correction recycling use the current operator; no physical history is retained.
#include "eonsim/linear_system.hpp"

namespace eonsim::nonlinear_detail {
struct LinearPolicy {
    bool inexact=false;
    PetscInt capacity=0,deflation_capacity=0,forcing_solves=0,projections=0;
    double initial_eta=.1,maximum_eta=.5,gamma=.9,alpha=1.5;
    double base_rtol=0,base_atol=0,base_dtol=0,requested_rtol=0,previous_rhs=0,previous_eta=0;
    PetscInt maximum_iterations=0;
    double seconds=0;
    std::vector<PetscOwner<Vec,VecDestroy>> basis;
    PetscOwner<Vec,VecDestroy> residual;
    bool active() const;
    void initialize(MPI_Comm comm,KSP ksp,Vec prototype,bool eligible);
    void reset_forcing(KSP ksp);
    void begin_solve(KSP ksp);
    void before(KSP ksp,Vec b,Vec x);
    void after(KSP ksp,Vec b,Vec x);
};
}
