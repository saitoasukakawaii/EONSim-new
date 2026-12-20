#pragma once
// Private field acceptance and collective norm storage; never commits physical state.
#include "eonsim/nonlinear_system.hpp"
#include <iosfwd>

namespace eonsim::nonlinear_detail {
bool accepted(const FieldResidual& f);

struct FieldAcceptance {
    MPI_Comm comm;
    std::vector<FieldResidual> values;
    std::vector<std::vector<PetscInt>> equations,constraints;
    std::vector<double> squares,sums,peaks,maxima;
    bool has_constraints=false;
    PetscBool fused_reductions=PETSC_TRUE;
    MPI_Datatype norm_type=MPI_DATATYPE_NULL;
    MPI_Op norm_operation=MPI_OP_NULL;
    std::vector<double> local_norms,global_norms;
    PetscInt reduction_calls=0;

    FieldAcceptance(MPI_Comm communicator,const AlgebraLayout& l,const SolverConfig& config,
                    const std::vector<PetscInt>& bc);
    ~FieldAcceptance();
    FieldAcceptance(const FieldAcceptance&)=delete;
    FieldAcceptance& operator=(const FieldAcceptance&)=delete;
    void measure(Vec r,bool initial=false);
    bool passes() const;
    void report(std::ostream& destination) const;
};
}
