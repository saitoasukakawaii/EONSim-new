#pragma once
#include "eonsim/nurbs_fsi_solver.hpp"

namespace eonsim::iga::detail {

// Condense the scalar BE relation once per step. The two applications of
// the same face functional enforce pressure work p*Q without forming g*g^T.
class FixedOutlet {
public:
    FixedOutlet(const LocalFsiRcr&,const std::vector<PetscInt>& global,double dt);
    void add(const std::vector<double>& x,Vec result,bool tangent);
    int tag() const { return tag_; }
    void insert_column(Vec column);
    FsiRcrSample observe(const std::vector<double>& x) const;
private:
    double flow(const std::vector<double>& x) const;
    int tag_;
    double offset_,impedance_,capacitive_;
    std::vector<PetscInt> slots_,rows_;
    std::vector<double> weights_,work_;
};

std::vector<FixedOutlet> fixed_outlets(MPI_Comm,const std::vector<PetscInt>& global,
                                       const std::vector<LocalFsiRcr>&,double dt,
                                       std::vector<int>* ordered_tags=nullptr);
} // namespace eonsim::iga::detail
