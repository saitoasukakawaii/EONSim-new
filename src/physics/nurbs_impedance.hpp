#pragma once
#include "nurbs_rcr.hpp"
#include "../algebra/rcr_dense.hpp"

namespace eonsim::iga::detail {

/** Woodbury update in physical coefficient coordinates. Store the sparse
 * columns U = D [sqrt(Z_i) g_i] on the algebra owners (D masks clamps).
 * Only W = B U, with B the complete tensor volume PC, is dense in space.
 */
class ImpedancePc {
public:
    void begin_step(MPI_Comm comm,Vec prototype,const std::vector<unsigned char>& fixed,
                    const std::vector<int>& tags,std::vector<FixedOutlet>& outlets);
    void invalidate() { ready_=false; }
    bool enabled() const { return !support_.empty(); }
    bool ready() const { return ready_; }
    PetscInt size() const { return static_cast<PetscInt>(support_.size()); }
    Vec column(PetscInt i);
    Vec response(PetscInt i) const { return handles_[i]; }
    void factor();
    void correct(Vec y);
    void report(FsiStepResult&) const;
private:
    MPI_Comm comm_=MPI_COMM_NULL;
    bool ready_=false;
    PetscInt updates_=0,applications_=0;
    using Vector=PetscOwner<Vec,VecDestroy>;
    Vector input_;
    std::vector<Vector> responses_;
    std::vector<Vec> handles_;
    std::vector<std::vector<std::pair<PetscInt,double>>> support_;
    std::vector<double> gram_,rhs_,negative_;
    RcrDenseFactor dense_;
};
} // namespace eonsim::iga::detail
