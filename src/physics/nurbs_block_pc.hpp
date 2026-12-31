#pragma once
#include "eonsim/nurbs_fsi_solver.hpp"

namespace eonsim::iga::detail {

// Only the auxiliary Greville-grid operator enters this preconditioner.
// Indices are sorted owner rows. A rank may have no rows in a global field.
class Q1BlockPc {
public:
    enum Field { fluid,solid,pressure,mesh,count };
    using Rows=std::array<std::vector<PetscInt>,count>;
    Q1BlockPc(MPI_Comm comm,Vec full,const Rows& rows);
    PetscErrorCode setup(Mat p,const std::vector<unsigned char>& constrained);
    PetscErrorCode apply(Mat p,Vec rhs,Vec solution);
    void report(FsiStepResult& result) const;
private:
    struct Block {
        PetscOwner<IS,ISDestroy> rows;
        PetscOwner<Vec,VecDestroy> rhs,delta;
        PetscOwner<VecScatter,VecScatterDestroy> scatter;
        PetscOwner<PC,PCDestroy> pc;
        std::vector<PetscInt> fixed;
        PetscInt size=0,levels=0;
    };
    PetscErrorCode check(PC pc,PetscErrorCode error) const;
    MPI_Comm comm_;
    std::array<Block,count> blocks_;
    PetscOwner<Vec,VecDestroy> residual_;
};
} // namespace eonsim::iga::detail
