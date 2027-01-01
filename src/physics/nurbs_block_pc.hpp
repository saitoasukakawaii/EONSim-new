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
    void begin_step();
    PetscErrorCode setup(Mat p,const std::vector<unsigned char>& constrained);
    PetscErrorCode apply(Mat p,Vec rhs,Vec solution);
    void report(FsiStepResult& result) const;
private:
    struct Block {
        PetscOwner<IS,ISDestroy> rows;
        PetscOwner<Mat,MatDestroy> action; ///< P[field,:] retains all off-block columns.
        PetscOwner<Vec,VecDestroy> rhs,delta;
        PetscOwner<VecScatter,VecScatterDestroy> scatter;
        PetscOwner<PC,PCDestroy> pc;
        std::vector<PetscInt> fixed;
        PetscInt size=0,levels=0;
    };
    PetscErrorCode check(PC pc,PetscErrorCode error) const;
    MPI_Comm comm_;
    std::array<Block,count> blocks_;
    PetscOwner<Vec,VecDestroy> residual_; ///< Full product reference only.
    PetscOwner<Vec,VecDestroy> solid_residual_,solid_update_; ///< Optional block corrections.
    PetscOwner<IS,ISDestroy> columns_;
    PetscObjectId source_=0;
    PetscObjectState pattern_=0;
    bool valid_=false;
    PetscInt full_products_=0,row_products_=0;
    PetscInt solid_sweeps_=1,solid_corrections_=0;
    double setup_seconds_=0.,apply_seconds_=0.;
};
} // namespace eonsim::iga::detail
