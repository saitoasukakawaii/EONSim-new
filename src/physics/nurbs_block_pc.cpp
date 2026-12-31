#include "nurbs_block_pc.hpp"
#include <algorithm>

namespace eonsim::iga::detail {
namespace {
using Matrix=PetscOwner<Mat,MatDestroy>;

// SIMPLE approximation to the stabilized pressure Schur complement.
// Retain the actual pressure gradient and divergence (SUPG/PSPG make
// them independent), including the contribution of the shared wall.
PetscErrorCode subtract_schur(Mat p,IS velocity,IS pressure,Mat a,Mat schur,Vec diagonal) {
    Matrix d,g,update;
    PetscCall(MatCreateSubMatrix(p,pressure,velocity,MAT_INITIAL_MATRIX,d.put()));
    PetscCall(MatCreateSubMatrix(p,velocity,pressure,MAT_INITIAL_MATRIX,g.put()));
    PetscCall(MatGetDiagonal(a,diagonal));
    PetscCall(VecReciprocal(diagonal));
    PetscCall(MatDiagonalScale(g.get(),diagonal,nullptr));
    PetscCall(MatMatMult(d.get(),g.get(),MAT_INITIAL_MATRIX,PETSC_DEFAULT,update.put()));
    PetscCall(MatAXPY(schur,-1.,update.get(),DIFFERENT_NONZERO_PATTERN));
    return PETSC_SUCCESS;
}
} // namespace

Q1BlockPc::Q1BlockPc(MPI_Comm comm,Vec full,const Rows& rows):comm_(comm) {
    EONSIM_PETSC(VecDuplicate(full,residual_.put()));
    for(int i=0;i<count;++i) {
        auto& b=blocks_[i];
        const auto n=static_cast<PetscInt>(rows[i].size());
        EONSIM_PETSC(ISCreateGeneral(comm_,n,rows[i].data(),PETSC_COPY_VALUES,b.rows.put()));
        EONSIM_PETSC(ISGetSize(b.rows.get(),&b.size));
        if(!b.size) continue;
        b.fixed.reserve(n);
        EONSIM_PETSC(VecCreateMPI(comm_,n,b.size,b.rhs.put()));
        EONSIM_PETSC(VecDuplicate(b.rhs.get(),b.delta.put()));
        PetscInt start=0;
        EONSIM_PETSC(VecGetOwnershipRange(b.rhs.get(),&start,nullptr));
        PetscOwner<IS,ISDestroy> target;
        EONSIM_PETSC(ISCreateStride(comm_,n,start,1,target.put()));
        EONSIM_PETSC(VecScatterCreate(full,b.rows.get(),b.rhs.get(),target.get(),b.scatter.put()));
    }
}

// Stop every rank before the next collective if any sub-PC failed locally.
PetscErrorCode Q1BlockPc::check(PC pc,PetscErrorCode error) const {
    PCFailedReason reason=PC_NOERROR;
    const auto query=PCGetFailedReason(pc,&reason);
    int failed=error||query||reason!=PC_NOERROR;
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,comm_));
    return failed?PETSC_ERR_LIB:PETSC_SUCCESS;
}

PetscErrorCode Q1BlockPc::setup(Mat p,const std::vector<unsigned char>& constrained) {
    static constexpr const char* prefix[]={"nurbs_fluid_","nurbs_solid_","nurbs_pressure_","nurbs_mesh_"};
    std::array<Matrix,count> a;
    PetscInt begin=0;
    PetscCall(VecGetOwnershipRange(residual_.get(),&begin,nullptr));
    for(int i=0;i<count;++i) {
        auto& b=blocks_[i];
        if(!b.size) continue;
        const auto is=b.rows.get();
        PetscCall(MatCreateSubMatrix(p,is,is,MAT_INITIAL_MATRIX,a[i].put()));
        if(i==pressure) {
            PetscCall(MatSetOption(a[i].get(),MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
            for(int j:{fluid,solid}) if(blocks_[j].size)
                PetscCall(subtract_schur(p,blocks_[j].rows.get(),is,a[j].get(),a[i].get(),blocks_[j].rhs.get()));
        }

        // Symmetric constraint elimination only on private diagonal blocks.
        // P already has identity rows and the tensor maps mask the fixed RHS.
        PetscInt lo=0,hi=0;
        const PetscInt* idx=nullptr;
        PetscCall(VecGetOwnershipRange(b.rhs.get(),&lo,&hi));
        PetscCall(ISGetIndices(is,&idx));
        b.fixed.clear();
        for(PetscInt k=lo;k<hi;++k)
            if(constrained[idx[k-lo]-begin]) b.fixed.push_back(k);
        PetscCall(ISRestoreIndices(is,&idx));
        PetscCall(MatZeroRowsColumns(a[i].get(),static_cast<PetscInt>(b.fixed.size()),
                                     b.fixed.data(),1.,nullptr,nullptr));

        // Rebuild numeric hierarchies on a Q1 refresh only. Prefixes isolate
        // the four sub-PCs from the outer KSP and from each other.
        b.pc={};
        PetscCall(PCCreate(comm_,b.pc.put()));
        const PC pc=b.pc.get();
        PetscCall(PCSetOptionsPrefix(pc,prefix[i]));
        PetscCall(PCSetOperators(pc,a[i].get(),a[i].get()));
        PetscCall(PCSetType(pc,b.size>32?PCGAMG:PCJACOBI));
        if(b.size>32) PetscCall(PCGAMGSetCoarseEqLim(pc,24));
        PetscCall(PCSetFromOptions(pc));
        PetscCall(check(pc,PCSetUp(pc)));
        PetscBool gamg=PETSC_FALSE;
        PetscCall(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCGAMG,&gamg));
        b.levels=1;
        if(gamg) PetscCall(PCMGGetLevels(pc,&b.levels));
    }
    return PETSC_SUCCESS;
}

PetscErrorCode Q1BlockPc::apply(Mat p,Vec rhs,Vec solution) {
    // Forward momentum sweep, Schur correction, reverse momentum sweep,
    // then harmonic ALE extension. Recompute the Q1 residual to retain the
    // off-diagonal couplings without storing extra copies of those blocks.
    PetscCall(VecSet(solution,0.));
    bool first=true;
    for(int i:{fluid,solid,pressure,solid,fluid,mesh}) {
        auto& b=blocks_[i];
        if(!b.size) continue;
        Vec r=rhs;
        if(!first) {
            r=residual_.get();
            PetscCall(MatMult(p,solution,r));
            PetscCall(VecAYPX(r,-1.,rhs));
        }
        first=false;
        const auto scatter=b.scatter.get();
        PetscCall(VecScatterBegin(scatter,r,b.rhs.get(),INSERT_VALUES,SCATTER_FORWARD));
        PetscCall(VecScatterEnd(scatter,r,b.rhs.get(),INSERT_VALUES,SCATTER_FORWARD));
        PetscCall(check(b.pc.get(),PCApply(b.pc.get(),b.rhs.get(),b.delta.get())));
        PetscCall(VecScatterBegin(scatter,b.delta.get(),solution,ADD_VALUES,SCATTER_REVERSE));
        PetscCall(VecScatterEnd(scatter,b.delta.get(),solution,ADD_VALUES,SCATTER_REVERSE));
    }
    return PETSC_SUCCESS;
}

void Q1BlockPc::report(FsiStepResult& result) const {
    result.fluid_levels=blocks_[fluid].levels;
    result.solid_levels=blocks_[solid].levels;
    result.pressure_levels=blocks_[pressure].levels;
    result.mesh_levels=blocks_[mesh].levels;
    result.velocity_levels=std::max(result.fluid_levels,result.solid_levels);
}
} // namespace eonsim::iga::detail
