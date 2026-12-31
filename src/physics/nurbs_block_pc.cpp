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
    PetscBool legacy=PETSC_FALSE;
    // Agree before allocating work vectors, even on ranks with no wall
    // rows. A malformed option on just one rank must also stop every rank.
    const auto full_error=PetscOptionsGetBool(nullptr,nullptr,"-nurbs_q1_full_residual",&legacy,nullptr);
    const auto sweep_error=PetscOptionsGetInt(nullptr,nullptr,"-nurbs_solid_sweeps",&solid_sweeps_,nullptr);
    const bool valid=!full_error && !sweep_error && solid_sweeps_>=1 && solid_sweeps_<=4;
    // One bit per valid combination. An error or multiple bits means reject.
    int modes=valid ? 1 << (2*(solid_sweeps_-1)+(legacy?1:0)) : -1;
    if(MPI_Allreduce(MPI_IN_PLACE,&modes,1,MPI_INT,MPI_BOR,comm_)!=MPI_SUCCESS ||
       modes<=0 || (modes&(modes-1)))
        throw std::runtime_error("Q1 residual mode and -nurbs_solid_sweeps (1..4) must agree across ranks");
    if(legacy) EONSIM_PETSC(VecDuplicate(full,residual_.put()));
    else {
        PetscInt begin=0,end=0;
        EONSIM_PETSC(VecGetOwnershipRange(full,&begin,&end));
        EONSIM_PETSC(ISCreateStride(comm_,end-begin,begin,1,columns_.put()));
    }
    for(int i=0;i<count;++i) {
        auto& b=blocks_[i];
        const auto n=static_cast<PetscInt>(rows[i].size());
        EONSIM_PETSC(ISCreateGeneral(comm_,n,rows[i].data(),PETSC_COPY_VALUES,b.rows.put()));
        EONSIM_PETSC(ISGetSize(b.rows.get(),&b.size));
        if(!b.size) continue;
        b.fixed.reserve(n);
        EONSIM_PETSC(VecCreateMPI(comm_,n,b.size,b.rhs.put()));
        EONSIM_PETSC(VecDuplicate(b.rhs.get(),b.delta.put()));
        if(i==solid && solid_sweeps_>1) {
            EONSIM_PETSC(VecDuplicate(b.rhs.get(),solid_residual_.put()));
            EONSIM_PETSC(VecDuplicate(b.rhs.get(),solid_update_.put()));
        }
        PetscInt start=0;
        EONSIM_PETSC(VecGetOwnershipRange(b.rhs.get(),&start,nullptr));
        PetscOwner<IS,ISDestroy> target;
        EONSIM_PETSC(ISCreateStride(comm_,n,start,1,target.put()));
        EONSIM_PETSC(VecScatterCreate(full,b.rows.get(),b.rhs.get(),target.get(),b.scatter.put()));
    }
}

void Q1BlockPc::begin_step() {
    full_products_=row_products_=solid_corrections_=0;
    setup_seconds_=apply_seconds_=0.;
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
    const double start=MPI_Wtime();
    PetscInt begin=0;
    PetscCall(MatGetOwnershipRange(p,&begin,nullptr));
    PetscObjectId id=0;
    PetscObjectState pattern=0;
    int rebuild=0;
    if(columns_.get()) {
        PetscCall(PetscObjectGetId(reinterpret_cast<PetscObject>(p),&id));
        PetscCall(MatGetNonzeroState(p,&pattern));
        rebuild=!valid_||source_!=id||pattern_!=pattern;
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&rebuild,1,MPI_INT,MPI_MAX,comm_));
        valid_=false;
    }
    for(int i=0;i<count;++i) {
        auto& b=blocks_[i];
        if(!b.size) continue;
        const auto is=b.rows.get();
        if(columns_.get()) {
            // Preserve both the graph and halo schedule over numeric refreshes.
            if(rebuild) b.action={};
            PetscCall(MatCreateSubMatrix(p,is,columns_.get(),
                       rebuild?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX,b.action.put()));
        }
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
    source_=id;
    pattern_=pattern;
    valid_=true;
    setup_seconds_+=MPI_Wtime()-start;
    return PETSC_SUCCESS;
}

PetscErrorCode Q1BlockPc::apply(Mat p,Vec rhs,Vec solution) {
    // Forward momentum sweep, Schur correction, reverse momentum sweep,
    // then harmonic ALE extension. Restriction commutes with subtraction:
    // R_i (rhs - P z) = R_i rhs - (R_i P) z. Only z changes during a sweep.
    const double start=MPI_Wtime();
    PetscCall(VecSet(solution,0.));
    bool first=true;
    for(int i:{fluid,solid,pressure,solid,fluid,mesh}) {
        auto& b=blocks_[i];
        if(!b.size) continue;
        Vec r=rhs;
        if(!first && residual_.get()) {
            r=residual_.get();
            PetscCall(MatMult(p,solution,r));
            PetscCall(VecAYPX(r,-1.,rhs));
            ++full_products_;
        }
        const auto scatter=b.scatter.get();
        PetscCall(VecScatterBegin(scatter,r,b.rhs.get(),INSERT_VALUES,SCATTER_FORWARD));
        PetscCall(VecScatterEnd(scatter,r,b.rhs.get(),INSERT_VALUES,SCATTER_FORWARD));
        if(!first && b.action.get()) {
            PetscCall(MatMult(b.action.get(),solution,b.delta.get()));
            PetscCall(VecAXPY(b.rhs.get(),-1.,b.delta.get()));
            ++row_products_;
        }
        first=false;
        PetscCall(check(b.pc.get(),PCApply(b.pc.get(),b.rhs.get(),b.delta.get())));
        if(i==solid && solid_sweeps_>1) {
            // Richardson inside this wall visit only. Other fields are held
            // fixed in b.rhs. Use the constrained block of the current PC
            // also after a numeric refresh, with no high-order Jv here.
            Mat wall=nullptr;
            PetscCall(PCGetOperators(b.pc.get(),nullptr,&wall));
            const Vec r_s=solid_residual_.get(),d_s=solid_update_.get();
            for(PetscInt k=1;k<solid_sweeps_;++k) {
                PetscCall(MatMult(wall,b.delta.get(),r_s));
                PetscCall(VecAYPX(r_s,-1.,b.rhs.get()));
                PetscCall(check(b.pc.get(),PCApply(b.pc.get(),r_s,d_s)));
                PetscCall(VecAXPY(b.delta.get(),1.,d_s));
                ++solid_corrections_;
            }
        }
        PetscCall(VecScatterBegin(scatter,b.delta.get(),solution,ADD_VALUES,SCATTER_REVERSE));
        PetscCall(VecScatterEnd(scatter,b.delta.get(),solution,ADD_VALUES,SCATTER_REVERSE));
    }
    apply_seconds_+=MPI_Wtime()-start;
    return PETSC_SUCCESS;
}

void Q1BlockPc::report(FsiStepResult& result) const {
    result.q1_full_products=full_products_;
    result.q1_row_products=row_products_;
    result.solid_corrections=solid_corrections_;
    result.q1_setup_seconds=setup_seconds_;
    result.q1_apply_seconds=apply_seconds_;
    result.fluid_levels=blocks_[fluid].levels;
    result.solid_levels=blocks_[solid].levels;
    result.pressure_levels=blocks_[pressure].levels;
    result.mesh_levels=blocks_[mesh].levels;
    result.velocity_levels=std::max(result.fluid_levels,result.solid_levels);
}
} // namespace eonsim::iga::detail
