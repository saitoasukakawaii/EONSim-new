#include "nurbs_tensor_pc.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::iga::detail {
namespace {
struct Read {
    Vec vec;
    const PetscScalar* data=nullptr;
    explicit Read(Vec v):vec(v) { EONSIM_PETSC(VecGetArrayRead(vec,&data)); }
    ~Read() { (void)VecRestoreArrayRead(vec,&data); }
};
struct Write {
    Vec vec;
    PetscScalar* data=nullptr;
    explicit Write(Vec v):vec(v) { EONSIM_PETSC(VecGetArray(vec,&data)); }
    ~Write() { (void)VecRestoreArray(vec,&data); }
};
} // namespace

TensorPc::TensorPc(MPI_Comm comm,const AlgebraLayout& layout,
                   const std::vector<LocalFsiPatch>& pairs,
                   const std::vector<std::vector<PetscInt>>& rows,bool blocks)
    :comm_(comm),begin_(layout.begin),owned_(layout.owned)
{
    std::vector<PetscInt> indices;
    collective::local_stage(comm_,"Build tensor Greville maps",[&] {
        transforms_.reserve(pairs.size());
        sizes_.reserve(pairs.size());
        multiplicity_.resize(owned_);
        constrained_.resize(owned_);
        for(std::size_t i=0;i<pairs.size();++i) {
            const auto n=rows[i].size();
            if(n>static_cast<std::size_t>(std::numeric_limits<PetscInt>::max())-indices.size())
                throw std::length_error("Too many local Greville samples");
            transforms_.emplace_back(pairs[i].patch);
            sizes_.push_back(n);
            patch_.reserve(n);
            indices.insert(indices.end(),rows[i].begin(),rows[i].end());
        }
    });
    const auto n=static_cast<PetscInt>(indices.size());
    EONSIM_PETSC(VecCreateMPI(comm_,owned_,layout.global,work_.put()));
    EONSIM_PETSC(VecDuplicate(work_.get(),rhs_.put()));
    EONSIM_PETSC(VecDuplicate(work_.get(),solution_.put()));
    EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,n,local_.put()));
    PetscOwner<IS,ISDestroy> from;
    EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,n,indices.data(),PETSC_COPY_VALUES,from.put()));
    EONSIM_PETSC(VecScatterCreate(work_.get(),from.get(),local_.get(),nullptr,scatter_.put()));

    // Count incidences on the owner, including ranks that integrate no pairs.
    EONSIM_PETSC(VecSet(local_.get(),1.));
    assemble(work_.get());
    {
        const Read counts(work_.get());
        for(PetscInt i=0;i<owned_;++i) multiplicity_[i]=counts.data[i];
    }
    if(!blocks) return;

    // Classify by patch topology, never by the user's convergence labels.
    // An owner can have zero producing patches. Sum each field's incidences
    // there and reject any common coefficient with inconsistent semantics.
    Q1BlockPc::Rows fields;
    std::vector<double> fluid_tags(owned_);
    for(int f=0;f<Q1BlockPc::count;++f) {
        {
            Write tags(local_.get());
            auto* slot=tags.data;
            for(const auto& pair:pairs) {
                const auto nf=pair.patch.fluid_controls();
                const auto inner=nf-pair.patch.trace_controls();
                for(std::size_t i=0;i<pair.patch.size();++i) {
                    const auto field=i<4*nf?
                        (i%4==3?Q1BlockPc::pressure:i<4*inner?Q1BlockPc::fluid:Q1BlockPc::solid):
                        (i<4*nf+3*inner?Q1BlockPc::mesh:Q1BlockPc::solid);
                    *slot++=field==f?1.:0.;
                }
            }
        }
        assemble(work_.get());
        collective::local_stage(comm_,"Classify Q1 field rows",[&] {
            const Read tags(work_.get());
            for(PetscInt i=0;i<owned_;++i) {
                if(tags.data[i]==0.) continue;
                if(tags.data[i]!=multiplicity_[i]) {
                    // A rigid branch roof can touch the coupled wall along
                    // a clamped edge. Their velocity slots are the same
                    // physical coefficient, assigned once to the wall.
                    if(f==Q1BlockPc::fluid) {
                        fluid_tags[i]=tags.data[i];
                        continue;
                    }
                    if(f!=Q1BlockPc::solid || tags.data[i]+fluid_tags[i]!=multiplicity_[i])
                        throw std::invalid_argument("Incompatible NURBS field identification");
                    rigid_seams_.push_back(i);
                }
                fields[f].push_back(begin_+i);
            }
        });
    }
    blocks_=std::make_unique<Q1BlockPc>(comm_,work_.get(),fields);
}

void TensorPc::report(FsiStepResult& result) const {
    result.tensor_pc_applications=calls_;
    impedance_.report(result);
    if(calls_ && blocks_) blocks_->report(result);
}

void TensorPc::begin_step(double dt,const std::vector<PetscInt>& constraints,
                          const std::vector<double>& prescribed,const std::vector<int>& tags,
                          std::vector<FixedOutlet>& outlets) {
    collective::local_stage(comm_,"Prepare tensor Greville transfer",[&] {
        if(!(dt>0.) || !std::isfinite(dt)) throw std::invalid_argument("Invalid FSI time step");
        std::fill(constrained_.begin(),constrained_.end(),0);
        if(constraints.size()!=prescribed.size()) throw std::invalid_argument("Incorrect constraint count");
        for(std::size_t k=0;k<constraints.size();++k) {
            const auto row=constraints[k];
            if(row<begin_ || row>=begin_+owned_) throw std::invalid_argument("Nonowned constraint");
            constrained_[row-begin_]=prescribed[k]==0.?1:2;
        }
        for(auto i:rigid_seams_) if(constrained_[i]!=1)
            throw std::invalid_argument("A rigid NURBS roof and elastic wall need a clamped seam");
        for(PetscInt i=0;i<owned_;++i)
            if(!constrained_[i] && !(multiplicity_[i]>0.))
                throw std::invalid_argument("No tensor patch covers a free row");
    });
    impedance_.begin_step(comm_,work_.get(),constrained_,tags,outlets);
    if(blocks_) blocks_->begin_step();
    calls_=0;
    dt_=dt;
}

void TensorPc::assemble(Vec dest) {
    EONSIM_PETSC(VecSet(dest,0.));
    EONSIM_PETSC(VecScatterBegin(scatter_.get(),local_.get(),dest,ADD_VALUES,SCATTER_REVERSE));
    EONSIM_PETSC(VecScatterEnd(scatter_.get(),local_.get(),dest,ADD_VALUES,SCATTER_REVERSE));
}

// T = D M^{-1} sum_k R_k^T C_k^{-1} R_k D. M counts patch incidences
// and D masks physical constraints. Apply the partition of unity AFTER
// gathering the primal result but BEFORE distributing its dual load.
void TensorPc::transfer(Vec in,Vec out,bool dual) {
    {
        const Read src(in);
        Write dst(work_.get());
        for(PetscInt i=0;i<owned_;++i)
            dst.data[i]=constrained_[i]?0.:dual?src.data[i]/multiplicity_[i]:src.data[i];
    }
    EONSIM_PETSC(VecScatterBegin(scatter_.get(),work_.get(),local_.get(),INSERT_VALUES,SCATTER_FORWARD));
    EONSIM_PETSC(VecScatterEnd(scatter_.get(),work_.get(),local_.get(),INSERT_VALUES,SCATTER_FORWARD));
    collective::local_stage(comm_,"Apply tensor Greville transfer",[&] {
        Write values(local_.get());
        auto* slot=values.data;
        for(std::size_t k=0;k<transforms_.size();++k) {
            patch_.assign(slot,slot+sizes_[k]);
            if(dual) transforms_[k].apply_transpose(patch_);
            else transforms_[k].apply(patch_,dt_);
            slot=std::copy(patch_.begin(),patch_.end(),slot);
        }
    });
    assemble(out);
    Write dst(out);
    for(PetscInt i=0;i<owned_;++i) {
        if(constrained_[i]) dst.data[i]=0.;
        else if(!dual) dst.data[i]/=multiplicity_[i];
    }
}

// The parent NonlinearSystem retains the installer (and hence TensorPc)
// until after the last KSP has been destroyed. Each new KSP owns its own
// reference to its original PC, including its selected LU/ILU configuration.
struct TensorPc::Shell {
    TensorPc* state;
    PetscOwner<PC,PCDestroy> inner;

    static PetscErrorCode destroy(PC pc) {
        Shell* ctx=nullptr;
        PetscCall(PCShellGetContext(pc,&ctx));
        delete ctx;
        return PETSC_SUCCESS;
    }
    static PetscErrorCode setup(PC pc) {
        Shell* ctx=nullptr;
        Mat p=nullptr;
        PetscCall(PCShellGetContext(pc,&ctx));
        PetscCall(PCGetOperators(pc,nullptr,&p));
        ctx->state->impedance_.invalidate();
        if(ctx->state->blocks_) {
            const auto err=ctx->state->blocks_->setup(p,ctx->state->constrained_);
            if(err) PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR));
            return err;
        }
        PetscCall(PCSetOperators(ctx->inner.get(),p,p));
        const auto error=PCSetUp(ctx->inner.get());
        PCFailedReason reason=PC_NOERROR;
        const auto query=PCGetFailedReason(ctx->inner.get(),&reason);
        int failed=error||query||reason!=PC_NOERROR;
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,ctx->state->comm_));
        if(failed) {
            PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR));
            return PETSC_ERR_LIB;
        }
        return PETSC_SUCCESS;
    }
    PetscErrorCode volume(PC pc,Vec in,Vec out) {
        auto& op=*state;
        op.transfer(in,op.rhs_.get(),true);
        int failed=0;
        if(op.blocks_) {
            Mat p=nullptr;
            PetscCall(PCGetOperators(pc,nullptr,&p));
            failed=op.blocks_->apply(p,op.rhs_.get(),op.solution_.get())!=PETSC_SUCCESS;
        } else {
            const auto err=PCApply(inner.get(),op.rhs_.get(),op.solution_.get());
            PCFailedReason reason=PC_NOERROR;
            const auto query=PCGetFailedReason(inner.get(),&reason);
            // A rank-local ILU failure must stop every rank before the next scatter.
            failed=err||query||reason!=PC_NOERROR;
            PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE,&failed,1,MPI_INT,MPI_MAX,op.comm_));
        }
        if(failed) return PETSC_ERR_LIB;
        op.transfer(op.solution_.get(),out,false);
        return PETSC_SUCCESS;
    }
};

PetscErrorCode TensorPc::apply(PC pc,Vec in,Vec out) {
    Shell* ctx=nullptr;
    PetscCall(PCShellGetContext(pc,&ctx));
    auto& op=*ctx->state;
    auto& rcr=op.impedance_;
    PetscCall(PCSetFailedReason(pc,PC_NOERROR));
    try {
        // Lazy preparation also covers a new time step where PETSc keeps
        // the old volume PC. Recompute all responses if P or dt changes.
        if(rcr.enabled() && !rcr.ready()) {
            for(PetscInt i=0;i<rcr.size();++i)
                EONSIM_PETSC(ctx->volume(pc,rcr.column(i),rcr.response(i)));
            rcr.factor();
        }
        EONSIM_PETSC(ctx->volume(pc,in,out));
        if(rcr.enabled()) rcr.correct(out);
        // Keep physical identity rows independent of the auxiliary solve.
        const Read src(in);
        Write dst(out);
        for(PetscInt i=0;i<op.owned_;++i) if(op.constrained_[i]) dst.data[i]=src.data[i];
        ++op.calls_;
    } catch(...) {
        PetscCall(PCSetFailedReason(pc,PC_SUBPC_ERROR));
        return PETSC_ERR_LIB;
    }
    return PETSC_SUCCESS;
}

void TensorPc::install(KSP solver) {
    PC inner=nullptr;
    Mat a=nullptr,p=nullptr;
    EONSIM_PETSC(KSPGetPC(solver,&inner));
    EONSIM_PETSC(KSPGetOperators(solver,&a,&p));
    auto ctx=std::make_unique<Shell>();
    ctx->state=this;
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(inner)));
    *ctx->inner.put()=inner;
    PetscOwner<PC,PCDestroy> wrapper;
    EONSIM_PETSC(PCCreate(comm_,wrapper.put()));
    const PC shell=wrapper.get();
    EONSIM_PETSC(PCSetType(shell,PCSHELL));
    EONSIM_PETSC(PCSetOperators(shell,a,p));
    EONSIM_PETSC(PCShellSetContext(shell,ctx.get()));
    EONSIM_PETSC(PCShellSetDestroy(shell,Shell::destroy));
    ctx.release();
    EONSIM_PETSC(PCShellSetName(shell,blocks_?"NURBS tensor / Q1 block MG":"NURBS tensor Greville / Q1"));
    EONSIM_PETSC(PCShellSetSetUp(shell,Shell::setup));
    EONSIM_PETSC(PCShellSetApply(shell,apply));
    EONSIM_PETSC(KSPSetPC(solver,shell));
}
} // namespace eonsim::iga::detail
