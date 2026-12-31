#pragma once
#include "pc_internal.hpp"
#include "roundtrip.hpp"
#include "frozen_space.hpp"
#include "ale_compact.hpp"
#include "../linear/outer_spmv.hpp"
#include "trace_response.hpp"
#include "solid_coarse.hpp"
#include <algorithm>
#include <memory>

// Left elimination for the same interface block used by NodalSchur.
// The fieldsplit PC retains its original prefixes and all three physical solves.
namespace eonsim::pc_detail::trace_load {
// The multiplicative solve starts from zero. At solid and mesh entry only
// earlier fields contribute to P*x. Retain their rectangular submatrices
// instead of streaming diagonal/upper blocks against zero on every iteration.
// All child KSPs, including the fluid pre/post hooks, remain owned by FieldSplit.
struct CompactSweep {
    PetscOwner<IS,ISDestroy> rows[3],previous;
    PetscOwner<Mat,MatDestroy> sf,mfs,mf,ms;
    PetscOwner<Vec,VecDestroy> load[3],solution[3],prior;
    KSP child[3]{};
    PetscInt begin=0;
    PetscBool sparse=PETSC_FALSE,direct=PETSC_FALSE,pack=PETSC_FALSE;
    bool solid_only=false,use_sf=false,use_ale=false;
    std::vector<PetscInt> local_rows[3],prior_rows[2];
    struct Span { PetscInt offset,first,length; };
    std::vector<Span> transfer[3];
    static void plan_transfer(const std::vector<PetscInt>& map,std::vector<Span>& spans) {
        for(PetscInt i=0;i<static_cast<PetscInt>(map.size());++i) {
            if(!spans.empty()&&spans.back().first+spans.back().length==map[i])
                ++spans.back().length;
            else spans.push_back({i,map[i],1});
        }
        if(spans.size()*3>map.size()) spans.clear();
    }
    template<class Fn>
    void move_field(int i,Fn fn) const {
        if(transfer[i].empty()) {
            for(std::size_t k=0;k<local_rows[i].size();++k) fn(k,local_rows[i][k]);
            return;
        }
        for(const auto s:transfer[i]) {
            const auto copy=[&](PetscInt n) {
                for(PetscInt j=0;j<n;++j) fn(s.offset+j,s.first+j);
            };
            if(s.length==3) copy(3);
            else if(s.length==4) copy(4);
            else copy(s.length);
        }
    }
    nonlinear_detail::OuterSpMV sf_product,ale_product;

    void prepare(MPI_Comm comm,const PcBlock& root,KSP* solvers) {
        begin=root.begin;
        // compact_trace_requested has already checked agreement on these flags.
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_trace_sparse",&sparse,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_trace_direct",&direct,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_trace_pack",&pack,nullptr));
        for(int i=0;i<3;++i) {
            child[i]=solvers[i];
            const auto& indices=root.split(i).root_rows;
            EONSIM_PETSC(ISCreateGeneral(comm,indices.size(),indices.data(),PETSC_COPY_VALUES,rows[i].put()));
        }
        // Preserve interleaved local numbering and the original product order.
        const auto& f=root.child("fluid").root_rows;
        const auto& s=root.child("solid").root_rows;
        std::vector<PetscInt> columns(f.size()+s.size());
        std::merge(f.begin(),f.end(),s.begin(),s.end(),columns.begin());
        EONSIM_PETSC(ISCreateGeneral(comm,columns.size(),columns.data(),PETSC_COPY_VALUES,previous.put()));
        const bool spans=nonlinear_detail::fsi_kernels()&8192;
        if(direct) collective::local_stage(comm,"Compact sweep transfer maps",[&] {
            // bind() verifies a disjoint owned partition. Precompute both
            // destinations, keeping the exact column order of the ALE matrix.
            for(int i=0;i<3;++i) {
                local_rows[i]=root.split(i).root_rows;
                for(auto& row:local_rows[i]) row-=begin;
                if(spans) plan_transfer(local_rows[i],transfer[i]);
            }
            prior_rows[0].reserve(f.size());
            prior_rows[1].reserve(s.size());
            PetscInt pos=0;
            for(auto row:columns) {
                const auto j=prior_rows[0].size();
                const bool fluid=j<f.size()&&row==f[j];
                prior_rows[fluid?0:1].push_back(pos++);
            }
        });
    }
    static PetscErrorCode borrow(Mat nest,int row,int col,PetscOwner<Mat,MatDestroy>& target) {
        PetscFunctionBeginUser;
        Mat block=nullptr;
        PetscCall(MatNestGetSubMat(nest,row,col,&block));
        PetscCall(PetscObjectReference((PetscObject)block));
        target={};
        *target.put()=block;
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode refresh(Mat p,Mat nest=nullptr) {
        PetscFunctionBeginUser;
        const auto mode=sf.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        if(nest) PetscCall(borrow(nest,1,0,sf));
        else PetscCall(MatCreateSubMatrix(p,rows[1].get(),rows[0].get(),mode,sf.put()));
        if(sparse) {
            // ALE normally sees the solid trace alone. Check every numeric
            // refresh, including explicit zeros and off-rank fluid columns.
            // A null IS means every row has a nonzero entry.
            PetscOwner<IS,ISDestroy> nonzero;
            if(nest) PetscCall(borrow(nest,2,0,mf));
            else PetscCall(MatCreateSubMatrix(p,rows[2].get(),rows[0].get(),mode,mf.put()));
            PetscCall(MatFindNonzeroRows(mf.get(),nonzero.put()));
            PetscInt count=0;
            if(nonzero.get()) PetscCall(ISGetSize(nonzero.get(),&count));
            solid_only=nonzero.get()&&count==0;
        }
        // Keep independent symbolic products. The active column set can
        // change as fluid couplings appear or disappear on the same graph.
        auto& coupling=solid_only?ms:mfs;
        const auto reuse=coupling.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        if(nest&&solid_only) PetscCall(borrow(nest,2,1,ms));
        else PetscCall(MatCreateSubMatrix(p,rows[2].get(),solid_only?rows[1].get():previous.get(),reuse,coupling.put()));
        if(!solid_only&&!prior.get()) PetscCall(MatCreateVecs(mfs.get(),prior.put(),nullptr));
        if(mode==MAT_INITIAL_MATRIX) {
            PetscCall(MatCreateVecs(sf.get(),solution[0].put(),load[1].put()));
            PetscCall(MatCreateVecs(coupling.get(),nullptr,load[2].put()));
            PetscCall(VecDuplicate(solution[0].get(),load[0].put()));
            for(int i=1;i<3;++i) PetscCall(VecDuplicate(load[i].get(),solution[i].put()));
        }
        if(pack) {
            // Always re-read numeric values on PC setup, including changes
            // between a pure solid trace and full fluid/solid coupling.
            PetscCallCXX(use_sf=sf_product.prepare_rectangular(sf.get(),solution[0].get(),load[1].get(),true));
            PetscCallCXX(use_ale=ale_product.prepare_rectangular(coupling.get(),
                solid_only?solution[1].get():prior.get(),load[2].get(),true));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    // The destination is fully covered by the selected local fields. Write
    // once without fetching a previous iterate or touching remote entries.
    PetscErrorCode scatter(Vec target,const std::vector<PetscInt>* map,int fields) {
        PetscFunctionBeginUser;
        PetscScalar* dst=nullptr;
        PetscCall(VecGetArrayWrite(target,&dst));
        for(int i=0;i<fields;++i) {
            const PetscScalar* src=nullptr;
            PetscCall(VecGetArrayRead(solution[i].get(),&src));
            if(map==local_rows) move_field(i,[&](std::size_t j,PetscInt k) {dst[k]=src[j];});
            else for(std::size_t j=0;j<map[i].size();++j) dst[map[i][j]]=src[j];
            PetscCall(VecRestoreArrayRead(solution[i].get(),&src));
        }
        PetscCall(VecRestoreArrayWrite(target,&dst));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode apply(PC pc,Vec rhs,Vec x) {
        PetscFunctionBeginUser;
        PetscCall(PCSetFailedReason(pc,PC_NOERROR));
        for(int i=0;i<3;++i) {
            Vec b=load[i].get(),y=solution[i].get();
            if(i>0) {
                if(i==2&&!solid_only) {
                    if(direct) PetscCall(scatter(prior.get(),prior_rows,2));
                    else PetscCall(VecISCopy(x,previous.get(),SCATTER_REVERSE,prior.get()));
                }
                Mat a=i==1?sf.get():(solid_only?ms.get():mfs.get());
                Vec input=i==1?solution[0].get():(solid_only?solution[1].get():prior.get());
                if(i==1?use_sf:use_ale) PetscCallCXX((i==1?sf_product:ale_product).apply(a,input,b));
                else PetscCall(MatMult(a,input,b));
            }
            if(direct) {
                const PetscScalar* src=nullptr;
                PetscScalar* dst=nullptr;
                PetscCall(VecGetArrayRead(rhs,&src));
                if(!i) {
                    PetscCall(VecGetArrayWrite(b,&dst));
                    move_field(i,[&](std::size_t j,PetscInt k) {dst[j]=src[k];});
                    PetscCall(VecRestoreArrayWrite(b,&dst));
                } else {
                    PetscCall(VecGetArray(b,&dst));
                    move_field(i,[&](std::size_t j,PetscInt k) {dst[j]=src[k]-dst[j];});
                    PetscCall(VecRestoreArray(b,&dst));
                }
                PetscCall(VecRestoreArrayRead(rhs,&src));
            } else if(i==0) PetscCall(VecISCopy(rhs,rows[0].get(),SCATTER_REVERSE,b));
            else {
                // Fuse the owned RHS gather and residual subtraction. Empty
                // owners still participate in the preceding distributed SpMV.
                PetscInt n=0;
                const PetscInt* offsets=nullptr;
                const PetscScalar* src=nullptr;
                PetscScalar* dst=nullptr;
                PetscCall(ISGetLocalSize(rows[i].get(),&n));
                PetscCall(ISGetIndices(rows[i].get(),&offsets));
                PetscCall(VecGetArrayRead(rhs,&src));
                PetscCall(VecGetArray(b,&dst));
                for(PetscInt j=0;j<n;++j) dst[j]=src[offsets[j]-begin]-dst[j];
                PetscCall(VecRestoreArray(b,&dst));
                PetscCall(VecRestoreArrayRead(rhs,&src));
                PetscCall(ISRestoreIndices(rows[i].get(),&offsets));
            }
            PetscCall(KSPSolve(child[i],b,y));
            PetscCall(KSPCheckSolve(child[i],pc,y));
            if(!direct) PetscCall(VecISCopy(x,rows[i].get(),SCATTER_FORWARD,y));
        }
        if(direct) PetscCall(scatter(x,local_rows,3));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};

// Low frequency pressure defect on the same assembled user Schur
// approximation as the pressure PC. Precompute P^T c to avoid an extra
// SpMV for each application, where c=P q and ||c||=1.
struct PressureMode {
    PetscOwner<Vec,VecDestroy> q,c,dual;
    PetscObjectState stamp=0;
    PetscObjectId id=0;
    bool usable=false;
    PetscBool enabled=PETSC_FALSE;
    static PetscErrorCode correct(KSP k,Vec b,Vec x,void* context) {
        PetscFunctionBeginUser;
        auto& s=*static_cast<PressureMode*>(context);
        Mat a;
        PetscCall(KSPGetOperators(k,nullptr,&a));
        PetscObjectState state;
        PetscObjectId key;
        PetscCall(MatGetState(a,&state));
        PetscCall(PetscObjectGetId((PetscObject)a,&key));
        if(!s.q.get()||key!=s.id||state!=s.stamp) {
            if(!s.q.get()) {
                PetscCall(VecDuplicate(x,s.q.put()));
                PetscCall(VecDuplicate(x,s.c.put()));
                PetscCall(VecDuplicate(x,s.dual.put()));
            }
            s.id=key; s.stamp=state;
            auto q=s.q.get(),c=s.c.get(),d=s.dual.get();
            PetscCall(VecSet(q,1.));
            PetscCall(MatGetDiagonal(a,d));
            PetscCall(VecReciprocal(d));
            for(int i=0;i<3;++i) {
                PetscCall(MatMult(a,q,c));
                PetscCall(VecPointwiseMult(c,d,c));
                PetscCall(VecAXPY(q,-.25,c));
            }
            PetscCall(VecNormalize(q,nullptr));
            PetscCall(MatMult(a,q,c));
            PetscReal n;
            PetscCall(VecNorm(c,NORM_2,&n));
            s.usable=std::isfinite(n)&&n>1.e-14;
            if(s.usable) {
                PetscCall(VecScale(q,1./n));
                PetscCall(VecScale(c,1./n));
                PetscCall(MatMultTranspose(a,c,d));
            }
            PetscCall(PetscPrintf(PetscObjectComm((PetscObject)k),"pressure_coarse active=%d image=%.12g\n",int(s.usable),double(n)));
        }
        if(s.usable) {
            PetscScalar bx,px;
            PetscCall(VecDotBegin(s.c.get(),b,&bx));
            PetscCall(VecDotBegin(s.dual.get(),x,&px));
            PetscCall(VecDotEnd(s.c.get(),b,&bx));
            PetscCall(VecDotEnd(s.dual.get(),x,&px));
            PetscCall(VecAXPY(x,bx-px,s.q.get()));
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};

struct State {
    PressureMode low;
    TraceResponse::Handle response;
    PetscOwner<PC,PCDestroy> fields;
    PetscOwner<Mat,MatDestroy> coupling;
    PetscOwner<Vec,VecDestroy> wall,pressure;
    std::vector<PetscInt> wall_offsets;
    std::unique_ptr<CompactSweep> compact;
    RoundTrip trip;
    PetscOwner<Vec,VecDestroy> predicted_velocity_load;
    int prediction_phase=0;
    bool traced_prediction=false;
};

inline PetscErrorCode destroy(PC pc) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    delete state;
    PetscFunctionReturn(PETSC_SUCCESS);
}
// Coarse-first restricted response: Q + H0 (I - S Q), restricted to
// interface rows and columns. Subtract the part already seen by H0.
// U = R Z, T = (R Z - H0 R S Z) E^{-1}. Use solves, never a dense inverse.
inline void project_solid(TraceResponse& r,KSP solver) {
    auto& wood=*r.shared;
    wood.reset(r.comm);
    EONSIM_PETSC(KSPSetUp(solver));
    auto* s=solid_coarse::borrow(solver);
    const int n=s?s->dim:0;
    if(!n||n>TraceWoodbury::cap) {
        EONSIM_PETSC(PetscPrintf(r.comm,"trace_shared rank=0 fallback=unsupported_dimension requested=%d\n",n));
        return;
    }
    TraceResponse::Vector u,t,full,z;
    EONSIM_PETSC(MatCreateVecs(r.shared_h,u.put(),t.put()));
    EONSIM_PETSC(VecDuplicate(s->z[0],full.put()));
    EONSIM_PETSC(VecDuplicate(u.get(),z.put()));
    auto restrict_to_wall=[&](Vec x,Vec y) {
        const PetscScalar *a=nullptr;
        PetscScalar *b=nullptr;
        EONSIM_PETSC(VecGetArrayRead(x,&a));
        EONSIM_PETSC(VecGetArrayWrite(y,&b));
        for(std::size_t i=0;i<r.offsets.size();++i) b[i]=a[r.offsets[i]];
        EONSIM_PETSC(VecRestoreArrayWrite(y,&b));
        EONSIM_PETSC(VecRestoreArrayRead(x,&a));
    };
    for(int j=0;j<n;++j) {
        restrict_to_wall(s->z[j],u.get());
        PetscScalar e[TraceWoodbury::cap]{};
        e[j]=1.;
        EONSIM_PETSC(s->solve(e,1));
        EONSIM_PETSC(VecSet(full.get(),0.));
        EONSIM_PETSC(VecMAXPY(full.get(),n,e,s->az));
        restrict_to_wall(full.get(),z.get());
        EONSIM_PETSC(MatMult(r.shared_h,z.get(),t.get()));
        EONSIM_PETSC(VecSet(full.get(),0.));
        EONSIM_PETSC(VecMAXPY(full.get(),n,e,s->z));
        restrict_to_wall(full.get(),z.get());
        EONSIM_PETSC(VecAYPX(t.get(),-1.,z.get()));
        wood.add(r.shared_b,r.shared_c,u.get(),t.get());
    }
    wood.finish();
    if(r.report) EONSIM_PETSC(PetscPrintf(r.comm,"trace_shared rank=%d fallback=none\n",n));
}
inline PetscErrorCode apply_base(PC pc,Vec rhs,Vec x);
inline PetscErrorCode setup(PC pc) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    Mat p=nullptr;
    PetscCall(PCGetOperators(pc,nullptr,&p));
    PetscBool report=PETSC_FALSE;
    PetscCall(PetscOptionsGetBool(nullptr,nullptr,"-nonlinear_correction_report",&report,nullptr));
    const double start=report?MPI_Wtime():0.;
    // PETSc 3.23 multiplicative splits request a complete row with a
    // null column IS. Keep their diagonal setup on the original AIJ.
    PetscObject split=nullptr;
    PetscCall(PetscObjectQuery((PetscObject)p,"EONSimSplitAIJ",&split));
    Mat nest=split?p:nullptr;
    if(nest) {
        PetscCheck(s->compact,PetscObjectComm((PetscObject)p),PETSC_ERR_SUP,"Missing compact MatNest consumer");
        p=(Mat)split;
    }
    PetscCall(PCSetOperators(s->fields.get(),p,p));
    PetscBool reuse=PETSC_FALSE;
    PetscCall(PCGetReusePreconditioner(pc,&reuse));
    PetscCall(PCSetReusePreconditioner(s->fields.get(),reuse));
    PetscCall(PCSetUp(s->fields.get()));
    const double fields_ready=report?MPI_Wtime():0.;
    const bool refresh=s->compact&&(!reuse||!s->compact->sf.get());
    if(refresh) PetscCall(s->compact->refresh(p,nest));
    if(refresh&&nest&&(s->trip.wanted||s->low.enabled)) {
        if(s->trip.wanted) PetscCall(s->trip.disable("requires assembled AIJ"));
        if(s->low.enabled) {
            PetscCall(PetscPrintf(PetscObjectComm((PetscObject)p),
                "optimization_fallback kernel=pressure_mode effective=base reason=MatNest\n"));
            s->low.enabled=PETSC_FALSE;
        }
    }
    if(refresh&&(s->trip.wanted||s->low.enabled)) {
        PC lower=nullptr;
        struct Handles { KSP* ptr=nullptr; ~Handles(){ PetscFree(ptr); } } sub;
        PetscInt n;
        PetscCall(KSPSetUp(s->compact->child[0]));
        PetscCall(KSPGetPC(s->compact->child[0],&lower));
        PetscCall(PCFieldSplitGetSubKSP(lower,&n,&sub.ptr));
        PetscCall(order_fields(PetscObjectComm((PetscObject)p),sub.ptr,n,fluid_roles));
        KSP velocity=sub.ptr[0];
        if(s->low.enabled) PetscCall(KSPSetPostSolve(sub.ptr[1],PressureMode::correct,&s->low));
        PetscCheck(velocity&&!nest,PetscObjectComm((PetscObject)p),PETSC_ERR_SUP,"trip requires M0 LOWER");
        PetscCall(s->trip.refresh(p,velocity,s->compact->child[1],s->compact->child[2],pc,apply_base));
    }
    if(report) PetscCall(PetscPrintf(PetscObjectComm((PetscObject)p),
        "trace_setup nest=%d refresh=%d split_seconds=%.12g coupling_seconds=%.12g\n",
        int(nest!=nullptr),int(refresh),fields_ready-start,MPI_Wtime()-fields_ready));
    if(s->response&&s->response->shared&&(!reuse||!s->response->shared_ready)) {
        PetscCallCXX(project_solid(*s->response,s->compact->child[1]));
        s->response->shared_ready=true;
        if(s->response->after_projection) {
            auto inspect=std::move(s->response->after_projection);
            s->response->after_projection={};
            PetscCallCXX(inspect(p));
        }
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
// MULTIPLICATIVE scatters the first split into its own RHS on every apply.
// Modify that private vector before LOWER uses it. The pressure KSP's own
// pre-solve callback (e.g. coarse monitoring) is left intact.
inline PetscErrorCode reduce_fluid_load(KSP fluid,Vec rhs,Vec,void* raw) {
    PetscFunctionBeginUser;
    PC pc=nullptr;
    IS pressure=nullptr;
    PetscCall(KSPGetPC(fluid,&pc));
    PetscCall(PCFieldSplitGetISByIndex(pc,1,&pressure));
    PetscCall(VecISAXPY(rhs,pressure,-1.,static_cast<Vec>(raw)));
    PetscFunctionReturn(PETSC_SUCCESS);
}
// The LOWER velocity solve has just produced uhat. Use its actual vector.
inline PetscErrorCode after_velocity(KSP k,Vec,Vec uhat,void* ctx) {
    PetscFunctionBeginUser;
    auto& s=*static_cast<State*>(ctx);
    if(!s.prediction_phase) PetscFunctionReturn(PETSC_SUCCESS);
    PetscCheck(s.prediction_phase==1,PetscObjectComm((PetscObject)k),PETSC_ERR_ORDER,"duplicate velocity prediction");
    PetscCall(MatMult(s.response->restricted_L.get(),uhat,s.predicted_velocity_load.get()));
    PetscCall(VecAXPY(s.wall.get(),-1.,s.predicted_velocity_load.get()));
    PetscCall(MatMult(s.coupling.get(),s.wall.get(),s.pressure.get()));
    if(s.response->model&&s.response->model->wood.dim)
        PetscCall(s.response->model->wood.force(s.wall.get()));
    s.prediction_phase=2;
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode before_pressure(KSP k,Vec rhs,Vec,void* ctx) {
    PetscFunctionBeginUser;
    auto& s=*static_cast<State*>(ctx);
    PetscCheck(s.prediction_phase==2,PetscObjectComm((PetscObject)k),PETSC_ERR_ORDER,"missing velocity prediction");
    PetscCall(VecAXPY(rhs,-1.,s.pressure.get()));
    s.prediction_phase=0;
    if(!s.traced_prediction) {
        PetscCall(PetscPrintf(s.response->comm,"joint_feedback level=%d rank=%d applied=1\n",
                    int(s.response->predict_level),s.response->model?s.response->model->wood.dim:0));
        s.traced_prediction=true;
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode apply_base(PC pc,Vec rhs,Vec x) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    // Read only the local trace. No copy or mutation of the monolithic RHS.
    const PetscScalar* src=nullptr;
    PetscScalar* dst=nullptr;
    PetscCall(VecGetArrayRead(rhs,&src));
    PetscCall(VecGetArrayWrite(s->wall.get(),&dst));
    for(std::size_t i=0;i<s->wall_offsets.size();++i) dst[i]=src[s->wall_offsets[i]];
    PetscCall(VecRestoreArrayWrite(s->wall.get(),&dst));
    PetscCall(VecRestoreArrayRead(rhs,&src));
    if(s->predicted_velocity_load.get()) {
        s->prediction_phase=1;
        PetscCall(s->compact->apply(pc,rhs,x));
        PetscCheck(!s->prediction_phase,PetscObjectComm((PetscObject)pc),PETSC_ERR_ORDER,"incomplete predicted sweep");
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscCall(MatMult(s->coupling.get(),s->wall.get(),s->pressure.get()));
    if(s->response&&s->response->shared) PetscCall(s->response->shared->force(s->wall.get()));
    if(s->response&&s->response->model&&s->response->model->wood.dim)
        PetscCall(s->response->model->wood.force(s->wall.get()));
    if(s->response&&s->response->active)
        s->response->force_status=TraceResponse::local_dot(s->response->u.get(),s->wall.get(),s->response->local_force);
    if(s->compact) {
        PetscCall(s->compact->apply(pc,rhs,x));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    // PETSc skips the outer setup callback when reusing P. The nested
    // FieldSplit sees the updated monolithic matrix state on every PCApply,
    // so forward the policy here too or it rebuilds against stale trace data.
    PetscBool reuse=PETSC_FALSE;
    PetscCall(PCGetReusePreconditioner(pc,&reuse));
    PetscCall(PCSetReusePreconditioner(s->fields.get(),reuse));
    PetscCall(PCApply(s->fields.get(),rhs,x));
    PCFailedReason failure=PC_NOERROR;
    PetscCall(PCGetFailedReason(s->fields.get(),&failure));
    PetscCall(PCSetFailedReason(pc,failure));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode apply(PC pc,Vec rhs,Vec x) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    if(s->trip.pending&&s->trip.generation) {
        Mat p=nullptr;
        PetscCall(PCGetOperators(pc,nullptr,&p));
        auto& trip=s->trip;
        PetscCall(trip.refresh(p,trip.velocity,trip.structure,trip.ale,pc,apply_base));
    }
    PetscCall(apply_base(pc,rhs,x));
    if(s->trip.wanted) PetscCall(s->trip.correct(x));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode view(PC pc,PetscViewer viewer) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    PetscCall(PCView(state->fields.get(),viewer));
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline void bind(MPI_Comm comm,KSP solver,Mat matrix,const PcBlock& root,Mat load,
                 const TraceResponse::Handle& response) {
    const auto& fluid=root.child("fluid");
    PC split=nullptr;
    EONSIM_PETSC(KSPGetPC(solver,&split));
    auto state=std::make_unique<State>();
    state->response=response;
    state->trip.configure(comm,matrix,root);
    EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-eon_p0_pressure",&state->low.enabled,nullptr));
    PetscInt rows=0,columns=0,begin=0,end=0;
    EONSIM_PETSC(MatGetLocalSize(load,&rows,&columns));
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    const bool compact=compact_trace_requested(comm);
    if(!compact&&(state->trip.wanted||state->low.enabled)) {
        if(state->trip.wanted) EONSIM_PETSC(state->trip.disable("Compact required"));
        if(state->low.enabled) {
            EONSIM_PETSC(PetscPrintf(comm,"optimization_fallback kernel=pressure_mode effective=base reason=Compact required\n"));
            state->low.enabled=PETSC_FALSE;
        }
    }
    bool valid=columns==static_cast<PetscInt>(fluid.trace_rows.size())&&
        rows==static_cast<PetscInt>(fluid.child("pressure").root_rows.size());
    if(compact) {
        // Direct gathers rely on owned-only offsets. A plan passed by a
        // caller must also match the actual split ordering and cover x once.
        std::vector<unsigned char> seen(end-begin,0);
        valid=valid&&root.begin==begin&&root.children.size()==3;
        for(const auto& block:root.children) {
            const auto& indices=block.root_rows;
            valid=valid&&indices==block.parent_rows&&std::is_sorted(indices.begin(),indices.end());
            for(auto row:indices) {
                if(row<begin||row>=end||seen[row-begin]) valid=false;
                else seen[row-begin]=1;
            }
        }
        valid=valid&&std::find(seen.begin(),seen.end(),0)==seen.end();
    }
    for(auto i:fluid.trace_rows) {
        valid=valid&&i>=begin&&i<end;
        state->wall_offsets.push_back(i-begin);
    }
    common_check(comm,valid,"inconsistent nodal trace load ownership");
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(split)));
    *state->fields.put()=split;
    EONSIM_PETSC(PetscObjectReference(reinterpret_cast<PetscObject>(load)));
    *state->coupling.put()=load;
    EONSIM_PETSC(MatCreateVecs(load,state->wall.put(),state->pressure.put()));
    struct Children { KSP* values=nullptr; ~Children(){ PetscFree(values); } } children;
    PetscInt count=0;
    EONSIM_PETSC(PCFieldSplitGetSubKSP(split,&count,&children.values));
    common_check(comm,count==3&&fluid.nodal_correction,"trace reduction requires a leading LOWER fluid split");
    EONSIM_PETSC(order_fields(comm,children.values,count,physics_roles));
    frozen_space::bind(comm,solver,children.values,compact);
    ale_compact::bind(comm,children.values[2],compact);
    if(compact) {
        state->compact=std::make_unique<CompactSweep>();
        state->compact->prepare(comm,root,children.values);
        if(response&&(response->delta.policy.solid||response->delta.policy.mesh||response->delta.policy.velocity)) {
            // FieldSplit owns the child KSP and its square submatrix. Preserve
            // its symbolic extraction data: copy numeric values from a private
            // extraction, never replace an object behind the parent's back.
            struct ChildUpdates {
                PetscInt step=0,age=0;
                PetscOwner<Mat,MatDestroy> block[2];
                KSP velocity=nullptr; // borrowed from the fluid Schur split
            };
            auto work=std::make_shared<ChildUpdates>();
            auto* sweep=state->compact.get();
            const auto policy=response->delta.policy;
            if(policy.velocity) {
                common_check(comm,bool(response->native_block)&&!fluid.apply_nodal_velocity_inverse,
                             "-eon_velocity_refresh_interval needs native FSI COO and a separate velocity PC");
                PC fluid_pc=nullptr;
                Children sub;
                EONSIM_PETSC(KSPGetPC(sweep->child[0],&fluid_pc));
                EONSIM_PETSC(PCFieldSplitGetSubKSP(fluid_pc,&count,&sub.values));
                common_check(comm,count==2,"expected velocity and pressure subsolvers");
                EONSIM_PETSC(order_fields(comm,sub.values,count,fluid_roles));
                work->velocity=sub.values[0];
            }
            response->refresh_children=[comm,work,sweep,policy,source=response->native_block](Mat j,bool full) {
                ++work->step;
                if(full) { work->age=0; return; }
                ++work->age;
                for(int i=0;i<=2;++i) {
                    const auto interval=i==0?policy.velocity:(i==1?policy.solid:policy.mesh);
                    if(!interval||work->age%interval) continue;
                    const auto start=MPI_Wtime();
                    KSP sub=i==0?work->velocity:sweep->child[i];
                    Mat a=nullptr,p=nullptr;
                    EONSIM_PETSC(KSPGetOperators(sub,&a,&p));
                    common_check(comm,a==p,"local refresh needs matching child A and P");
                    Mat current=nullptr;
                    if(source) {
                        using Leaf=PcSchurUpdates::Leaf;
                        current=source(i==0?Leaf::Velocity:(i==1?Leaf::Solid:Leaf::Mesh));
                    } else {
                        auto& block=work->block[i-1];
                        auto is=sweep->rows[i].get();
                        EONSIM_PETSC(MatCreateSubMatrix(j,is,is,block.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX,block.put()));
                        current=block.get();
                    }
                    EONSIM_PETSC(MatCopy(current,p,SAME_NONZERO_PATTERN));
                    EONSIM_PETSC(KSPSetReusePreconditioner(sub,PETSC_FALSE));
                    EONSIM_PETSC(KSPSetOperators(sub,p,p));
                    EONSIM_PETSC(KSPSetUp(sub));
                    if(policy.report) EONSIM_PETSC(PetscPrintf(comm,
                        "selective_refresh correction=%" PetscInt_FMT " kind=%s seconds=%.10g\n",
                        work->step,i==0?"velocity":(i==1?"solid":"ale"),MPI_Wtime()-start));
                }
            };
        }
    }
    // Also retain the work Vec on the child in case it outlives this shell.
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(children.values[0]),
        "EONSimTracePressureLoad",reinterpret_cast<PetscObject>(state->pressure.get())));
    if(response&&response->predict_level) {
        PC lower=nullptr;
        Children sub;
        EONSIM_PETSC(KSPGetPC(children.values[0],&lower));
        EONSIM_PETSC(PCFieldSplitGetSubKSP(lower,&count,&sub.values));
        common_check(comm,count==2&&compact&&response->restricted_L.get(),"missing LOWER blocks for predictor");
        EONSIM_PETSC(VecDuplicate(state->wall.get(),state->predicted_velocity_load.put()));
        EONSIM_PETSC(order_fields(comm,sub.values,count,fluid_roles));
        EONSIM_PETSC(KSPSetPostSolve(sub.values[0],after_velocity,state.get()));
        EONSIM_PETSC(KSPSetPreSolve(sub.values[1],before_pressure,state.get()));
    } else EONSIM_PETSC(KSPSetPreSolve(children.values[0],reduce_fluid_load,state->pressure.get()));
    PetscOwner<PC,PCDestroy> shell;
    EONSIM_PETSC(PCCreate(comm,shell.put()));
    EONSIM_PETSC(PCSetType(shell.get(),PCSHELL));
    EONSIM_PETSC(PCSetOperators(shell.get(),matrix,matrix));
    // Keep the live physical split visible to read-only solver diagnostics.
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(shell.get()),trace_fields_key,
        reinterpret_cast<PetscObject>(split)));
    if(state->trip.policy) {
        PetscContainer hook=nullptr;
        EONSIM_PETSC(PetscContainerCreate(comm,&hook));
        EONSIM_PETSC(PetscContainerSetPointer(hook,&state->trip));
        EONSIM_PETSC(PetscObjectCompose((PetscObject)shell.get(),"EONFeedback",(PetscObject)hook));
        EONSIM_PETSC(PetscContainerDestroy(&hook));
    }
    EONSIM_PETSC(PCShellSetContext(shell.get(),state.get()));
    EONSIM_PETSC(PCShellSetDestroy(shell.get(),destroy));
    state.release();
    EONSIM_PETSC(PCShellSetName(shell.get(),compact?
        "Nodal interface pressure load with compact sweep":"Nodal interface pressure load"));
    EONSIM_PETSC(PCShellSetSetUp(shell.get(),setup));
    EONSIM_PETSC(PCShellSetApply(shell.get(),apply));
    EONSIM_PETSC(PCShellSetView(shell.get(),view));
    EONSIM_PETSC(KSPSetPC(solver,shell.get()));
}
} // namespace eonsim::pc_detail::trace_load
