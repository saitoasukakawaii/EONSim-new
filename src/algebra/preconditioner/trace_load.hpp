#pragma once
#include "pc_internal.hpp"
#include "frozen_space.hpp"
#include "../linear/outer_spmv.hpp"
#include "trace_response.hpp"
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
    nonlinear_detail::OuterSpMV sf_product,ale_product;

    void prepare(MPI_Comm comm,const PcBlock& root,KSP* solvers) {
        begin=root.begin;
        // compact_trace_requested has already checked agreement on these flags.
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_trace_sparse",&sparse,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_trace_direct",&direct,nullptr));
        EONSIM_PETSC(PetscOptionsGetBool(nullptr,nullptr,"-pc_trace_pack",&pack,nullptr));
        for(int i=0;i<3;++i) {
            child[i]=solvers[i];
            const auto& indices=root.children.at(i).root_rows;
            EONSIM_PETSC(ISCreateGeneral(comm,indices.size(),indices.data(),PETSC_COPY_VALUES,rows[i].put()));
        }
        // Preserve interleaved local numbering and the original product order.
        const auto& f=root.children[0].root_rows;
        const auto& s=root.children[1].root_rows;
        std::vector<PetscInt> columns(f.size()+s.size());
        std::merge(f.begin(),f.end(),s.begin(),s.end(),columns.begin());
        EONSIM_PETSC(ISCreateGeneral(comm,columns.size(),columns.data(),PETSC_COPY_VALUES,previous.put()));
        if(direct) collective::local_stage(comm,"Compact sweep transfer maps",[&] {
            // bind() verifies a disjoint owned partition. Precompute both
            // destinations, keeping the exact column order of the ALE matrix.
            for(int i=0;i<3;++i) {
                local_rows[i]=root.children[i].root_rows;
                for(auto& row:local_rows[i]) row-=begin;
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
    PetscErrorCode refresh(Mat p) {
        PetscFunctionBeginUser;
        const auto mode=sf.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        PetscCall(MatCreateSubMatrix(p,rows[1].get(),rows[0].get(),mode,sf.put()));
        if(sparse) {
            // ALE normally sees the solid trace alone. Check every numeric
            // refresh, including explicit zeros and off-rank fluid columns.
            // A null IS means every row has a nonzero entry.
            PetscOwner<IS,ISDestroy> nonzero;
            PetscCall(MatCreateSubMatrix(p,rows[2].get(),rows[0].get(),mode,mf.put()));
            PetscCall(MatFindNonzeroRows(mf.get(),nonzero.put()));
            PetscInt count=0;
            if(nonzero.get()) PetscCall(ISGetSize(nonzero.get(),&count));
            solid_only=nonzero.get()&&count==0;
        }
        // Keep independent symbolic products. The active column set can
        // change as fluid couplings appear or disappear on the same graph.
        auto& coupling=solid_only?ms:mfs;
        const auto reuse=coupling.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        PetscCall(MatCreateSubMatrix(p,rows[2].get(),solid_only?rows[1].get():previous.get(),reuse,coupling.put()));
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
            for(std::size_t j=0;j<map[i].size();++j) dst[map[i][j]]=src[j];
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
                const auto& map=local_rows[i];
                PetscCall(VecGetArrayRead(rhs,&src));
                if(!i) {
                    PetscCall(VecGetArrayWrite(b,&dst));
                    for(std::size_t j=0;j<map.size();++j) dst[j]=src[map[j]];
                    PetscCall(VecRestoreArrayWrite(b,&dst));
                } else {
                    PetscCall(VecGetArray(b,&dst));
                    for(std::size_t j=0;j<map.size();++j) dst[j]=src[map[j]]-dst[j];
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

struct State {
    TraceResponse::Handle response;
    PetscOwner<PC,PCDestroy> fields;
    PetscOwner<Mat,MatDestroy> coupling;
    PetscOwner<Vec,VecDestroy> wall,pressure;
    std::vector<PetscInt> wall_offsets;
    std::unique_ptr<CompactSweep> compact;
};

inline PetscErrorCode destroy(PC pc) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    delete state;
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode setup(PC pc) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    Mat p=nullptr;
    PetscCall(PCGetOperators(pc,nullptr,&p));
    // The outer Amat can be matrix-free. Both the split and trace are built on P.
    PetscCall(PCSetOperators(s->fields.get(),p,p));
    PetscBool reuse=PETSC_FALSE;
    PetscCall(PCGetReusePreconditioner(pc,&reuse));
    PetscCall(PCSetReusePreconditioner(s->fields.get(),reuse));
    PetscCall(PCSetUp(s->fields.get()));
    if(s->compact&&(!reuse||!s->compact->sf.get())) PetscCall(s->compact->refresh(p));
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
inline PetscErrorCode apply(PC pc,Vec rhs,Vec x) {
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
    PetscCall(MatMult(s->coupling.get(),s->wall.get(),s->pressure.get()));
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
inline PetscErrorCode view(PC pc,PetscViewer viewer) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    PetscCall(PCView(state->fields.get(),viewer));
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline void bind(MPI_Comm comm,KSP solver,Mat matrix,const PcBlock& root,Mat load,
                 const TraceResponse::Handle& response) {
    const auto& fluid=root.children.at(0);
    PC split=nullptr;
    EONSIM_PETSC(KSPGetPC(solver,&split));
    auto state=std::make_unique<State>();
    state->response=response;
    PetscInt rows=0,columns=0,begin=0,end=0;
    EONSIM_PETSC(MatGetLocalSize(load,&rows,&columns));
    EONSIM_PETSC(MatGetOwnershipRange(matrix,&begin,&end));
    const bool compact=compact_trace_requested(comm);
    bool valid=columns==static_cast<PetscInt>(fluid.trace_rows.size())&&
        rows==static_cast<PetscInt>(fluid.children.at(1).root_rows.size());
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
    frozen_space::bind(comm,solver,children.values,compact);
    if(compact) {
        state->compact=std::make_unique<CompactSweep>();
        state->compact->prepare(comm,root,children.values);
    }
    // Also retain the work Vec on the child in case it outlives this shell.
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(children.values[0]),
        "EONSimTracePressureLoad",reinterpret_cast<PetscObject>(state->pressure.get())));
    EONSIM_PETSC(KSPSetPreSolve(children.values[0],reduce_fluid_load,state->pressure.get()));
    PetscOwner<PC,PCDestroy> shell;
    EONSIM_PETSC(PCCreate(comm,shell.put()));
    EONSIM_PETSC(PCSetType(shell.get(),PCSHELL));
    EONSIM_PETSC(PCSetOperators(shell.get(),matrix,matrix));
    // Keep the live physical split visible to read-only solver diagnostics.
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(shell.get()),trace_fields_key,
        reinterpret_cast<PetscObject>(split)));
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
