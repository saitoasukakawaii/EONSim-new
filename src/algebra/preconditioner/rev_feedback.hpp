#pragma once
#include "rev_mode.hpp"
#include <memory>
#include <algorithm>

// A right PC for the constrained monolithic equation. Keep the configured
// physics leaves and USER pressure matrix, but place the extra sweeps on either
// side of the pressure solve. No Mat or Vec is gathered on a root rank.
namespace eonsim::pc_detail::rev {
using Vector=PetscOwner<Vec,VecDestroy>;
using Matrix=PetscOwner<Mat,MatDestroy>;
enum Field {U,S,M,P,N};
struct Split {
    KSP* handles=nullptr;
    ~Split(){ (void)PetscFree(handles); }
};
struct Blocks {
    PetscOwner<IS,ISDestroy> ids[N];
    std::vector<PetscInt> local[N];
    Matrix us,um,su,ms,pu,ps,pm,up,sp;
    Mode mode=Mode::off;
    PetscObjectState graph=0;
    Mat source=nullptr;
    void update(Mat j) {
        PetscObjectState now=0;
        EONSIM_PETSC(MatGetNonzeroState(j,&now));
        const bool first=!source;
        if(first) { source=j; graph=now; }
        common_check(PetscObjectComm((PetscObject)j),source==j&&graph==now,"REV graph changed");
        auto block=[&](Matrix& dst,Field i,Field k, bool negative=true) {
            EONSIM_PETSC(MatCreateSubMatrix(j,ids[i].get(),ids[k].get(),
                           first?MAT_INITIAL_MATRIX:MAT_REUSE_MATRIX,dst.put()));
            // Store the off-diagonal sign once, not on each PC application.
            if(negative) EONSIM_PETSC(MatScale(dst.get(),-1.));
        };
        block(su,S,U); block(ms,M,S); block(pu,P,U);
        if(mode>=Mode::compact) {
            block(sp,S,P);
            if(mode==Mode::upper) block(up,U,P);
            if(mode==Mode::coupled) { block(us,U,S); block(um,U,M); }
        } else {
            block(us,U,S); block(um,U,M); block(ps,P,S); block(pm,P,M);
            block(up,U,P,false); block(sp,S,P,false);
        }
    }
};
struct State {
    RoundTrip trip;
    bool observed=false;
    std::shared_ptr<Blocks> blocks;
    PetscOwner<PC,PCDestroy> split;
    KSP leaf[N]={};
    Vector rhs[N],out[N],work[N],back[3];
    Matrix load,hb,inverse;
    Vector trace,pressure_load;
    std::vector<PetscInt> trace_offsets;
    Mode mode=Mode::off;
    PetscLogEvent forward=0,pressure=0,backward=0;
    // Use separate right-hand sides on each pass. d_m is not a pressure load.
    // q response: u, then wall -> mesh, optionally returning through u.
    PetscErrorCode sweep(Vector* x,int steps) {
        PetscFunctionBeginUser;
        auto& b=*blocks;
        PetscCall(KSPSolve(leaf[U],rhs[U].get(),x[U].get()));
        for(int j=0;j<(steps==3?2:1);++j) {
            PetscCall(MatMultAdd(b.su.get(),x[U].get(),rhs[S].get(),work[S].get()));
            PetscCall(KSPSolve(leaf[S],work[S].get(),x[S].get()));
            PetscCall(MatMultAdd(b.ms.get(),x[S].get(),rhs[M].get(),work[M].get()));
            PetscCall(KSPSolve(leaf[M],work[M].get(),x[M].get()));
            if(steps>1) {
                PetscCall(MatMultAdd(b.us.get(),x[S].get(),rhs[U].get(),work[U].get()));
                PetscCall(MatMultAdd(b.um.get(),x[M].get(),work[U].get(),work[U].get()));
                PetscCall(KSPSolve(leaf[U],work[U].get(),x[U].get()));
            }
        }
        if(trip.wanted) PetscCall(trip.correct(nullptr,x[U].get(),x[S].get(),x[M].get()));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    // One solve per leaf. For predict/coupled the wall load uses b_s - T u0.
    // The pressure matrix and corrected velocity share the same refreshed H*B.
    PetscErrorCode compact() {
        PetscFunctionBeginUser;
        auto u=out[U].get(),p=out[P].get(),s=out[S].get(),m=out[M].get();
        PetscCall(PetscLogEventBegin(forward,0,0,0,0));
        if(mode==Mode::upper) PetscCall(MatMult(inverse.get(),rhs[U].get(),u));
        else PetscCall(KSPSolve(leaf[U],rhs[U].get(),u));
        Vec wall=rhs[S].get();
        if(mode==Mode::predict||mode==Mode::coupled) {
            wall=work[S].get();
            PetscCall(MatMultAdd(blocks->su.get(),u,rhs[S].get(),wall));
        }
        const PetscScalar* src=nullptr;
        PetscScalar* dst=nullptr;
        PetscCall(VecGetArrayRead(wall,&src));
        PetscCall(VecGetArrayWrite(trace.get(),&dst));
        for(std::size_t i=0;i<trace_offsets.size();++i) dst[i]=src[trace_offsets[i]];
        PetscCall(VecRestoreArrayWrite(trace.get(),&dst));
        PetscCall(VecRestoreArrayRead(wall,&src));
        PetscCall(MatMult(load.get(),trace.get(),pressure_load.get()));
        PetscCall(VecAXPY(rhs[P].get(),-1.,pressure_load.get()));
        PetscCall(MatMultAdd(blocks->pu.get(),u,rhs[P].get(),work[P].get()));
        PetscCall(PetscLogEventEnd(forward,0,0,0,0));
        PetscCall(PetscLogEventBegin(pressure,0,0,0,0));
        PetscCall(KSPSolve(leaf[P],work[P].get(),p));
        PetscCall(PetscLogEventEnd(pressure,0,0,0,0));
        PetscCall(PetscLogEventBegin(backward,0,0,0,0));
        if(mode==Mode::upper) {
            PetscCall(MatMultAdd(blocks->up.get(),p,rhs[U].get(),work[U].get()));
            PetscCall(KSPSolve(leaf[U],work[U].get(),u));
        } else {
            PetscCall(MatMult(hb.get(),p,work[U].get()));
            PetscCall(VecAXPY(u,-1.,work[U].get()));
        }
        PetscCall(MatMultAdd(blocks->su.get(),u,rhs[S].get(),work[S].get()));
        PetscCall(MatMultAdd(blocks->sp.get(),p,work[S].get(),work[S].get()));
        PetscCall(KSPSolve(leaf[S],work[S].get(),s));
        PetscCall(MatMultAdd(blocks->ms.get(),s,rhs[M].get(),work[M].get()));
        PetscCall(KSPSolve(leaf[M],work[M].get(),m));
        if(mode==Mode::coupled) {
            PetscCall(MatMult(blocks->us.get(),s,work[U].get()));
            PetscCall(MatMultAdd(blocks->um.get(),m,work[U].get(),work[U].get()));
            PetscCall(MatMult(inverse.get(),work[U].get(),rhs[U].get()));
            PetscCall(VecAXPY(u,1.,rhs[U].get()));
        }
        PetscCall(PetscLogEventEnd(backward,0,0,0,0));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode action(Vec b,Vec y) {
        PetscFunctionBeginUser;
        const PetscScalar* from=nullptr;
        PetscScalar* to=nullptr;
        PetscCall(VecGetArrayRead(b,&from));
        for(int i=0;i<N;++i) {
            PetscCall(VecGetArrayWrite(rhs[i].get(),&to));
            const auto& map=blocks->local[i];
            for(std::size_t k=0;k<map.size();++k) to[k]=from[map[k]];
            PetscCall(VecRestoreArrayWrite(rhs[i].get(),&to));
        }
        PetscCall(VecRestoreArrayRead(b,&from));
        if(mode>=Mode::compact) PetscCall(compact());
        else PetscCall(two_pass());
        PetscCall(VecGetArrayWrite(y,&to));
        for(int i=0;i<N;++i) {
            const PetscScalar* sub=nullptr;
            PetscCall(VecGetArrayRead(out[i].get(),&from));
            if(i<P&&mode<Mode::compact) PetscCall(VecGetArrayRead(back[i].get(),&sub));
            const auto& map=blocks->local[i];
            for(std::size_t k=0;k<map.size();++k) to[map[k]]=from[k]-(sub?sub[k]:0.);
            if(i<P&&mode<Mode::compact) PetscCall(VecRestoreArrayRead(back[i].get(),&sub));
            PetscCall(VecRestoreArrayRead(out[i].get(),&from));
        }
        PetscCall(VecRestoreArrayWrite(y,&to));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode two_pass() {
        PetscFunctionBeginUser;
        const int left=mode==Mode::early||mode==Mode::strong?3:
                       mode==Mode::left||mode==Mode::single?2:1;
        const int right=mode==Mode::late||mode==Mode::strong?3:
                        mode==Mode::right||mode==Mode::single?2:1;
        PetscCall(PetscLogEventBegin(forward,0,0,0,0));
        PetscCall(sweep(out,left));
        PetscCall(PetscLogEventEnd(forward,0,0,0,0));
        PetscCall(PetscLogEventBegin(pressure,0,0,0,0));
        Vec g=work[P].get(),p=out[P].get();
        PetscCall(MatMultAdd(blocks->pu.get(),out[U].get(),rhs[P].get(),g));
        PetscCall(MatMultAdd(blocks->ps.get(),out[S].get(),g,g));
        PetscCall(MatMultAdd(blocks->pm.get(),out[M].get(),g,g));
        PetscCall(KSPSolve(leaf[P],g,p));
        PetscCall(PetscLogEventEnd(pressure,0,0,0,0));
        PetscCall(PetscLogEventBegin(backward,0,0,0,0));
        PetscCall(MatMult(blocks->up.get(),p,rhs[U].get()));
        PetscCall(MatMult(blocks->sp.get(),p,rhs[S].get()));
        PetscCall(VecSet(rhs[M].get(),0.));
        PetscCall(sweep(back,right));
        if(!observed) {
            PetscCall(PetscPrintf(PetscObjectComm((PetscObject)p),"rev_apply mode=%s left=%d right=%d rank=%d\n",name(mode),left,right,trip.dim));
            observed=true;
        }
        PetscCall(PetscLogEventEnd(backward,0,0,0,0));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};
inline PetscErrorCode setup(PC pc) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    Mat j=nullptr;
    PetscCall(PCGetOperators(pc,nullptr,&j));
    PC split=s->split.get();
    PetscCall(PCSetOperators(split,j,j));
    PetscCall(PCSetReusePreconditioner(split,PETSC_FALSE));
    PetscCall(PCSetUp(split));
    Split a,f;
    PetscInt n=0;
    auto comm=PetscObjectComm((PetscObject)pc);
    PetscCall(PCFieldSplitGetSubKSP(split,&n,&a.handles));
    PetscCheck(n==3,comm,PETSC_ERR_ARG_WRONGSTATE,"REV needs three physics blocks");
    PetscCall(order_fields(comm,a.handles,n,physics_roles));
    PetscCall(KSPSetUp(a.handles[0]));
    PC fluid=nullptr;
    PetscCall(KSPGetPC(a.handles[0],&fluid));
    PetscCall(PCFieldSplitSchurGetSubKSP(fluid,&n,&f.handles));
    PetscCheck(n==2||n==3,comm,PETSC_ERR_ARG_WRONGSTATE,"REV expects fluid Schur");
    // The optional third Schur handle is PETSc's upper solve.
    PetscCall(order_fields(comm,f.handles,2,fluid_roles));
    s->leaf[U]=f.handles[0]; s->leaf[P]=f.handles[1];
    s->leaf[S]=a.handles[1]; s->leaf[M]=a.handles[2];
    for(auto k:s->leaf) {
        PetscBool fixed=PETSC_FALSE,nz=PETSC_FALSE;
        PetscCall(PetscObjectTypeCompare((PetscObject)k,KSPPREONLY,&fixed));
        PetscCall(KSPGetInitialGuessNonzero(k,&nz));
        PetscCheck(fixed&&!nz,comm,PETSC_ERR_ARG_INCOMP,"REV leaves require PREONLY with zero initial guess");
        PetscCall(KSPSetErrorIfNotConverged(k,PETSC_TRUE));
        PetscCall(KSPSetUp(k));
    }
    if(s->trip.wanted) PetscCall(s->trip.refresh(j,s->leaf[U],s->leaf[S],s->leaf[M]));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode apply(PC pc,Vec b,Vec y) {
    PetscFunctionBeginUser;
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    PetscCall(s->action(b,y));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode destroy(PC pc) {
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    delete s;
    return PETSC_SUCCESS;
}
inline PetscErrorCode view(PC pc,PetscViewer viewer) {
    State* s=nullptr;
    PetscCall(PCShellGetContext(pc,&s));
    return PCView(s->split.get(),viewer);
}
inline void bind(MPI_Comm comm,KSP ksp,Mat j,const PcBlock& root,PcSchurUpdates& updates,Mode mode,const SchurCache& cache) {
    common_check(comm,mode!=Mode::off&&root.nodal_trace&&root.children.size()==3,
                 "REV requires an enabled mode and physics nodal_trace");
    auto s=std::make_unique<State>();
    s->mode=mode;
    s->trip.configure(comm,j,root);
    if(s->trip.wanted&&(mode!=Mode::weak||s->trip.paired))
        EONSIM_PETSC(s->trip.disable("requires weak sweep without pressure condensation"));
    EONSIM_PETSC(PetscLogEventRegister("RevForward",PC_CLASSID,&s->forward));
    EONSIM_PETSC(PetscLogEventRegister("RevPressure",PC_CLASSID,&s->pressure));
    EONSIM_PETSC(PetscLogEventRegister("RevBack",PC_CLASSID,&s->backward));
    const auto& f=root.child("fluid");
    const PcBlock* nodes[N]={&f.child("velocity"),&root.child("solid"),&root.child("mesh"),&f.child("pressure")};
    auto blocks=std::make_shared<Blocks>();
    PetscInt start=0,end=0;
    EONSIM_PETSC(MatGetOwnershipRange(j,&start,&end));
    std::vector<unsigned char> seen(end-start);
    bool good=true;
    for(int i=0;i<N;++i) {
        const auto& rows=nodes[i]->root_rows;
        for(auto k:rows) {
            if(k<start||k>=end||seen[k-start]) good=false;
            else seen[k-start]=1;
            blocks->local[i].push_back(k-start);
        }
        EONSIM_PETSC(ISCreateGeneral(comm,rows.size(),rows.data(),PETSC_COPY_VALUES,blocks->ids[i].put()));
        EONSIM_PETSC(VecCreateMPI(comm,rows.size(),nodes[i]->global,s->rhs[i].put()));
        EONSIM_PETSC(VecDuplicate(s->rhs[i].get(),s->out[i].put()));
        EONSIM_PETSC(VecDuplicate(s->rhs[i].get(),s->work[i].put()));
        if(i<P&&mode<Mode::compact) EONSIM_PETSC(VecDuplicate(s->rhs[i].get(),s->back[i].put()));
    }
    common_check(comm,good&&std::all_of(seen.begin(),seen.end(),[](auto v){return v!=0;}),"REV incomplete split");
    s->blocks=blocks;
    blocks->mode=mode;
    if(mode>=Mode::compact) {
        auto retain=[](Matrix& owner,Mat a) {
            EONSIM_PETSC(PetscObjectReference((PetscObject)a));
            *owner.put()=a;
        };
        retain(s->load,cache.trace_load(f));
        retain(s->hb,cache.nodal_backsolve(f));
        retain(s->inverse,cache.nodal_inverse(f));
        EONSIM_PETSC(MatCreateVecs(s->load.get(),s->trace.put(),s->pressure_load.put()));
        std::vector<PetscInt> index(end-start,-1);
        for(std::size_t i=0;i<blocks->local[S].size();++i) index[blocks->local[S][i]]=i;
        for(auto row:f.trace_rows) {
            good=good&&row>=start&&row<end&&index[row-start]>=0;
            if(good) s->trace_offsets.push_back(index[row-start]);
        }
        PetscInt length=0;
        EONSIM_PETSC(VecGetLocalSize(s->trace.get(),&length));
        common_check(comm,good&&length==static_cast<PetscInt>(s->trace_offsets.size()),"REV trace ownership");
    }
    blocks->update(j);
    updates.refreshers.emplace_back([blocks](Mat matrix){blocks->update(matrix);});
    PC split=nullptr;
    EONSIM_PETSC(KSPGetPC(ksp,&split));
    EONSIM_PETSC(PetscObjectReference((PetscObject)split));
    *s->split.put()=split;
    PetscOwner<PC,PCDestroy> shell;
    EONSIM_PETSC(PCCreate(comm,shell.put()));
    EONSIM_PETSC(PCSetType(shell.get(),PCSHELL));
    EONSIM_PETSC(PCSetOperators(shell.get(),j,j));
    EONSIM_PETSC(PCShellSetContext(shell.get(),s.get()));
    EONSIM_PETSC(PCShellSetDestroy(shell.get(),destroy));
    s.release();
    EONSIM_PETSC(PCShellSetName(shell.get(),name(mode)));
    EONSIM_PETSC(PCShellSetSetUp(shell.get(),setup));
    EONSIM_PETSC(PCShellSetApply(shell.get(),apply));
    EONSIM_PETSC(PCShellSetView(shell.get(),view));
    EONSIM_PETSC(KSPSetPC(ksp,shell.get()));
    EONSIM_PETSC(PetscPrintf(comm,"rev_mode=%s rows=%" PetscInt_FMT "\n",name(mode),root.global));
}
} // namespace eonsim::pc_detail::rev
