#include "eonsim/vem_flow3d_petsc.hpp"
#include "eonsim/linear_system.hpp"
#include <petscsf.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>

namespace eonsim::flow3d {
namespace {
void validate(MPI_Comm comm,int n,const std::vector<Entry>& matrix,const std::vector<Term>& rhs,
              const std::vector<int>& requested,double tolerance) {
    const auto id=[n](int i){return i>=0&&i<n;};
    const auto limit=static_cast<std::size_t>(std::numeric_limits<PetscInt>::max());
    int max_n=0,any=0;
    double max_tol=0;
    if(MPI_Allreduce(&n,&max_n,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||
       MPI_Allreduce(&tolerance,&max_tol,1,MPI_DOUBLE,MPI_MAX,comm)!=MPI_SUCCESS)
        throw std::runtime_error("VEM PETSc parameter reduction failed");
    int bad=n<0||n!=max_n||!(tolerance>0)||!std::isfinite(tolerance)||tolerance!=max_tol||
        requested.size()>limit||rhs.size()>limit||
        !std::all_of(requested.begin(),requested.end(),id)||
        !std::all_of(matrix.begin(),matrix.end(),[&](const Entry& a) {
            return id(a.row)&&id(a.col)&&std::isfinite(a.value);
        })||!std::all_of(rhs.begin(),rhs.end(),[&](const Term& b) {
            return id(b.row)&&std::isfinite(b.value);
        });
    if(MPI_Allreduce(&bad,&any,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||any)
        throw std::runtime_error("Invalid distributed PETSc flow system");
}

struct Coo {
    std::vector<std::pair<int,int>> graph;
    std::vector<PetscScalar> values;

    void prepare(Mat a,const std::vector<Entry>& entries) {
        // PETSc may reorder row and column buffers. Retain the original
        // order for detecting graph changes and repacking numerical values.
        const auto storage=std::max<std::size_t>(1,entries.size());
        std::vector<PetscInt> rows(storage),cols(storage);
        values.resize(storage);
        graph.reserve(entries.size());
        for(std::size_t k=0;k<entries.size();++k) {
            rows[k]=entries[k].row;
            cols[k]=entries[k].col;
            graph.emplace_back(entries[k].row,entries[k].col);
        }
        EONSIM_PETSC(MatSetPreallocationCOO(a,static_cast<PetscCount>(entries.size()),rows.data(),cols.data()));
    }

    bool matches(const std::vector<Entry>& entries) const {
        return entries.size()==graph.size() &&
            std::equal(graph.begin(),graph.end(),entries.begin(),[](const auto& ij,const Entry& e) {
                return ij.first==e.row&&ij.second==e.col;
            });
    }

    void refresh(Mat a,const std::vector<Entry>& entries) {
        for(std::size_t k=0;k<entries.size();++k) values[k]=entries[k].value;
        // INSERT_VALUES still sums duplicate COO coordinates. It replaces
        // the old sum, including when this linearization contributes zero.
        EONSIM_PETSC(MatSetValuesCOO(a,values.data(),INSERT_VALUES));
    }
};

void assemble_rhs(Vec b,const std::vector<Term>& rhs) {
    EONSIM_PETSC(VecSet(b,0.));
    for(const auto& t:rhs) EONSIM_PETSC(VecSetValue(b,t.row,t.value,ADD_VALUES));
    EONSIM_PETSC(VecAssemblyBegin(b));
    EONSIM_PETSC(VecAssemblyEnd(b));
}

struct Gather {
    std::vector<int> ids;
    std::vector<double> values;
    PetscScalar empty=0.;
    PetscOwner<Vec,VecDestroy> local;
    PetscOwner<VecScatter,VecScatterDestroy> plan;

    void prepare(Vec x,const std::vector<int>& requested) {
        ids=requested;
        const auto count=static_cast<PetscInt>(ids.size());
        std::vector<PetscInt> indices(ids.begin(),ids.end());
        values.resize(ids.size());
        PetscOwner<IS,ISDestroy> from;
        // Ranks with zero requests still supply owned values to other ranks.
        EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,count,indices.data(),PETSC_COPY_VALUES,from.put()));
        EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,1,count,count?values.data():&empty,local.put()));
        EONSIM_PETSC(VecScatterCreate(x,from.get(),local.get(),nullptr,plan.put()));
    }

    void read(Vec x) {
        EONSIM_PETSC(VecScatterBegin(plan.get(),x,local.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecScatterEnd(plan.get(),x,local.get(),INSERT_VALUES,SCATTER_FORWARD));
    }
};
} // namespace

Update petsc_solve(MPI_Comm comm,int n,const std::vector<Entry>& matrix,
                   const std::vector<Term>& rhs,const std::vector<int>& requested,double tolerance) {
    validate(comm,n,matrix,rhs,requested,tolerance);
    if(n==0) return {};
    PetscOwner<Mat,MatDestroy> A;
    PetscOwner<Vec,VecDestroy> b,x,r;
    PetscOwner<KSP,KSPDestroy> ksp;
    EONSIM_PETSC(MatCreate(comm,A.put()));
    EONSIM_PETSC(MatSetSizes(A.get(),PETSC_DECIDE,PETSC_DECIDE,n,n));
    EONSIM_PETSC(MatSetType(A.get(),MATAIJ));
    EONSIM_PETSC(VecCreateMPI(comm,PETSC_DECIDE,n,b.put()));
    Coo coo;
    coo.prepare(A.get(),matrix);
    coo.refresh(A.get(),matrix);
    assemble_rhs(b.get(),rhs);
    EONSIM_PETSC(VecDuplicate(b.get(),x.put()));
    EONSIM_PETSC(VecDuplicate(b.get(),r.put()));
    EONSIM_PETSC(VecSet(x.get(),0.));
    PetscReal minimum=0;
    EONSIM_PETSC(MatGetRowMaxAbs(A.get(),r.get(),nullptr));
    EONSIM_PETSC(VecMin(r.get(),nullptr,&minimum));
    if(!(minimum>0)) throw LinearSolveFailure("Empty VEM PETSc matrix row");
    EONSIM_PETSC(KSPCreate(comm,ksp.put()));
    EONSIM_PETSC(KSPSetOperators(ksp.get(),A.get(),A.get()));
    EONSIM_PETSC(KSPSetType(ksp.get(),KSPGMRES));
    EONSIM_PETSC(KSPGMRESSetRestart(ksp.get(),std::min(120,n)));
    EONSIM_PETSC(KSPGMRESSetOrthogonalization(ksp.get(),KSPGMRESModifiedGramSchmidtOrthogonalization));
    PC pc=nullptr;
    EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
    EONSIM_PETSC(PCSetType(pc,PCNONE));
    EONSIM_PETSC(KSPSetTolerances(ksp.get(),0.,0.25*tolerance,PETSC_DEFAULT,3600));
    EONSIM_PETSC(KSPSetFromOptions(ksp.get()));
    EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
    KSPConvergedReason reason;
    PetscInt iterations=0;
    EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
    EONSIM_PETSC(KSPGetIterationNumber(ksp.get(),&iterations));
    if(reason<=0||iterations>std::numeric_limits<int>::max())
        throw LinearSolveFailure("VEM distributed PETSc KSP failed");
    Update result{};
    result.iterations=static_cast<int>(iterations);
    EONSIM_PETSC(MatMult(A.get(),x.get(),r.get()));
    EONSIM_PETSC(VecAYPX(r.get(),-1.,b.get()));
    EONSIM_PETSC(VecNorm(r.get(),NORM_2,&result.residual));
    if(!std::isfinite(result.residual)||result.residual>tolerance)
        throw LinearSolveFailure("VEM distributed PETSc true residual exceeded tolerance");
    Gather gather;
    gather.prepare(x.get(),requested);
    gather.read(x.get());
    result.values=gather.values;
    return result;
}

namespace {
// Stable address for the shell context. This object is destroyed (including
// its KSP work vectors) after any failed solve. No stale action can be reused.
struct SplitSystem {
    int n,primal;
    PressurePC mode;
    Coo coo;
    Gather gather;
    const Action* action=nullptr;
    PetscOwner<Mat,MatDestroy> pmat,shell;
    PetscOwner<Vec,VecDestroy> b,x,r;
    PetscOwner<KSP,KSPDestroy> ksp;
    KSP inner=nullptr; // Borrowed from the pressure PCKSP for this fixed graph.
    bool configured=false;

    static PetscErrorCode multiply(Mat a,Vec in,Vec out) {
        // A rank-local callback must never throw through PETSc or leave
        // peers blocked in assembly. Validate before inserting any rows.
        SplitSystem* self=nullptr;
        PetscCall(MatShellGetContext(a,&self));
        PetscCall(VecScatterBegin(self->gather.plan.get(),in,self->gather.local.get(),
                                  INSERT_VALUES,SCATTER_FORWARD));
        PetscCall(VecScatterEnd(self->gather.plan.get(),in,self->gather.local.get(),
                                INSERT_VALUES,SCATTER_FORWARD));
        std::vector<Term> rows;
        int bad=!self->action;
        try {
            if(!bad) rows=(*self->action)(self->gather.values);
            for(const auto& t:rows)
                if(t.row<0||t.row>=self->n||!std::isfinite(t.value)) bad=1;
        } catch(...) { bad=1; }
        const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(a));
        if(MPI_Allreduce(MPI_IN_PLACE,&bad,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
            return PETSC_ERR_MPI;
        if(bad) return PETSC_ERR_USER;
        PetscCall(VecSet(out,0.));
        for(const auto& t:rows) PetscCall(VecSetValue(out,t.row,t.value,ADD_VALUES));
        PetscCall(VecAssemblyBegin(out));
        PetscCall(VecAssemblyEnd(out));
        return PETSC_SUCCESS;
    }

    SplitSystem(MPI_Comm comm,int rows,int split,const std::vector<Entry>& matrix,
                const std::vector<int>& ids,PressurePC pressure_pc):n(rows),primal(split),mode(pressure_pc) {
        EONSIM_PETSC(VecCreateMPI(comm,PETSC_DECIDE,n,b.put()));
        EONSIM_PETSC(VecDuplicate(b.get(),x.put()));
        EONSIM_PETSC(VecDuplicate(b.get(),r.put()));
        gather.prepare(x.get(),ids);
        PetscInt first=0,last=0;
        EONSIM_PETSC(VecGetOwnershipRange(b.get(),&first,&last));
        const auto local=last-first;
        EONSIM_PETSC(MatCreate(comm,pmat.put()));
        EONSIM_PETSC(MatSetSizes(pmat.get(),local,local,n,n));
        EONSIM_PETSC(MatSetType(pmat.get(),MATAIJ));
        coo.prepare(pmat.get(),matrix);
        EONSIM_PETSC(MatCreateShell(comm,local,local,n,n,this,shell.put()));
        EONSIM_PETSC(MatShellSetOperation(shell.get(),MATOP_MULT,reinterpret_cast<void(*)(void)>(multiply)));
        EONSIM_PETSC(KSPCreate(comm,ksp.put()));
        EONSIM_PETSC(KSPSetOptionsPrefix(ksp.get(),"vem3d_"));
        EONSIM_PETSC(KSPSetType(ksp.get(),KSPFGMRES));
        EONSIM_PETSC(KSPGMRESSetRestart(ksp.get(),std::min(120,n)));
        EONSIM_PETSC(KSPGMRESSetOrthogonalization(ksp.get(),KSPGMRESModifiedGramSchmidtOrthogonalization));
        EONSIM_PETSC(KSPSetPCSide(ksp.get(),PC_RIGHT));
        EONSIM_PETSC(KSPSetNormType(ksp.get(),KSP_NORM_UNPRECONDITIONED));
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
        if(primal==n) {
            EONSIM_PETSC(PCSetType(pc,PCGAMG));
            return;
        }
        // Split owned IDs only. A rank can have an empty pressure slice.
        const PetscInt mid=std::clamp<PetscInt>(primal,first,last);
        PetscOwner<IS,ISDestroy> velocity,pressure;
        EONSIM_PETSC(ISCreateStride(comm,mid-first,first,1,velocity.put()));
        EONSIM_PETSC(ISCreateStride(comm,last-mid,mid,1,pressure.put()));
        EONSIM_PETSC(PCSetType(pc,PCFIELDSPLIT));
        EONSIM_PETSC(PCFieldSplitSetIS(pc,"primal",velocity.get()));
        EONSIM_PETSC(PCFieldSplitSetIS(pc,"pressure",pressure.get()));
        EONSIM_PETSC(PCFieldSplitSetType(pc,PC_COMPOSITE_SCHUR));
        EONSIM_PETSC(PCFieldSplitSetDiagUseAmat(pc,PETSC_FALSE));
        EONSIM_PETSC(PCFieldSplitSetOffDiagUseAmat(pc,PETSC_FALSE));
        EONSIM_PETSC(PCFieldSplitSetSchurFactType(pc,PC_FIELDSPLIT_SCHUR_FACT_FULL));
        EONSIM_PETSC(PCFieldSplitSetSchurPre(pc,PC_FIELDSPLIT_SCHUR_PRE_SELFP,nullptr));
    }

    void setup() {
        EONSIM_PETSC(KSPSetOperators(ksp.get(),shell.get(),pmat.get()));
        EONSIM_PETSC(KSPSetUp(ksp.get()));
        if(configured||primal==n) return;
        // The two KSPs become available only after FieldSplit setup.
        // One GAMG cycle approximates A00^{-1}. Both pressure modes use
        // A11 - A10 diag(A00)^{-1} A01, never the zero A11 alone.
        PC pc=nullptr;
        EONSIM_PETSC(KSPGetPC(ksp.get(),&pc));
        KSP* sub=nullptr;
        PetscInt count=0;
        EONSIM_PETSC(PCFieldSplitGetSubKSP(pc,&count,&sub));
        KSP velocity=count==2?sub[0]:nullptr,pressure=count==2?sub[1]:nullptr;
        EONSIM_PETSC(PetscFree(sub));
        if(count!=2) throw std::runtime_error("Unexpected VEM Schur block count");
        EONSIM_PETSC(KSPSetType(velocity,KSPPREONLY));
        EONSIM_PETSC(KSPGetPC(velocity,&pc));
        EONSIM_PETSC(PCSetType(pc,PCGAMG));
        EONSIM_PETSC(KSPSetType(pressure,KSPPREONLY));
        EONSIM_PETSC(KSPGetPC(pressure,&pc));
        if(mode==PressurePC::jacobi) {
            EONSIM_PETSC(PCSetType(pc,PCJACOBI));
        } else {
            // Use the assembled SELFP as both inner operator and Pmat.
            // Applying the symbolic Schur operator here would also invoke
            // GAMG for every pressure iteration. Preserve the negative
            // Schur sign. Outer FGMRES permits a variable inner accuracy.
            EONSIM_PETSC(PCSetType(pc,PCKSP));
            EONSIM_PETSC(PCSetUseAmat(pc,PETSC_FALSE));
            EONSIM_PETSC(PCKSPGetKSP(pc,&inner));
            EONSIM_PETSC(KSPSetType(inner,KSPGMRES));
            EONSIM_PETSC(KSPSetPCSide(inner,PC_LEFT));
            EONSIM_PETSC(KSPSetNormType(inner,KSP_NORM_PRECONDITIONED));
            EONSIM_PETSC(KSPGMRESSetRestart(inner,12));
            EONSIM_PETSC(KSPSetTolerances(inner,1e-2,0.,PETSC_DEFAULT,12));
            EONSIM_PETSC(KSPGetPC(inner,&pc));
            EONSIM_PETSC(PCSetType(pc,PCJACOBI));
        }
        configured=true;
    }

    Update solve(const Action& apply,const std::vector<Entry>& matrix,
                 const std::vector<Term>& rhs,double tolerance,FieldSplitStats* stats) {
        coo.refresh(pmat.get(),matrix);
        assemble_rhs(b.get(),rhs);
        EONSIM_PETSC(VecSet(x.get(),0.));
        PetscReal minimum=0;
        EONSIM_PETSC(MatGetRowMaxAbs(pmat.get(),r.get(),nullptr));
        EONSIM_PETSC(VecMin(r.get(),nullptr,&minimum));
        if(!(minimum>0)) throw LinearSolveFailure("Empty VEM preconditioner row");
        action=&apply;
        EONSIM_PETSC(KSPSetTolerances(ksp.get(),0.,0.25*tolerance,PETSC_DEFAULT,3600));
        setup();
        PetscInt before=0;
        if(inner&&stats) EONSIM_PETSC(KSPGetTotalIterations(inner,&before));
        EONSIM_PETSC(KSPSolve(ksp.get(),b.get(),x.get()));
        KSPConvergedReason reason;
        PetscInt iterations=0;
        EONSIM_PETSC(KSPGetConvergedReason(ksp.get(),&reason));
        EONSIM_PETSC(KSPGetIterationNumber(ksp.get(),&iterations));
        if(reason<=0||iterations>std::numeric_limits<int>::max())
            throw LinearSolveFailure("VEM FieldSplit KSP failed, reason "+std::to_string(reason));
        Update result{};
        result.iterations=static_cast<int>(iterations);
        EONSIM_PETSC(MatMult(shell.get(),x.get(),r.get()));
        action=nullptr;
        EONSIM_PETSC(VecAYPX(r.get(),-1.,b.get()));
        EONSIM_PETSC(VecNorm(r.get(),NORM_2,&result.residual));
        if(!std::isfinite(result.residual)||result.residual>tolerance)
            throw LinearSolveFailure("VEM FieldSplit unscaled shell residual exceeded tolerance");
        gather.read(x.get());
        result.values=gather.values;
        if(inner&&stats) {
            PetscInt after=0;
            EONSIM_PETSC(KSPGetTotalIterations(inner,&after));
            stats->pressure_iterations+=after-before;
        }
        return result;
    }
};
} // namespace

std::function<decltype(petsc_fieldsplit_solve)> make_petsc_fieldsplit_solver(
        PressurePC pressure,std::shared_ptr<FieldSplitStats> stats) {
    // Keep the slot shared, including across copies taken before the first
    // solve. Its pointee is never moved while referenced by a MatShell.
    auto session=std::make_shared<std::unique_ptr<SplitSystem>>();
    return [session,pressure,stats](MPI_Comm comm,int n,int primal,const Action& action,
                    const std::vector<Entry>& matrix,const std::vector<Term>& rhs,
                    const std::vector<int>& requested,double tolerance) -> Update {
        auto& s=*session;
        try {
            validate(comm,n,matrix,rhs,requested,tolerance);
            const int fields[]={primal,static_cast<int>(pressure)};
            int largest[2]{};
            if(MPI_Allreduce(fields,largest,2,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
                throw std::runtime_error("VEM PETSc field reduction failed");
            const bool invalid=fields[1]!=largest[1]||
                (pressure!=PressurePC::jacobi&&pressure!=PressurePC::gmres);
            int status=(invalid||primal!=largest[0]||primal>n||primal<0||(n&&(!primal||!action)))?2:
                       (!s||s->n!=n||s->primal!=primal||s->gather.ids!=requested||!s->coo.matches(matrix));
            if(MPI_Allreduce(MPI_IN_PLACE,&status,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS||status==2)
                throw std::runtime_error("Invalid VEM PETSc fields or action");
            if(status) s.reset();
            if(!n) return {};
            if(!s) s=std::make_unique<SplitSystem>(comm,n,primal,matrix,requested,pressure);
            return s->solve(action,matrix,rhs,tolerance,stats.get());
        } catch(...) {
            s.reset();
            throw;
        }
    };
}

Update petsc_fieldsplit_solve(MPI_Comm comm,int n,int primal,const Action& action,
                             const std::vector<Entry>& preconditioner,
                             const std::vector<Term>& rhs,const std::vector<int>& requested,
                             double tolerance) {
    return make_petsc_fieldsplit_solver()(comm,n,primal,action,preconditioner,rhs,requested,tolerance);
}
} // namespace eonsim::flow3d
