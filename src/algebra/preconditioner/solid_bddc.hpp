#pragma once
// Experimental structure PC. The only source of subdomain coefficients is
// the pre-exchange finite-element COO stream. Never split an assembled AIJ.
#include "pc_internal.hpp"
#include "../../core/collective_stage.hpp"
#include <petscsf.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <unordered_map>

namespace eonsim::pc_detail::solid_bddc {
using Matrix=PetscOwner<Mat,MatDestroy>;
using Forest=PetscOwner<PetscSF,PetscSFDestroy>;
constexpr char key[]="EONSimSolidLocalContributions";

// The nonlinear system fixes this vector at COO preallocation. Its workspace
// (all shell applications) dies before the vector. The finalizer owns and
// releases only the graph. No references from the graph back to the root Mat.
struct Stream {
    const std::vector<PetscScalar>* values=nullptr;
    std::vector<PetscInt> rows,columns;
    struct Entry { PetscInt row,column; std::size_t slot; };
    std::vector<Entry> entries;
    std::vector<PetscInt> ids,owned;
    PetscInt begin=-1;
};
inline void capture(Mat root,const std::vector<PetscInt>& rows,const std::vector<PetscInt>& columns,
                    const std::vector<PetscScalar>& values) {
    char mode[24]{};
    EONSIM_PETSC(PetscOptionsGetString(nullptr,nullptr,"-pc_plan_solid_modes",mode,sizeof(mode),nullptr));
    if(std::string(mode)!="bddc") return;
    auto stream=std::make_unique<Stream>();
    stream->rows=rows; stream->columns=columns; stream->values=&values;
    PetscOwner<PetscContainer,PetscContainerDestroy> holder;
    EONSIM_PETSC(PetscContainerCreate(PETSC_COMM_SELF,holder.put()));
    EONSIM_PETSC(PetscContainerSetPointer(holder.get(),stream.get()));
#if PETSC_VERSION_GE(3,23,0)
    EONSIM_PETSC(PetscContainerSetCtxDestroy(holder.get(),[](void** ptr)->PetscErrorCode {
        delete static_cast<Stream*>(*ptr); *ptr=nullptr; return PETSC_SUCCESS;
    }));
#else
    EONSIM_PETSC(PetscContainerSetUserDestroy(holder.get(),[](void* ptr)->PetscErrorCode {
        delete static_cast<Stream*>(ptr); return PETSC_SUCCESS;
    }));
#endif
    (void)stream.release();
    EONSIM_PETSC(PetscObjectCompose(reinterpret_cast<PetscObject>(root),key,
                                    reinterpret_cast<PetscObject>(holder.get())));
}

inline Forest remote_rows(Mat root,const std::vector<PetscInt>& ids) {
    PetscLayout layout;
    Forest sf;
    EONSIM_PETSC(MatGetLayouts(root,&layout,nullptr));
    EONSIM_PETSC(PetscSFCreate(PetscObjectComm(reinterpret_cast<PetscObject>(root)),sf.put()));
    EONSIM_PETSC(PetscSFSetGraphLayout(sf.get(),layout,static_cast<PetscInt>(ids.size()),
                                      nullptr,PETSC_COPY_VALUES,ids.data()));
    return sf;
}
inline std::vector<PetscInt> gather(PetscSF sf,const std::vector<PetscInt>& owners,std::size_t n) {
    std::vector<PetscInt> values(n);
    EONSIM_PETSC(PetscSFBcastBegin(sf,MPIU_INT,owners.data(),values.data(),MPI_REPLACE));
    EONSIM_PETSC(PetscSFBcastEnd(sf,MPIU_INT,owners.data(),values.data(),MPI_REPLACE));
    return values;
}

// Match both row and column against PCFieldSplit's owned solid IS. Ghost
// aliases, mesh time factors and projection weights have already entered COO.
inline void restrict_stream(MPI_Comm comm,Mat root,const PcBlock& node,Stream& s) {
    if(s.begin>=0) {
        common_check(comm,s.owned==node.root_rows&&s.begin==node.begin,"BDDC solid numbering changed");
        return;
    }
    PetscInt first,last;
    EONSIM_PETSC(MatGetOwnershipRange(root,&first,&last));
    std::vector<PetscInt> owned(last-first,-1);
    bool valid=true;
    for(std::size_t i=0;i<node.root_rows.size();++i) {
        const auto row=node.root_rows[i];
        if(row<first||row>=last) valid=false;
        else owned[row-first]=node.begin+static_cast<PetscInt>(i);
    }
    std::unordered_map<PetscInt,PetscInt> index;
    for(const auto* ids:{&s.rows,&s.columns})for(auto id:*ids)index.emplace(id,-1);
    common_check(comm,valid&&index.size()<=static_cast<std::size_t>(std::numeric_limits<PetscInt>::max()),
                 "invalid BDDC root numbering");
    std::vector<PetscInt> keys;
    keys.reserve(index.size());
    for(const auto& kv:index)keys.push_back(kv.first);
    const auto sf=remote_rows(root,keys);
    const auto solid=gather(sf.get(),owned,keys.size());
    for(std::size_t i=0;i<keys.size();++i)index.at(keys[i])=solid[i];
    std::vector<Stream::Entry> entries;
    std::vector<PetscInt> ids;
    // Keep only points participating in this rank's local solid bilinear form.
    for(std::size_t i=0;i<s.rows.size();++i) {
        const auto row=index.at(s.rows[i]),col=index.at(s.columns[i]);
        if(row>=0&&col>=0) {
            entries.push_back({row,col,i});
            ids.push_back(row); ids.push_back(col);
        }
    }
    std::sort(ids.begin(),ids.end());
    ids.erase(std::unique(ids.begin(),ids.end()),ids.end());
    for(auto& entry:entries) {
        entry.row=std::lower_bound(ids.begin(),ids.end(),entry.row)-ids.begin();
        entry.column=std::lower_bound(ids.begin(),ids.end(),entry.column)-ids.begin();
    }
    s.ids=std::move(ids); s.entries=std::move(entries);
    s.owned=node.root_rows; s.begin=node.begin;
    std::vector<PetscInt>().swap(s.rows);
    std::vector<PetscInt>().swap(s.columns);
}

struct State {
    Stream* stream=nullptr;
    std::string prefix;
    Forest map;
    PetscOwner<MatNullSpace,MatNullSpaceDestroy> near;
    PetscOwner<PC,PCDestroy> inner;
    PetscInt generations=0;
};

// MatZeroRows replaces only constrained rows. Give each incident subdomain
// 1/multiplicity of that identity row, leaving all free equations unchanged.
inline std::vector<PetscInt> constrained(MPI_Comm comm,Mat p,State& state) {
    const auto& s=*state.stream;
    PetscInt first,last;
    EONSIM_PETSC(MatGetOwnershipRange(p,&first,&last));
    common_check(comm,first==s.begin&&static_cast<std::size_t>(last-first)==s.owned.size(),
                 "BDDC ownership changed");
    const PetscInt* count=nullptr;
    EONSIM_PETSC(PetscSFComputeDegreeBegin(state.map.get(),&count));
    EONSIM_PETSC(PetscSFComputeDegreeEnd(state.map.get(),&count));
    bool covered=true;
    std::vector<PetscInt> fixed(last-first,0);
    for(PetscInt i=first;i<last;++i) {
        covered=covered&&count[i-first]>0;
        const PetscInt* columns;
        const PetscScalar* values;
        PetscInt n;
        EONSIM_PETSC(MatGetRow(p,i,&n,&columns,&values));
        bool unit=true,diag=false;
        for(PetscInt j=0;j<n;++j) {
            if(columns[j]==i) diag=values[j]==1.;
            else if(values[j]!=0.) unit=false;
        }
        EONSIM_PETSC(MatRestoreRow(p,i,&n,&columns,&values));
        if(unit&&diag) fixed[i-first]=count[i-first];
    }
    common_check(comm,covered,"BDDC solid row absent from all element contributions");
    return gather(state.map.get(),fixed,s.ids.size());
}

inline Matrix unassembled(Mat p,Mat local,const std::vector<PetscInt>& ids) {
    MPI_Comm comm=PetscObjectComm(reinterpret_cast<PetscObject>(p));
    PetscInt n,m;
    EONSIM_PETSC(MatGetSize(p,&n,nullptr));
    EONSIM_PETSC(MatGetLocalSize(p,&m,nullptr));
    PetscOwner<ISLocalToGlobalMapping,ISLocalToGlobalMappingDestroy> map;
    EONSIM_PETSC(ISLocalToGlobalMappingCreate(comm,1,static_cast<PetscInt>(ids.size()),ids.data(),PETSC_COPY_VALUES,map.put()));
    Matrix a;
    EONSIM_PETSC(MatCreateIS(comm,1,m,m,n,n,map.get(),map.get(),a.put()));
    EONSIM_PETSC(MatISSetLocalMat(a.get(),local));
    EONSIM_PETSC(MatAssemblyBegin(a.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(a.get(),MAT_FINAL_ASSEMBLY));
    return a;
}
inline double difference(Mat p,Mat a,double norm) {
    Matrix diff;
    PetscReal d;
    EONSIM_PETSC(MatConvert(a,MATAIJ,MAT_INITIAL_MATRIX,diff.put()));
    EONSIM_PETSC(MatAXPY(diff.get(),-1.,p,DIFFERENT_NONZERO_PATTERN));
    EONSIM_PETSC(MatNorm(diff.get(),NORM_FROBENIUS,&d));
    return d/norm;
}

// Factor the symmetric part as indefinite first. A failed pivot count cannot
// justify the SPD hint needed by adaptive deluxe. In that case enforce strict
// diagonal dominance only on deficient rows and recheck after rounding.
inline bool positive(Mat a,PetscInt n) {
#if defined(PETSC_HAVE_MUMPS)
    Matrix f;
    MatFactorInfo info;
    MatFactorError err;
    PetscInt neg=0,zero=0,pos=0;
    EONSIM_PETSC(MatFactorInfoInitialize(&info));
    EONSIM_PETSC(MatGetFactor(a,MATSOLVERMUMPS,MAT_FACTOR_CHOLESKY,f.put()));
    EONSIM_PETSC(MatMumpsSetIcntl(f.get(),13,1));
    EONSIM_PETSC(MatMumpsSetIcntl(f.get(),24,1));
    EONSIM_PETSC(MatCholeskyFactorSymbolic(f.get(),a,nullptr,&info));
    EONSIM_PETSC(MatCholeskyFactorNumeric(f.get(),a,&info));
    EONSIM_PETSC(MatFactorGetError(f.get(),&err));
    if(err!=MAT_FACTOR_NOERROR)return false;
    EONSIM_PETSC(MatGetInertia(f.get(),&neg,&zero,&pos));
    return !neg&&!zero&&pos==n;
#else
    (void)a; (void)n;
    return false;
#endif
}
inline double make_positive(Mat a,PetscInt n) {
    if(!n||positive(a,n))return 0.;
    PetscReal norm=0.;
    EONSIM_PETSC(MatNorm(a,NORM_INFINITY,&norm));
    const double floor=std::max(1.,norm)*1.e-10;
    std::vector<double> shift(n);
    for(int pass=0;pass<2;++pass) {
        for(PetscInt i=0;i<n;++i) {
            const PetscInt* col;
            const PetscScalar* val;
            PetscInt count;
            EONSIM_PETSC(MatGetRow(a,i,&count,&col,&val));
            double diag=0.,off=0.;
            for(PetscInt k=0;k<count;++k) {
                if(col[k]==i)diag=val[k];
                else off+=std::abs(val[k]);
            }
            EONSIM_PETSC(MatRestoreRow(a,i,&count,&col,&val));
            if(pass&&!(diag>off))throw std::runtime_error("failed to establish SPD for structural proxy");
            if(!pass)shift[i]=std::max(0.,off+floor-diag);
        }
        if(!pass) {
            for(PetscInt i=0;i<n;++i)if(shift[i])EONSIM_PETSC(MatSetValue(a,i,i,shift[i],ADD_VALUES));
            EONSIM_PETSC(MatAssemblyBegin(a,MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(a,MAT_FINAL_ASSEMBLY));
        }
    }
    return *std::max_element(shift.begin(),shift.end());
}
inline Matrix local_matrix(const Stream& s,const std::vector<PetscInt>& fixed,bool proxy) {
    const auto n=static_cast<PetscInt>(s.ids.size());
    std::vector<PetscInt> count(n,1);
    for(const auto& e:s.entries)if(count[e.row]<n)++count[e.row];
    Matrix local;
    EONSIM_PETSC(MatCreateSeqAIJ(PETSC_COMM_SELF,n,n,0,count.data(),local.put()));
    for(const auto& e:s.entries) {
        if(fixed[e.row]||(proxy&&fixed[e.column]))continue;
        const auto value=s.values->at(e.slot);
        if(!std::isfinite(value))throw std::runtime_error("nonfinite structural COO contribution");
        EONSIM_PETSC(MatSetValue(local.get(),e.row,e.column,value,ADD_VALUES));
    }
    for(PetscInt i=0;i<n;++i)EONSIM_PETSC(MatSetValue(local.get(),i,i,fixed[i]?1./fixed[i]:0.,ADD_VALUES));
    EONSIM_PETSC(MatAssemblyBegin(local.get(),MAT_FINAL_ASSEMBLY));
    EONSIM_PETSC(MatAssemblyEnd(local.get(),MAT_FINAL_ASSEMBLY));
    if(proxy&&n) {
        Matrix t;
        EONSIM_PETSC(MatTranspose(local.get(),MAT_INITIAL_MATRIX,t.put()));
        EONSIM_PETSC(MatAXPY(local.get(),1.,t.get(),DIFFERENT_NONZERO_PATTERN));
        EONSIM_PETSC(MatScale(local.get(),.5));
    }
    return local;
}

inline void rebuild(State& state,Mat p) {
    const auto start=MPI_Wtime();
    MPI_Comm comm=PetscObjectComm(reinterpret_cast<PetscObject>(p));
    const auto& s=*state.stream;
    const auto fixed=constrained(comm,p,state);
    PetscReal norm;
    EONSIM_PETSC(MatNorm(p,NORM_FROBENIUS,&norm));
    common_check(comm,norm>0.&&std::isfinite(norm),"invalid structural operator for BDDC");
    double reconstruction;
    {
        Matrix local;
        collective::local_stage(comm,"BDDC element assembly",[&] {local=local_matrix(s,fixed,false);});
        const auto original=unassembled(p,local.get(),s.ids);
        reconstruction=difference(p,original.get(),norm);
        common_check(comm,reconstruction<=1.e-11,"BDDC reconstruction does not match current solid block");
    }
    double shift=0.;
    std::vector<PetscInt> boundary;
    Matrix local;
    collective::local_stage(comm,"BDDC symmetric proxy",[&] {
        local=local_matrix(s,fixed,true);
        shift=make_positive(local.get(),static_cast<PetscInt>(s.ids.size()));
        for(std::size_t i=0;i<fixed.size();++i)if(fixed[i])boundary.push_back(static_cast<PetscInt>(i));
    });
    auto proxy=unassembled(p,local.get(),s.ids);
    const double proxy_change=difference(p,proxy.get(),norm);
    common_check(comm,std::isfinite(proxy_change),"nonfinite BDDC proxy change");
    EONSIM_PETSC(MatSetOption(proxy.get(),MAT_SPD,PETSC_TRUE));
    if(state.near.get()) EONSIM_PETSC(MatSetNearNullSpace(proxy.get(),state.near.get()));
    int active=s.ids.size()>boundary.size()?1:0;
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,&active,1,MPI_INT,MPI_SUM,comm));
    PetscOwner<PC,PCDestroy> next;
    EONSIM_PETSC(PCCreate(comm,next.put()));
    EONSIM_PETSC(PCSetOptionsPrefix(next.get(),state.prefix.c_str()));
    if(active>1) {
        EONSIM_PETSC(PCSetOperators(next.get(),proxy.get(),proxy.get()));
        EONSIM_PETSC(PCSetType(next.get(),PCBDDC));
        EONSIM_PETSC(PCSetFromOptions(next.get()));
        PetscBool expected=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(next.get()),PCBDDC,&expected));
        common_check(comm,expected,"the structural MATIS child must use PCBDDC");
        PetscOwner<IS,ISDestroy> is;
        EONSIM_PETSC(ISCreateGeneral(PETSC_COMM_SELF,static_cast<PetscInt>(boundary.size()),
                                     boundary.data(),PETSC_COPY_VALUES,is.put()));
        EONSIM_PETSC(PCBDDCSetDirichletBoundariesLocal(next.get(),is.get()));
    } else {
        EONSIM_PETSC(PCSetOperators(next.get(),p,p));
        EONSIM_PETSC(PCSetType(next.get(),PCJACOBI));
    }
    EONSIM_PETSC(PCSetUp(next.get()));
    state.inner=std::move(next);
    double metrics[]={shift,MPI_Wtime()-start};
    collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,metrics,2,MPI_DOUBLE,MPI_MAX,comm));
    EONSIM_PETSC(PetscPrintf(comm,"solid_bddc generation=%" PetscInt_FMT
        " active=%d reconstruction=%.12g proxy_change=%.12g max_shift=%.12g setup_s=%.9g method=%s\n",
        ++state.generations,active,reconstruction,proxy_change,metrics[0],metrics[1],
        active>1?"bddc":"jacobi_single_subdomain"));
}
inline PetscErrorCode setup(PC pc) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    Mat p=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    PetscCall(PCGetOperators(pc,nullptr,&p));
    try {rebuild(*state,p);}
    catch(const std::exception& e) {
        SETERRQ(PetscObjectComm(reinterpret_cast<PetscObject>(pc)),PETSC_ERR_LIB,"%s",e.what());
    }
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode apply(PC pc,Vec b,Vec x) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    PetscCall(PCApply(state->inner.get(),b,x));
    PetscFunctionReturn(PETSC_SUCCESS);
}
inline PetscErrorCode destroy(PC pc) {
    PetscFunctionBeginUser;
    State* state=nullptr;
    PetscCall(PCShellGetContext(pc,&state));
    delete state;
    PetscFunctionReturn(PETSC_SUCCESS);
}

inline void configure(MPI_Comm comm,Mat root,KSP ksp,PC pc,const PcBlock& node,
                      PetscOwner<MatNullSpace,MatNullSpaceDestroy> near) {
    PetscObject object=nullptr;
    EONSIM_PETSC(PetscObjectQuery(reinterpret_cast<PetscObject>(root),key,&object));
    common_check(comm,object,"solid BDDC requires the original FSI COO assembly (-fsi_coo true)");
    auto state=std::make_unique<State>();
    void* memory=nullptr;
    EONSIM_PETSC(PetscContainerGetPointer(reinterpret_cast<PetscContainer>(object),&memory));
    state->stream=static_cast<Stream*>(memory);
    restrict_stream(comm,root,node,*state->stream);
    state->near=std::move(near);
    const char* raw=nullptr;
    EONSIM_PETSC(KSPGetOptionsPrefix(ksp,&raw));
    state->prefix=std::string(raw?raw:"")+"inner_";
    EONSIM_PETSC(KSPSetType(ksp,KSPPREONLY));
    EONSIM_PETSC(PCSetType(pc,PCNONE));
    EONSIM_PETSC(PCSetType(pc,PCSHELL));
    EONSIM_PETSC(KSPSetFromOptions(ksp));
    PetscBool shell=PETSC_FALSE,single=PETSC_FALSE,reuse=PETSC_FALSE;
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(pc),PCSHELL,&shell));
    EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(ksp),KSPPREONLY,&single));
    EONSIM_PETSC(KSPGetReusePreconditioner(ksp,&reuse));
    common_check(comm,shell&&single&&!reuse,"solid BDDC requires PREONLY/SHELL without inner reuse");
    Mat p;
    EONSIM_PETSC(KSPGetOperators(ksp,nullptr,&p));
    state->map=remote_rows(p,state->stream->ids);
    EONSIM_PETSC(PCShellSetName(pc,"Solid element BDDC"));
    EONSIM_PETSC(PCShellSetContext(pc,state.get()));
    EONSIM_PETSC(PCShellSetDestroy(pc,destroy));
    (void)state.release();
    EONSIM_PETSC(PCShellSetSetUp(pc,setup));
    EONSIM_PETSC(PCShellSetApply(pc,apply));
}
} // namespace eonsim::pc_detail::solid_bddc
