#pragma once
#include <petscmat.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

namespace eonsim::pc_detail::packed_icc {
#if PETSC_VERSION_GE(3,23,0) && defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
// Optional sequential ICC backend for the local ASM subdomains. PETSc owns the
// symbolic/numeric factorization and the original solve. Only the solve of a
// supported, independently checked factor is replaced. Never share work between
// matrices: an ASM reset may change both the local dimension and the ordering.
using Operation=void(*)(void);
using Symbolic=PetscErrorCode(*)(Mat,Mat,IS,const MatFactorInfo*);
using Numeric=PetscErrorCode(*)(Mat,Mat,const MatFactorInfo*);
using Solve=PetscErrorCode(*)(Mat,Vec,Vec);
inline constexpr char key[]="EONSimPackedICC";

// The global build disables contraction for assembly reproducibility. Use
// hardware FMA only here, in a separately verified approximate inverse.
inline double add_product(double x,double y,double sum) {
#if defined(FP_FAST_FMA) || defined(__FMA__)
    return std::fma(x,y,sum);
#else
    return x*y+sum;
#endif
}

struct Panel {
    PetscInt first,count;
    std::size_t column,value;
    bool triple;
    double d0,d1,d2,u01,u02,u12;
};

struct Context {
    Symbolic symbolic=nullptr;
    Numeric numeric=nullptr;
    Solve original=nullptr;
    std::vector<PetscInt> order;
    std::vector<Panel> panels;
    std::vector<std::uint16_t> columns;
    std::vector<double> values,work;

    // F = U^T D U. In the scalar SeqSBAIJ ICC representation, each row
    // contains -U above the diagonal followed by the reciprocal pivot.
    // Consecutive rows of vector elements often have identical tails after
    // RCM. Store one column stream and three coefficients per shared entry.
    bool pack(PetscInt n,const PetscInt* row,const PetscInt* col,const double* a) {
        panels.clear();
        columns.clear();
        values.clear();
        if(n<=0||n>std::numeric_limits<std::uint16_t>::max()||
           static_cast<std::size_t>(n)!=order.size()||row[0]!=0) return false;
        for(PetscInt i=0;i<n;++i) {
            if(row[i+1]<=row[i]||col[row[i+1]-1]!=i||order[i]<0||order[i]>=n) return false;
            for(PetscInt j=row[i];j<row[i+1]-1;++j)
                if(col[j]<=i||col[j]>=n||(j>row[i]&&col[j]<=col[j-1])) return false;
        }
        work.resize(n);
        values.reserve(row[n]-n);
        for(PetscInt i=0;i<n;) {
            const PetscInt b=row[i],end=row[i+1]-1;
            const bool triple=i+2<n && end-b>=2 && col[b]==i+1 && col[b+1]==i+2 &&
                row[i+2]-row[i+1]==end-b && row[i+3]-row[i+2]==end-b-1 &&
                col[row[i+1]]==i+2 &&
                std::equal(col+b+2,col+end,col+row[i+1]+1) &&
                std::equal(col+b+2,col+end,col+row[i+2]);
            Panel p{i,end-b-(triple?2:0),columns.size(),values.size(),triple,a[end],0,0,0,0,0};
            if(triple) {
                p.d1=a[row[i+2]-1]; p.d2=a[row[i+3]-1];
                p.u01=a[b]; p.u02=a[b+1]; p.u12=a[row[i+1]];
            }
            for(PetscInt j=0;j<p.count;++j) {
                columns.push_back(static_cast<std::uint16_t>(col[b+(triple?2:0)+j]));
                values.push_back(a[b+(triple?2:0)+j]);
                if(triple) {
                    values.push_back(a[row[i+1]+1+j]);
                    values.push_back(a[row[i+2]+j]);
                }
            }
            panels.push_back(p);
            i+=triple?3:1;
        }
        return !values.empty();
    }

    void apply(const double* rhs,double* x) {
        auto* t=work.data();
        for(std::size_t i=0;i<order.size();++i) t[i]=rhs[order[i]];
        for(const auto& p:panels) {
            const auto i=p.first;
            const auto* c=columns.data()+p.column;
            const auto* a=values.data()+p.value;
            const double z=t[i];
            t[i]=z*p.d0;
            if(p.triple) {
                const double y=t[i+1]+p.u01*z;
                const double w=t[i+2]+p.u02*z+p.u12*y;
                t[i+1]=y*p.d1; t[i+2]=w*p.d2;
                for(PetscInt j=0;j<p.count;++j,a+=3)
                    t[c[j]]=add_product(a[2],w,add_product(a[1],y,add_product(a[0],z,t[c[j]])));
            } else {
                for(PetscInt j=0;j<p.count;++j) t[c[j]]=add_product(a[j],z,t[c[j]]);
            }
        }
        for(auto it=panels.rbegin();it!=panels.rend();++it) {
            const auto& p=*it;
            const auto i=p.first;
            const auto* c=columns.data()+p.column;
            const auto* a=values.data()+p.value;
            double z=t[i];
            if(p.triple) {
                double y=t[i+1],w=t[i+2];
                for(PetscInt j=0;j<p.count;++j,a+=3) {
                    const double v=t[c[j]];
                    z=add_product(a[0],v,z);
                    y=add_product(a[1],v,y);
                    w=add_product(a[2],v,w);
                }
                y+=p.u12*w;
                z+=p.u01*y+p.u02*w;
                t[i+1]=y; t[i+2]=w;
            } else {
                for(PetscInt j=0;j<p.count;++j) z=add_product(a[j],t[c[j]],z);
            }
            t[i]=z;
        }
        for(std::size_t i=0;i<order.size();++i) x[order[i]]=t[i];
    }
};

inline PetscErrorCode solve(Mat f,Vec rhs,Vec x) {
    Context* ctx=nullptr;
    PetscCall(PetscObjectContainerQuery(reinterpret_cast<PetscObject>(f),key,&ctx));
    const double* b=nullptr;
    double* y=nullptr;
    PetscCall(VecGetArrayRead(rhs,&b));
    PetscCall(VecGetArrayWrite(x,&y));
    ctx->apply(b,y);
    PetscCall(VecRestoreArrayWrite(x,&y));
    PetscCall(VecRestoreArrayRead(rhs,&b));
    return PETSC_SUCCESS;
}

// Probe on every numeric refresh. A backend/layout change or incompatible
// permutation must leave the native solve in place, never a previous cache.
inline PetscErrorCode verify(Mat f,Context& ctx,bool& ok) {
    const auto n=static_cast<PetscInt>(ctx.order.size());
    std::vector<double> rhs(n),ref(n),test(n);
    for(PetscInt i=0;i<n;++i)
        rhs[i]=static_cast<double>((std::uint32_t(i)*2654435761u+1013904223u)>>8)/8388608.-1.;
    Vec b=nullptr,x=nullptr;
    PetscCall(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,rhs.data(),&b));
    PetscCall(VecCreateSeqWithArray(PETSC_COMM_SELF,1,n,ref.data(),&x));
    const auto error=ctx.original(f,b,x);
    PetscCall(VecDestroy(&x));
    PetscCall(VecDestroy(&b));
    PetscCall(error);
    ctx.apply(rhs.data(),test.data());
    double scale=0.,diff=0.;
    for(PetscInt i=0;i<n;++i) {
        if(!std::isfinite(ref[i])||!std::isfinite(test[i])) return PETSC_SUCCESS;
        scale=std::max(scale,std::abs(ref[i]));
        diff=std::max(diff,std::abs(ref[i]-test[i]));
    }
    ok=scale>0 && diff<=1.e-11*scale;
    return PETSC_SUCCESS;
}

inline PetscErrorCode numeric(Mat f,Mat a,const MatFactorInfo* info) {
    Context* ctx=nullptr;
    auto obj=reinterpret_cast<PetscObject>(f);
    PetscCall(PetscObjectContainerQuery(obj,key,&ctx));
    if(ctx->original) PetscCall(MatSetOperation(f,MATOP_SOLVE,reinterpret_cast<Operation>(ctx->original)));
    PetscCall(ctx->numeric(f,a,info));
    Operation op=nullptr;
    PetscCall(MatGetOperation(f,MATOP_SOLVE,&op));
    ctx->original=reinterpret_cast<Solve>(op);
    PetscBool sbaij=PETSC_FALSE;
    MatFactorError error;
    PetscInt bs=0;
    PetscCall(MatFactorGetError(f,&error));
    PetscCall(PetscObjectTypeCompare(obj,MATSEQSBAIJ,&sbaij));
    PetscCall(MatGetBlockSize(f,&bs));
    if(!op||!sbaij||bs!=1||error!=MAT_FACTOR_NOERROR) return PETSC_SUCCESS;
    PetscInt n=0;
    const PetscInt *row=nullptr,*col=nullptr;
    PetscBool done=PETSC_FALSE;
    PetscCall(MatGetRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&n,&row,&col,&done));
    if(!done) return PETSC_SUCCESS;
    double* values=nullptr;
    PetscCall(MatSeqSBAIJGetArray(f,&values));
    bool packed=false;
    try { packed=ctx->pack(n,row,col,values); } catch(...) { packed=false; }
    PetscCall(MatSeqSBAIJRestoreArray(f,&values));
    PetscCall(MatRestoreRowIJ(f,0,PETSC_FALSE,PETSC_FALSE,&n,&row,&col,&done));
    bool ok=false;
    if(packed) {
        try { PetscCall(verify(f,*ctx,ok)); } catch(...) { ok=false; }
    }
    if(ok) PetscCall(MatSetOperation(f,MATOP_SOLVE,reinterpret_cast<Operation>(solve)));
    PetscCall(PetscInfo(f,"eon_icc: packed=%d rows=%zu panels=%zu\n",int(ok),ctx->order.size(),ctx->panels.size()));
    return PETSC_SUCCESS;
}

inline PetscErrorCode symbolic(Mat f,Mat a,IS p,const MatFactorInfo* info) {
    Context* ctx=nullptr;
    PetscCall(PetscObjectContainerQuery(reinterpret_cast<PetscObject>(f),key,&ctx));
    PetscCall(ctx->symbolic(f,a,p,info));
    Operation op=nullptr;
    PetscCall(MatGetOperation(f,MATOP_CHOLESKY_FACTOR_NUMERIC,&op));
    if(!op) return PETSC_SUCCESS;
    if(op!=reinterpret_cast<Operation>(numeric)) ctx->numeric=reinterpret_cast<Numeric>(op);
    ctx->order.clear();
    if(p) {
        PetscInt n=0;
        PetscCall(ISGetLocalSize(p,&n));
        if(n>0&&n<=std::numeric_limits<std::uint16_t>::max()) {
            const PetscInt* order=nullptr;
            PetscCall(ISGetIndices(p,&order));
            try { ctx->order.assign(order,order+n); } catch(...) { ctx->order.clear(); }
            PetscCall(ISRestoreIndices(p,&order));
        }
    }
    PetscCall(MatSetOperation(f,MATOP_CHOLESKY_FACTOR_NUMERIC,reinterpret_cast<Operation>(numeric)));
    return PETSC_SUCCESS;
}

inline PetscErrorCode create(Mat a,MatFactorType type,Mat* f) {
    PetscCall(MatGetFactor(a,MATSOLVERPETSC,type,f));
    Operation op=nullptr;
    PetscCall(MatGetOperation(*f,MATOP_ICCFACTOR_SYMBOLIC,&op));
    if(!op) return PETSC_SUCCESS;
    auto ctx=std::unique_ptr<Context>(new(std::nothrow) Context);
    if(!ctx) return PETSC_SUCCESS;
    ctx->symbolic=reinterpret_cast<Symbolic>(op);
    PetscCall(PetscObjectContainerCompose(reinterpret_cast<PetscObject>(*f),key,ctx.get(),[](void** p) {
        delete static_cast<Context*>(*p);
        *p=nullptr;
        return PETSC_SUCCESS;
    }));
    ctx.release();
    PetscCall(MatSetOperation(*f,MATOP_ICCFACTOR_SYMBOLIC,reinterpret_cast<Operation>(symbolic)));
    return PETSC_SUCCESS;
}
inline PetscErrorCode register_solver() {
    return MatSolverTypeRegister("eon_icc",MATSEQAIJ,MAT_FACTOR_ICC,create);
}
#else
inline PetscErrorCode register_solver() { return PETSC_SUCCESS; }
#endif
} // namespace eonsim::pc_detail::packed_icc
