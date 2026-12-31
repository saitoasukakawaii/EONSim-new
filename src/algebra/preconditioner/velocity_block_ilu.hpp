#pragma once
#include "pc_internal.hpp"
#include "../../core/collective_stage.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#if defined(__AVX2__)
#include <immintrin.h>
#endif

namespace eonsim::pc_detail {
// Local ILU(0) in natural nodal order, with one column index for nine
// coefficients. The source AIJ and its off-process couplings stay untouched.
struct VelocityBlockIlu {
    MPI_Comm comm=MPI_COMM_NULL;
    Mat source=nullptr;
    bool ready=false;
    PetscObjectState graph=0;
    PetscInt n=0;
    std::vector<PetscInt> offsets;
    PetscOwner<Mat,MatDestroy> packed,factor;
    PetscOwner<Vec,VecDestroy> b,x;
    MatFactorInfo info{};
    PetscBool fused_ilu=PETSC_FALSE;
    bool fused=false;
    struct Row { PetscInt pivot,lower,upper,inverse; };
    std::vector<Row> plan;
    std::vector<PetscInt> columns;
    std::vector<double> coefficients;
    using Triple=std::array<double,4>;
    std::vector<Triple> work;

    // The three physical lanes follow the same 3-term dot products as
    // natural-order BAIJ(3). Only our private factor copy has a spare last
    // element for contiguous four-lane loads, never the input/output vectors.
    static Triple product(const double* a,const Triple& v) noexcept {
#if defined(__AVX2__)
        const auto r=times_xyz(a,v);
        Triple u;
        _mm256_storeu_pd(u.data(),r);
        return u;
#else
        Triple u;
        for(int r=0;r<4;++r) u[r]=(a[r]*v[0]+a[3+r]*v[1])+a[6+r]*v[2];
        return u;
#endif
    }
#if defined(__AVX2__)
    static __m256d times_xyz(const double* a,const Triple& v) noexcept {
        const auto x=_mm256_mul_pd(_mm256_loadu_pd(a),_mm256_broadcast_sd(&v[0]));
        const auto y=_mm256_mul_pd(_mm256_loadu_pd(a+3),_mm256_broadcast_sd(&v[1]));
        const auto z=_mm256_mul_pd(_mm256_loadu_pd(a+6),_mm256_broadcast_sd(&v[2]));
        return _mm256_add_pd(_mm256_add_pd(x,y),z);
    }
#endif
    void solve_three(const double* input,double* result) noexcept {
        auto subtract=[&](Triple& sum,PetscInt first,PetscInt last,PetscInt block) {
#if defined(__AVX2__)
            // Explicitly vectorize both triangular sweeps. In the backward
            // pass only three lanes are consumed by the inverse diagonal,
            // so auto-vectorization otherwise tends to scalarize this loop.
            auto t=_mm256_loadu_pd(sum.data());
            const auto* a=coefficients.data()+9*block;
            for(auto j=first;j<last;++j,a+=9)
                t=_mm256_sub_pd(t,times_xyz(a,work[columns[j]]));
            _mm256_storeu_pd(sum.data(),t);
#else
            for(auto j=first;j<last;++j,++block) {
                const auto t=product(coefficients.data()+9*block,work[columns[j]]);
                for(int r=0;r<4;++r) sum[r]-=t[r];
            }
#endif
        };
        for(PetscInt i=0;i<n/3;++i) {
            const auto& row=plan[i];
            Triple t{input[3*i],input[3*i+1],input[3*i+2],0.};
            subtract(t,offsets[i],row.pivot,row.lower);
            work[i]=t;
        }
        for(PetscInt i=n/3-1;i>=0;--i) {
            const auto& row=plan[i];
            auto t=work[i];
            subtract(t,row.pivot+1,offsets[i+1],row.upper);
            work[i]=product(coefficients.data()+9*row.inverse,t);
            std::copy_n(work[i].data(),3,result+3*i);
        }
    }

    // Natural ILU(0) preserves the input pattern. PETSc can either split
    // lower and reversed upper rows or keep each complete block row. Accept
    // a traversal only when its FP64 action matches the current MatSolve.
    bool prepare_three() {
        MatInfo stats{};
        PetscBool baij=PETSC_FALSE;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(factor.get()),MATSEQBAIJ,&baij));
        if(!baij) return false;
        EONSIM_PETSC(MatGetInfo(factor.get(),MAT_LOCAL,&stats));
        const auto nz=offsets.back();
        if(stats.nz_used!=9.*nz) return false;
        coefficients.resize(std::size_t(9)*nz+1);
        work.resize(n/3);
        plan.resize(n/3);
        double* data;
        EONSIM_PETSC(MatSeqBAIJGetArray(factor.get(),&data));
        std::copy_n(data,9*nz,coefficients.data());
        EONSIM_PETSC(MatSeqBAIJRestoreArray(factor.get(),&data));
        std::vector<double> probe(n),test(n);
        for(PetscInt i=0;i<n;++i) probe[i]=std::sin(i+1.31);
        EONSIM_PETSC(VecPlaceArray(b.get(),probe.data()));
        const auto error=MatSolve(factor.get(),b.get(),x.get());
        EONSIM_PETSC(VecResetArray(b.get()));
        EONSIM_PETSC(error);
        for(bool split:{true,false}) {
            PetscInt left=0,right=nz;
            for(PetscInt i=0;i<n/3;++i) {
                const auto begin=offsets[i],end=offsets[i+1];
                auto pivot=begin;
                while(pivot<end&&columns[pivot]<i) ++pivot;
                if(pivot==end||columns[pivot]!=i) return false;
                plan[i]={pivot,split?left:begin,split?right-(end-pivot):pivot+1,split?right-1:pivot};
                left+=pivot-begin;
                right-=end-pivot;
            }
            solve_three(probe.data(),test.data());
            const double* reference;
            EONSIM_PETSC(VecGetArrayRead(x.get(),&reference));
            bool valid=true;
            for(PetscInt i=0;i<n;++i) valid=valid&&std::isfinite(test[i])&&test[i]==reference[i];
            EONSIM_PETSC(VecRestoreArrayRead(x.get(),&reference));
            if(valid) return true;
        }
        return false;
    }

    void prepare(Mat local) {
        PetscInt size;
        EONSIM_PETSC(MatGetLocalSize(local,&n,&size));
        if(size!=n||n%3) throw std::runtime_error("velocity ILU requires complete xyz triples on every rank");
        if(!n) return;
        offsets.resize(n/3+1);
        PetscBool done=PETSC_FALSE;
        const PetscInt *ia,*ja;
        EONSIM_PETSC(MatGetRowIJ(local,0,PETSC_FALSE,PETSC_FALSE,&size,&ia,&ja,&done));
        if(!done) throw std::runtime_error("velocity ILU requires CPU AIJ");
        const PetscInt nz=ia[n];
        bool valid=nz%9==0;
        for(PetscInt i=0;i<n&&valid;i+=3) {
            const PetscInt len=ia[i+1]-ia[i];
            valid=len>0&&len%3==0&&ia[i+2]-ia[i+1]==len&&ia[i+3]-ia[i+2]==len;
            bool diagonal=false;
            for(PetscInt j=0;j<len&&valid;j+=3) {
                const PetscInt c=ja[ia[i]+j];
                diagonal|=c==i;
                valid=c%3==0;
                for(int k=0;k<3;++k) for(int d=0;d<3;++d)
                    valid&=ja[ia[i+k]+j+d]==c+d;
            }
            valid&=diagonal;
            offsets[i/3+1]=ia[i+3]/9;
        }
        EONSIM_PETSC(MatRestoreRowIJ(local,0,PETSC_FALSE,PETSC_FALSE,&size,&ia,&ja,&done));
        if(!valid) throw std::runtime_error("velocity ILU needs complete 3x3 blocks including the diagonal");
        columns.resize(nz/9);
        EONSIM_PETSC(MatGetRowIJ(local,0,PETSC_FALSE,PETSC_FALSE,&size,&ia,&ja,&done));
        for(PetscInt i=0;i<n/3;++i) for(auto j=offsets[i];j<offsets[i+1];++j)
            columns[j]=ja[ia[3*i]+3*(j-offsets[i])]/3;
        EONSIM_PETSC(MatRestoreRowIJ(local,0,PETSC_FALSE,PETSC_FALSE,&size,&ia,&ja,&done));
        EONSIM_PETSC(MatCreate(PETSC_COMM_SELF,packed.put()));
        EONSIM_PETSC(MatSetSizes(packed.get(),n,n,n,n));
        EONSIM_PETSC(MatSetType(packed.get(),MATSEQBAIJ));
        EONSIM_PETSC(MatSetBlockSize(packed.get(),3));
        EONSIM_PETSC(MatSeqBAIJSetPreallocationCSR(packed.get(),3,offsets.data(),columns.data(),nullptr));
        if(!fused_ilu) std::vector<PetscInt>().swap(columns);
        EONSIM_PETSC(MatGetFactor(packed.get(),MATSOLVERPETSC,MAT_FACTOR_ILU,factor.put()));
        EONSIM_PETSC(MatSetErrorIfFailure(packed.get(),PETSC_TRUE));
        EONSIM_PETSC(MatFactorInfoInitialize(&info));
        info.levels=0;
        info.fill=1.;
        PetscOwner<IS,ISDestroy> row,col;
        EONSIM_PETSC(MatGetOrdering(packed.get(),MATORDERINGNATURAL,row.put(),col.put()));
        EONSIM_PETSC(MatILUFactorSymbolic(factor.get(),packed.get(),row.get(),col.get(),&info));
        EONSIM_PETSC(VecCreateSeqWithArray(PETSC_COMM_SELF,3,n,nullptr,b.put()));
        EONSIM_PETSC(VecDuplicate(b.get(),x.put()));
    }

    void rebuild() {
        if(!source) return;
        ready=false;
        fused=false;
        Mat local;
        EONSIM_PETSC(MatGetDiagonalBlock(source,&local));
        collective::local_stage(comm,"velocity block ILU(0)",[&] {
            PetscObjectState state;
            EONSIM_PETSC(MatGetNonzeroState(local,&state));
            if(offsets.empty()) { prepare(local); graph=state; }
            if(graph!=state) throw std::runtime_error("velocity block graph changed");
            if(!n) return;
            const PetscScalar* a;
            PetscScalar* blocks;
            EONSIM_PETSC(MatSeqBAIJGetArray(packed.get(),&blocks));
            EONSIM_PETSC(MatSeqAIJGetArrayRead(local,&a));
            for(PetscInt i=0;i<n/3;++i) {
                const auto width=3*(offsets[i+1]-offsets[i]);
                const auto* row=a+9*offsets[i];
                for(auto j=offsets[i];j<offsets[i+1];++j,row+=3)
                    for(int c=0;c<3;++c) for(int r=0;r<3;++r)
                        blocks[9*j+3*c+r]=row[r*width+c];
            }
            EONSIM_PETSC(MatSeqAIJRestoreArrayRead(local,&a));
            EONSIM_PETSC(MatSeqBAIJRestoreArray(packed.get(),&blocks));
            EONSIM_PETSC(MatLUFactorNumeric(factor.get(),packed.get(),&info));
            MatFactorError error;
            EONSIM_PETSC(MatFactorGetError(factor.get(),&error));
            if(error!=MAT_FACTOR_NOERROR) throw std::runtime_error("velocity ILU factorization failed");
            if(fused_ilu) fused=prepare_three();
        });
        if(fused_ilu) {
            int votes[]={int(fused),int(n>0)};
            collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,votes,2,MPI_INT,MPI_SUM,comm));
            EONSIM_PETSC(PetscPrintf(comm,"velocity_fused_ilu active=%d owners=%d native=%d\n",
                votes[0],votes[1],votes[1]-votes[0]));
        }
        ready=true;
    }

    static PetscErrorCode apply(PC pc,Vec rhs,Vec solution) {
        PetscFunctionBeginUser;
        VelocityBlockIlu* ctx=nullptr;
        PetscCall(PCShellGetContext(pc,&ctx));
        PetscCheck(ctx->ready,PETSC_COMM_SELF,PETSC_ERR_ARG_WRONGSTATE,"Velocity block factor not built");
        if(ctx->fused) {
            const double* input;
            double* output;
            PetscCall(VecGetArrayRead(rhs,&input));
            const auto error=VecGetArrayWrite(solution,&output);
            if(!error) ctx->solve_three(input,output);
            PetscCall(VecRestoreArrayRead(rhs,&input));
            PetscCall(error);
            PetscCall(VecRestoreArrayWrite(solution,&output));
        } else if(ctx->n) {
            Vec b=ctx->b.get(),x=ctx->x.get();
            PetscCall(VecGetLocalVectorRead(rhs,b));
            PetscCall(VecGetLocalVector(solution,x));
            const auto error=MatSolve(ctx->factor.get(),b,x);
            PetscCall(VecRestoreLocalVector(solution,x));
            PetscCall(VecRestoreLocalVectorRead(rhs,b));
            PetscCall(error);
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }

    bool configure(MPI_Comm communicator,KSP solver,Mat a,bool report) {
        comm=communicator;
        PetscBool enabled=PETSC_FALSE;
        const auto err=PetscOptionsGetBool(nullptr,nullptr,"-eon_velocity_block_ilu",&enabled,nullptr);
        const auto next=PetscOptionsGetBool(nullptr,nullptr,"-eon_velocity_fused_ilu",&fused_ilu,nullptr);
        const int mode=int(enabled)+2*int(fused_ilu);
        int vote[2]={err||next||(!enabled&&fused_ilu)?-1:mode,-mode};
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,vote,2,MPI_INT,MPI_MIN,comm));
        if(vote[0]<0||vote[0]!=-vote[1]) throw std::runtime_error(
            "inconsistent options: -eon_velocity_fused_ilu requires -eon_velocity_block_ilu");
        if(!enabled) return false;
        source=a;
        PC pc;
        EONSIM_PETSC(KSPSetType(solver,KSPPREONLY));
        EONSIM_PETSC(KSPGetPC(solver,&pc));
        EONSIM_PETSC(PCSetType(pc,PCSHELL));
        EONSIM_PETSC(PCShellSetName(pc,"Rank-local velocity BAIJ(3) ILU(0)"));
        EONSIM_PETSC(PCShellSetContext(pc,this));
        EONSIM_PETSC(PCShellSetApply(pc,apply));
        if(report) EONSIM_PETSC(PetscPrintf(comm,"velocity_block_ilu block_size=3 levels=0 ordering=natural\n"));
        return true;
    }
};
} // namespace eonsim::pc_detail
