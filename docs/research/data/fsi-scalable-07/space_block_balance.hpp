#pragma once
#include <petscblaslapack.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

// Offline, real FP64. The rows of the transposed, column-equilibrated MAP are
// owned by the original coarse unknowns, independent of the fine support.
struct SpaceBlockBalance {
    struct Block {
        PetscInt start,width;
        std::vector<PetscScalar> transform; // D_col V diag(1 / clipped sigma), column-major.
    };
    std::vector<Block> blocks;
    PetscInt total=0,weak=0,clipped=0,max_support=0,max_width=0;
    PetscReal min_ratio=1.,max_ratio=0.;

    PetscErrorCode build_local(Mat transposed,Vec diagonal,const std::vector<long long>& entity) {
        PetscFunctionBeginUser;
        PetscInt begin,end,vbegin,vend;
        PetscCall(MatGetOwnershipRange(transposed,&begin,&end));
        PetscCall(VecGetOwnershipRange(diagonal,&vbegin,&vend));
        PetscCheck(begin==vbegin && end==vend && end-begin==static_cast<PetscInt>(entity.size()),
                   PETSC_COMM_SELF,PETSC_ERR_ARG_SIZ,"Transpose coarse layout differs");
        const PetscScalar* d=nullptr;
        PetscCall(VecGetArrayRead(diagonal,&d));
        std::vector<PetscScalar> scales;
        if(end>begin) scales.assign(d,d+end-begin);
        PetscCall(VecRestoreArrayRead(diagonal,&d));
        for(PetscInt base=0;base<end-begin;) {
            PetscInt k=1;
            while(base+k<end-begin && entity[base+k]==entity[base] && k<32) ++k;
            std::vector<PetscInt> support;
            for(PetscInt j=0;j<k;++j) {
                PetscInt n; const PetscInt* idx=nullptr;
                PetscCall(MatGetRow(transposed,begin+base+j,&n,&idx,nullptr));
                if(n) support.insert(support.end(),idx,idx+n);
                PetscCall(MatRestoreRow(transposed,begin+base+j,&n,&idx,nullptr));
            }
            std::sort(support.begin(),support.end());
            support.erase(std::unique(support.begin(),support.end()),support.end());
            const PetscInt m=std::max(k,static_cast<PetscInt>(support.size()));
            PetscCheck(double(m)*k<=4.*1024*1024,PETSC_COMM_SELF,PETSC_ERR_MEM,
                       "Local aggregate SVD panel exceeds 32 MiB");
            std::vector<PetscScalar> panel(static_cast<std::size_t>(m)*k,0.);
            for(PetscInt j=0;j<k;++j) {
                PetscInt n; const PetscInt* idx=nullptr; const PetscScalar* val=nullptr;
                PetscCall(MatGetRow(transposed,begin+base+j,&n,&idx,&val));
                for(PetscInt i=0;i<n;++i) {
                    auto it=std::lower_bound(support.begin(),support.end(),idx[i]);
                    panel[static_cast<std::size_t>(j)*m+(it-support.begin())]=val[i];
                }
                PetscCall(MatRestoreRow(transposed,begin+base+j,&n,&idx,&val));
            }
            std::vector<PetscScalar> vt(k*k),singular(k),work(m+8*k);
            PetscBLASInt bm,bk,lwork,one=1,info=0; PetscScalar unused=0.;
            PetscCall(PetscBLASIntCast(m,&bm)); PetscCall(PetscBLASIntCast(k,&bk));
            PetscCall(PetscBLASIntCast(static_cast<PetscInt>(work.size()),&lwork));
            LAPACKgesvd_("N","A",&bm,&bk,panel.data(),&bm,singular.data(),&unused,&one,
                         vt.data(),&bk,work.data(),&lwork,&info);
            PetscCheck(!info && std::all_of(singular.begin(),singular.end(),[](double x){
                return std::isfinite(x)&&x>=0.;}),PETSC_COMM_SELF,PETSC_ERR_FP,"Local aggregate SVD failed");
            // Keep all coordinates, including null directions. Limiting inverse
            // amplification changes the metric of the iteration, not range(MAP).
            const double largest=singular.front(),floor=largest*std::sqrt(std::numeric_limits<double>::epsilon());
            const double ratio=largest>0.?singular.back()/largest:0.;
            Block block{base,k,std::vector<PetscScalar>(k*k)};
            for(PetscInt j=0;j<k;++j) {
                const double inv=largest>0.?1./std::max(singular[j],floor):1.;
                if(largest>0. && singular[j]<floor) ++clipped;
                for(PetscInt i=0;i<k;++i)
                    block.transform[i+k*j]=scales[base+i]*vt[j+k*i]*inv;
            }
            PetscCheck(std::all_of(block.transform.begin(),block.transform.end(),[](double x){return std::isfinite(x);}),
                       PETSC_COMM_SELF,PETSC_ERR_FP,"Nonfinite aggregate transform");
            ++total; weak+=ratio<1e-3;
            min_ratio=std::min(min_ratio,ratio); max_ratio=std::max(max_ratio,ratio);
            max_support=std::max(max_support,static_cast<PetscInt>(support.size())); max_width=std::max(max_width,k);
            blocks.push_back(std::move(block)); base+=k;
        }
        PetscFunctionReturn(PETSC_SUCCESS);
    }
    PetscErrorCode apply(Vec input,Vec output,bool transpose) const {
        PetscFunctionBeginUser;
        const PetscScalar* in=nullptr; PetscScalar* out=nullptr;
        PetscCall(VecGetArrayRead(input,&in)); PetscCall(VecGetArray(output,&out));
        for(const auto& b:blocks) {
            const auto k=b.width;
            const auto* x=in+b.start;
            auto* y=out+b.start;
            std::fill(y,y+k,0.);
            for(PetscInt j=0;j<k;++j) for(PetscInt i=0;i<k;++i) {
                const auto h=b.transform[i+k*j];
                if(transpose) y[j]+=h*x[i];
                else y[i]+=h*x[j];
            }
        }
        PetscCall(VecRestoreArrayRead(input,&in)); PetscCall(VecRestoreArray(output,&out));
        PetscFunctionReturn(PETSC_SUCCESS);
    }
};
