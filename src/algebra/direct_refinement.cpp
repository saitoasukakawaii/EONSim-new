#include "direct_refinement.hpp"
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace eonsim::nonlinear_detail {
namespace {
struct OriginalRows {
    MPI_Comm comm;
    PetscOwner<Mat,MatDestroy> merged;
    Mat local=nullptr;
    PetscOwner<Vec,VecDestroy> imported;
    PetscOwner<VecScatter,VecScatterDestroy> import;
    OriginalRows(Mat a,Vec x):comm(PetscObjectComm(reinterpret_cast<PetscObject>(a))) {
        PetscOwner<IS,ISDestroy> columns;
        PetscBool distributed;
        EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(a),MATMPIAIJ,&distributed));
        local=a;
        PetscInt n=0;
        if(distributed) {
            EONSIM_PETSC(MatMPIAIJGetLocalMatMerge(a,MAT_INITIAL_MATRIX,columns.put(),merged.put()));
            local=merged.get();
            EONSIM_PETSC(ISGetLocalSize(columns.get(),&n));
        } else {
            PetscBool sequential;
            EONSIM_PETSC(PetscObjectTypeCompare(reinterpret_cast<PetscObject>(a),MATSEQAIJ,&sequential));
            if(!sequential) throw std::runtime_error("Original-row diagnostics require CPU AIJ");
            EONSIM_PETSC(MatGetSize(a,nullptr,&n));
            EONSIM_PETSC(ISCreateStride(PETSC_COMM_SELF,n,0,1,columns.put()));
        }
        EONSIM_PETSC(VecCreateSeq(PETSC_COMM_SELF,n,imported.put()));
        EONSIM_PETSC(VecScatterCreate(x,columns.get(),imported.get(),nullptr,import.put()));
    }
    double measure(Vec b,Vec x,Vec residual,double* backward) {
        EONSIM_PETSC(VecScatterBegin(import.get(),x,imported.get(),INSERT_VALUES,SCATTER_FORWARD));
        EONSIM_PETSC(VecScatterEnd(import.get(),x,imported.get(),INSERT_VALUES,SCATTER_FORWARD));
        const PetscScalar *values,*rhs;
        PetscScalar* out=nullptr;
        EONSIM_PETSC(VecGetArrayRead(imported.get(),&values));
        EONSIM_PETSC(VecGetArrayRead(b,&rhs));
        if(residual) EONSIM_PETSC(VecGetArray(residual,&out));
        PetscInt rows;
        EONSIM_PETSC(VecGetLocalSize(b,&rows));
        long double local_squared=0,local_backward=0;
        for(PetscInt row=0;row<rows;++row) {
            PetscInt count;
            const PetscInt* ids;
            const PetscScalar* entries;
            EONSIM_PETSC(MatGetRow(local,row,&count,&ids,&entries));
            long double value=rhs[row];
            long double scale=std::abs(value);
            for(PetscInt j=0;j<count;++j) {
                const long double term=static_cast<long double>(entries[j])*values[ids[j]];
                value-=term;
                if(backward) scale+=std::abs(term);
            }
            if(backward) {
                const long double ratio=scale==0&&value==0?0:std::abs(value)/scale;
                local_backward=std::isfinite(ratio)?std::max(local_backward,ratio):
                    std::numeric_limits<long double>::infinity();
            }
            EONSIM_PETSC(MatRestoreRow(local,row,&count,&ids,&entries));
            if(out) out[row]=static_cast<PetscScalar>(value);
            local_squared+=value*value;
        }
        if(residual) EONSIM_PETSC(VecRestoreArray(residual,&out));
        EONSIM_PETSC(VecRestoreArrayRead(b,&rhs));
        EONSIM_PETSC(VecRestoreArrayRead(imported.get(),&values));
        long double global_squared=0;
        if(MPI_Allreduce(&local_squared,&global_squared,1,MPI_LONG_DOUBLE,MPI_SUM,comm)!=MPI_SUCCESS)
            throw std::runtime_error("Original-row global residual reduction failed");
        if(backward) {
            long double maximum=0;
            if(MPI_Allreduce(&local_backward,&maximum,1,MPI_LONG_DOUBLE,MPI_MAX,comm)!=MPI_SUCCESS)
                throw std::runtime_error("Componentwise backward error reduction failed");
            *backward=static_cast<double>(maximum);
        }
        return static_cast<double>(std::sqrt(global_squared));
    }
};

} // namespace

double measure_original_rows(Mat a,Vec b,Vec x,double* backward) {
    return OriginalRows(a,x).measure(b,x,nullptr,backward);
}
// Reuse this correction's LU factor only. The snapshot contains each owned row
// once and imports precisely its column vector entries, including off-rank ones.
void refine_direct_correction(KSP ksp,Vec b,Vec x,PetscInt budget,PetscReal rtol,PetscReal atol) {
    Mat a,p;
    PC pc;
    EONSIM_PETSC(KSPGetOperators(ksp,&a,&p));
    EONSIM_PETSC(KSPGetPC(ksp,&pc));
    if(a!=p) throw std::runtime_error("LU refinement requires the original assembled operator as P");
    const auto comm=PetscObjectComm(reinterpret_cast<PetscObject>(ksp));
    OriginalRows rows(a,x);
    PetscOwner<Vec,VecDestroy> residual,delta,previous,product;
    EONSIM_PETSC(VecDuplicate(b,residual.put()));
    EONSIM_PETSC(VecDuplicate(b,product.put()));
    EONSIM_PETSC(VecDuplicate(x,delta.put()));
    EONSIM_PETSC(VecDuplicate(x,previous.put()));
    PetscReal bnorm;
    EONSIM_PETSC(VecNorm(b,NORM_2,&bnorm));
    const double limit=std::max(atol,rtol*bnorm);
    double best=std::numeric_limits<double>::infinity();
    PetscReal correction_norm=0;
    const auto start=std::chrono::steady_clock::now();
    for(PetscInt i=0;i<=budget;++i) {
        const double wide=rows.measure(b,x,residual.get(),nullptr);
        EONSIM_PETSC(MatMult(a,x,product.get()));
        EONSIM_PETSC(VecAXPY(product.get(),-1,b));
        PetscReal native;
        EONSIM_PETSC(VecNorm(product.get(),NORM_2,&native));
        PetscBool unchanged=PETSC_FALSE;
        if(i) EONSIM_PETSC(VecEqual(x,previous.get(),&unchanged));
        EONSIM_PETSC(PetscPrintf(comm,"lu_refinement step=%" PetscInt_FMT " bits=%d wide=%.17g original=%.17g limit=%.17g delta=%.17g unchanged=%d elapsed=%.9g\n",
            i,std::numeric_limits<long double>::digits,wide,double(native),limit,double(correction_norm),int(unchanged),
            std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()));
        if(!std::isfinite(wide)||!std::isfinite(native)||!std::isfinite(limit))
            throw std::runtime_error("Nonfinite original LU refinement residual");
        if(wide<=limit&&native<=limit) return;
        if(i==budget||unchanged||wide>=best)
            throw std::runtime_error("LU refinement failed the original equation on the returned FP64 vector");
        best=wide;
        const auto apply_error=PCApply(pc,residual.get(),delta.get());
        PCFailedReason failure=PC_NOERROR;
        const auto reason_error=PCGetFailedReason(pc,&failure);
        const int local_failure=apply_error||reason_error||failure!=PC_NOERROR;
        int any_failure=0;
        if(MPI_Allreduce(&local_failure,&any_failure,1,MPI_INT,MPI_MAX,comm)!=MPI_SUCCESS)
            throw std::runtime_error("LU refinement factor status reduction failed");
        if(any_failure) throw std::runtime_error("LU refinement factor application failed");
        EONSIM_PETSC(VecNorm(delta.get(),NORM_2,&correction_norm));
        if(!std::isfinite(correction_norm)) throw std::runtime_error("Nonfinite LU refinement correction");
        EONSIM_PETSC(VecCopy(x,previous.get()));
        EONSIM_PETSC(VecAXPY(x,1,delta.get()));
    }
}
} // namespace eonsim::nonlinear_detail
