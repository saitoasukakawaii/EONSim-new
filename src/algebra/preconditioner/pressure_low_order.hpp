#pragma once
#include "pc_internal.hpp"
#include <cmath>

namespace eonsim::pc_detail {
// Auxiliary pressure operator for the native M5 sweep. Keep the VMS pressure
// stencil, plus the exact trace contribution (added by NodalSchur::compose).
// A diagonal correction preserves (D-C H B) 1 even at open boundaries.
// The physical operator and the H B back substitution remain unchanged.
struct LowOrderPressure {
    PetscReal scale=0.;
    PetscOwner<Vec,VecDestroy> one,load,velocity,diagonal,row_sum;

    void read(MPI_Comm comm) {
        const bool ok=!PetscOptionsGetReal(nullptr,nullptr,"-eon_pressure_low_order",&scale,nullptr);
        const PetscReal value=ok&&std::isfinite(scale)&&scale>=0.?scale:-1.;
        PetscReal lo,hi;
        EONSIM_PETSC(MPI_Allreduce(&value,&lo,1,MPIU_REAL,MPI_MIN,comm));
        EONSIM_PETSC(MPI_Allreduce(&value,&hi,1,MPIU_REAL,MPI_MAX,comm));
        if(lo<0.||lo!=hi)
            throw std::runtime_error("M5 pressure low-order scale must be finite, nonnegative and collective");
    }

    void update(Mat d,Mat c,Mat h,Mat b,PetscOwner<Mat,MatDestroy>& p,bool first) {
        if(first) {
            EONSIM_PETSC(MatCreateVecs(d,one.put(),diagonal.put()));
            EONSIM_PETSC(VecDuplicate(diagonal.get(),row_sum.put()));
            EONSIM_PETSC(MatCreateVecs(h,load.put(),velocity.put()));
            EONSIM_PETSC(VecSet(one.get(),1.));
            EONSIM_PETSC(MatDuplicate(d,MAT_COPY_VALUES,p.put()));
            EONSIM_PETSC(MatScale(p.get(),scale));
        } else {
            EONSIM_PETSC(MatZeroEntries(p.get()));
            EONSIM_PETSC(MatAXPY(p.get(),scale,d,SUBSET_NONZERO_PATTERN));
        }
        EONSIM_PETSC(MatMult(b,one.get(),load.get()));
        EONSIM_PETSC(MatMult(h,load.get(),velocity.get()));
        EONSIM_PETSC(MatMult(c,velocity.get(),diagonal.get()));
        EONSIM_PETSC(MatMult(d,one.get(),row_sum.get()));
        EONSIM_PETSC(VecAXPBY(diagonal.get(),1.-scale,-1.,row_sum.get()));
        EONSIM_PETSC(MatDiagonalSet(p.get(),diagonal.get(),ADD_VALUES));
    }
};
} // namespace eonsim::pc_detail
