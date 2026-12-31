#pragma once
#include "pc_internal.hpp"
#include <cmath>

namespace eonsim::pc_detail {
struct WallOptions {
    PetscInt steps=0;
    PetscReal omega=.4,weight=1.;
    bool enabled() const { return steps&&weight>0.; }
    bool read() {
        bool ok=!PetscOptionsGetInt(nullptr,nullptr,"-eon_schur_wall_steps",&steps,nullptr);
        ok&=!PetscOptionsGetReal(nullptr,nullptr,"-eon_schur_wall_omega",&omega,nullptr);
        ok&=!PetscOptionsGetReal(nullptr,nullptr,"-eon_schur_wall_weight",&weight,nullptr);
        return ok&&(steps==0||steps==1||steps==2||steps==4)&&
            omega>0.&&omega<=1.&&weight>=0.&&weight<=1.;
    }
};

// Shared by the production polynomial and independent, vector-only probes.
struct WallInverse {
    PetscOwner<Mat,MatDestroy> diagonal;
    std::vector<PetscScalar> values;
    Mat update(Mat k,const std::vector<std::vector<PetscInt>>& groups);
};

// One residual correction is T <- T + omega D (I-K T), starting at D,
// the unscaled inverse of the nodal diagonal blocks of the full solid.
// T_j = D p_j(A), A = I-omega K D, p_0=I, p_{j+1}=omega I+A p_j.
// Only assemble P = R [(1-weight) I + weight p_j(A)] R^T. The left
// factor G D_Gamma uses the original PackSolo fit, including directional
// gains. G is never fed back into K or exponentiated by repeated steps.
struct SchurWall {
    using Matrix=PetscOwner<Mat,MatDestroy>;
    using Index=PetscOwner<IS,ISDestroy>;
    Matrix nodal,k,a,left,right,left2,right2,agg,projected;
    WallInverse inverse;
    Index trace,all;
    PetscInt solid_begin=0,trace_begin=0;

    static void product(Mat x,Mat y,Matrix& z) {
        const auto reuse=z.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        EONSIM_PETSC(MatMatMult(x,y,reuse,PETSC_DEFAULT,z.put()));
    }
    static void extract(Mat x,IS rows,IS cols,Matrix& z) {
        const auto reuse=z.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        EONSIM_PETSC(MatCreateSubMatrix(x,rows,cols,reuse,z.put()));
    }
    void layout(Mat solid,const std::vector<PetscInt>& offsets) {
        PetscInt end=0,local=0;
        EONSIM_PETSC(MatGetOwnershipRange(solid,&solid_begin,&end));
        EONSIM_PETSC(MatGetOwnershipRange(nodal.get(),&trace_begin,&local));
        MPI_Comm comm=PetscObjectComm((PetscObject)solid);
        common_check(comm,local-trace_begin==static_cast<PetscInt>(offsets.size()),
                     "wall and trace row ownership differ");
        std::vector<PetscInt> rows(offsets);
        for(auto& i:rows) i+=solid_begin;
        EONSIM_PETSC(ISCreateGeneral(comm,rows.size(),rows.data(),PETSC_COPY_VALUES,trace.put()));
        EONSIM_PETSC(ISCreateStride(comm,end-solid_begin,solid_begin,1,all.put()));
    }
    // Rectangular update X += omega R^T. Each nonzero is local and already
    // represented by the structural diagonal, even for constrained nodes.
    void add_injection(Mat x,const std::vector<PetscInt>& offsets,PetscReal omega) const {
        for(std::size_t i=0;i<offsets.size();++i)
            EONSIM_PETSC(MatSetValue(x,solid_begin+offsets[i],trace_begin+static_cast<PetscInt>(i),
                                     omega,ADD_VALUES));
        EONSIM_PETSC(MatAssemblyBegin(x,MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(x,MAT_FINAL_ASSEMBLY));
    }
    Mat iterate(const WallOptions& opt,Mat root,IS gamma,IS solid,bool split,
                const std::vector<PetscInt>& offsets,const std::vector<std::vector<PetscInt>>& groups) {
        const auto omega=opt.omega;
        if(opt.steps==1) {
            // Interior paths cannot return to the trace in a single step.
            extract(root,gamma,gamma,k);
            product(k.get(),nodal.get(),projected);
            EONSIM_PETSC(MatScale(projected.get(),-opt.weight*omega));
            EONSIM_PETSC(MatShift(projected.get(),1.+opt.weight*omega));
            return projected.get();
        }
        if(!split) extract(root,solid,solid,k);
        const Mat ks=split?root:k.get();
        if(!trace.get()) layout(ks,offsets);
        product(ks,inverse.update(ks,groups),a);
        EONSIM_PETSC(MatScale(a.get(),-omega));
        EONSIM_PETSC(MatShift(a.get(),1.));
        // Restrict before taking powers. Both sides only expand two hops
        // from the interface; no K^2 or higher full-solid power is formed.
        extract(a.get(),trace.get(),all.get(),left);
        extract(a.get(),all.get(),trace.get(),right);
        add_injection(right.get(),offsets,omega);
        if(opt.steps==2) {
            product(left.get(),right.get(),projected);
        } else {
            product(left.get(),a.get(),left2);
            product(a.get(),right.get(),right2);
            add_injection(right2.get(),offsets,omega);
            product(left2.get(),right2.get(),projected);
            extract(a.get(),trace.get(),trace.get(),agg);
            EONSIM_PETSC(MatAXPY(projected.get(),omega,agg.get(),SUBSET_NONZERO_PATTERN));
        }
        EONSIM_PETSC(MatScale(projected.get(),opt.weight));
        EONSIM_PETSC(MatShift(projected.get(),1.-opt.weight+opt.weight*omega));
        return projected.get();
    }
};
} // namespace eonsim::pc_detail
