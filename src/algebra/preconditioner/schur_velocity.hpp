#pragma once
#include "pc_internal.hpp"
#include <algorithm>
#include <cmath>

namespace eonsim::pc_detail {
// Optional changes to the velocity response in the pressure preconditioner.
// Never use the structural/interface inverse or modify the physical tangent.
struct SchurVelocity {
    PetscReal lump=0.,defect=0.,omega=0.;
    PetscInt order=1;
    PetscBool adaptive=PETSC_FALSE;
    std::vector<double> off_node;
    PetscOwner<Mat,MatDestroy> seed;
    PetscOwner<Vec,VecDestroy> mask,sum;
    PetscOwner<Mat,MatDestroy> a,ahb,restricted,hahb;
    std::vector<PetscScalar> scratch;

    void read(MPI_Comm comm) {
        bool valid=!PetscOptionsGetReal(nullptr,nullptr,"-eon_schur_velocity_lump",&lump,nullptr);
        valid&=!PetscOptionsGetReal(nullptr,nullptr,"-eon_schur_velocity_defect",&defect,nullptr);
        valid&=!PetscOptionsGetInt(nullptr,nullptr,"-eon_schur_velocity_order",&order,nullptr);
        valid&=!PetscOptionsGetBool(nullptr,nullptr,"-eon_schur_velocity_adaptive",&adaptive,nullptr);
        valid&=lump>=0.&&lump<=1.&&defect>=0.&&defect<=1.&&(order==1||(order==2&&defect>0.))
               &&(!adaptive||(lump>0.&&defect>0.));
        const double flags[]={valid?lump:-1.,defect,double(order),double(adaptive)};
        double lo[4],hi[4];
        EONSIM_PETSC(MPI_Allreduce(flags,lo,4,MPI_DOUBLE,MPI_MIN,comm));
        EONSIM_PETSC(MPI_Allreduce(flags,hi,4,MPI_DOUBLE,MPI_MAX,comm));
        if(lo[0]<0.||!std::equal(lo,lo+4,hi))
            throw std::runtime_error("Schur velocity requires consistent weights in [0,1], order 1 or 2 "
                                     "(2 requires defect), and positive weights for adaptive mode");
        omega=defect;
    }
    // Coverage is global. Never choose a different number of collective
    // products on two owners. The local, clipped row ratio still varies per node.
    double blend(PetscInt positive,PetscInt count) {
        const double f=count?double(positive)/count:0.;
        const double t=f*f/(f*f+(1.-f)*(1.-f));
        omega=defect*(1.-t);
        return lump*t;
    }
    // Compute sums over velocity columns only, including remote neighbours.
    // A masked SpMV avoids extracting a separate velocity matrix for lumping.
    void row_sums(Mat root,IS velocity,bool native) {
        if(!mask.get()) {
            EONSIM_PETSC(MatCreateVecs(root,mask.put(),sum.put()));
            EONSIM_PETSC(VecSet(mask.get(),native?1.:0.));
            if(!native) EONSIM_PETSC(VecISSet(mask.get(),velocity,1.));
        }
        EONSIM_PETSC(MatMult(root,mask.get(),sum.get()));
    }
    // Keep A at the same generation as H even if a split controller later
    // updates the gradient, divergence or pressure without refreshing H.
    void snapshot(Mat root,IS velocity,bool native) {
        if(native) {
            if(!a.get()) EONSIM_PETSC(MatDuplicate(root,MAT_COPY_VALUES,a.put()));
            else EONSIM_PETSC(MatCopy(root,a.get(),SAME_NONZERO_PATTERN));
        } else EONSIM_PETSC(MatCreateSubMatrix(root,velocity,velocity,
            a.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX,a.put()));
    }
    // HB <- (1+w)HB - w H Pi(A HB). Full nodal blocks in H mean every
    // component at one node has the same HB stencil. Restrict before the
    // second product so neither the backsolve nor pressure AMG gains fill.
    void correct(Mat h,Mat hb) {
        if(!omega) return;
        if(order==2) {
            if(!seed.get()) EONSIM_PETSC(MatDuplicate(hb,MAT_COPY_VALUES,seed.put()));
            else EONSIM_PETSC(MatCopy(hb,seed.get(),SAME_NONZERO_PATTERN));
        }
        for(PetscInt k=0;k<order;++k) sweep(h,hb,k);
    }
    void sweep(Mat h,Mat hb,PetscInt k) {
        const auto reuse=ahb.get()?MAT_REUSE_MATRIX:MAT_INITIAL_MATRIX;
        EONSIM_PETSC(MatMatMult(a.get(),hb,reuse,PETSC_DEFAULT,ahb.put()));
        if(!restricted.get())
            EONSIM_PETSC(MatDuplicate(hb,MAT_DO_NOT_COPY_VALUES,restricted.put()));
        PetscInt begin,end;
        EONSIM_PETSC(MatGetOwnershipRange(hb,&begin,&end));
        for(PetscInt i=begin;i<end;++i) {
            PetscInt n;
            const PetscInt* columns=nullptr;
            EONSIM_PETSC(MatGetRow(hb,i,&n,&columns,nullptr));
            if(n) {
                scratch.assign(n,0.);
                EONSIM_PETSC(MatGetValues(ahb.get(),1,&i,n,columns,scratch.data()));
                EONSIM_PETSC(MatSetValues(restricted.get(),1,&i,n,columns,scratch.data(),INSERT_VALUES));
            }
            EONSIM_PETSC(MatRestoreRow(hb,i,&n,&columns,nullptr));
        }
        EONSIM_PETSC(MatAssemblyBegin(restricted.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatAssemblyEnd(restricted.get(),MAT_FINAL_ASSEMBLY));
        EONSIM_PETSC(MatMatMult(h,restricted.get(),reuse,PETSC_DEFAULT,hahb.put()));
        // Q_{k+1} = Q_k + omega (Q_0 - H Pi(A Q_k)).
        // Reusing Q_k instead of the original Q_0 here would change the polynomial.
        if(!k) EONSIM_PETSC(MatScale(hb,1.+omega));
        else EONSIM_PETSC(MatAXPY(hb,omega,seed.get(),SAME_NONZERO_PATTERN));
        EONSIM_PETSC(MatAXPY(hb,-omega,hahb.get(),SAME_NONZERO_PATTERN));
    }
};
} // namespace eonsim::pc_detail
