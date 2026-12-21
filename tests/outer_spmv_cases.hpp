#pragma once
#include "../src/algebra/linear/outer_spmv.hpp"
#include <cmath>

inline void verify_outer_spmv(MPI_Comm comm) {
    using namespace eonsim;
    int rank=0,size=1;
    collective::check(comm,MPI_Comm_rank(comm,&rank));
    collective::check(comm,MPI_Comm_size(comm,&size));
    // Include an empty rank, a sender without ghosts and a receiver. Cover
    // both contiguous component lanes and irregular scalar/empty rows.
    const PetscInt active=size>2?size-1:size;
    constexpr PetscInt stride=19;
    const PetscInt n=rank<active?stride:0,N=stride*active;
    nonlinear_detail::OuterSpMV product;
    PetscOwner<Vec,VecDestroy> x,y,ref;
    EONSIM_PETSC(VecCreate(comm,x.put()));
    EONSIM_PETSC(VecSetSizes(x.get(),n,N));
    EONSIM_PETSC(VecSetType(x.get(),size>1?VECMPI:VECSEQ));
    EONSIM_PETSC(VecDuplicate(x.get(),y.put()));
    EONSIM_PETSC(VecDuplicate(x.get(),ref.put()));
    const auto compare=[&](Mat a) {
        if(!product.prepare(a,x.get())) throw std::runtime_error("Packed SpMV rejected AIJ");
        for(int k=0;k<3;++k) {
            double* data=nullptr;
            EONSIM_PETSC(VecGetArrayWrite(x.get(),&data));
            for(PetscInt j=0;j<n;++j) data[j]=std::sin((rank*stride+j+1)*.71*(k+1));
            EONSIM_PETSC(VecRestoreArrayWrite(x.get(),&data));
            EONSIM_PETSC(VecSet(y.get(),123.));
            product.apply(a,x.get(),y.get());
            EONSIM_PETSC(MatMult(a,x.get(),ref.get()));
            EONSIM_PETSC(VecAXPY(y.get(),-1.,ref.get()));
            double norm=0;
            EONSIM_PETSC(VecNorm(y.get(),NORM_INFINITY,&norm));
            if(!(norm<1.e-13)) throw std::runtime_error("Packed SpMV differs from AIJ");
        }
    };
    for(PetscInt pass=0;pass<2;++pass) {
        PetscOwner<Mat,MatDestroy> matrix;
        EONSIM_PETSC(MatCreateAIJ(comm,n,n,N,N,n,nullptr,N-n,nullptr,matrix.put()));
        Mat a=matrix.get();
        EONSIM_PETSC(MatSetOption(a,MAT_NEW_NONZERO_ALLOCATION_ERR,PETSC_FALSE));
        for(PetscInt refresh=0;refresh<3;++refresh) {
            if(refresh) EONSIM_PETSC(MatZeroEntries(a));
            for(PetscInt i=0;i<n-1;++i) {
                const PetscInt shift=i<7?0:i<10?i-7:i<14?i-10:0;
                const PetscInt count=i<4?7:i<7?4:i<10?3:i<14?2:1+i%3;
                for(PetscInt j=0;j<count;++j) {
                    const auto col=(i<7?2*j:5*j)+shift;
                    const auto value=(i+2*j-5)*.032*(refresh?2.1:1.);
                    EONSIM_PETSC(MatSetValue(a,rank*stride+i,rank*stride+col,value,INSERT_VALUES));
                    if(rank==0&&active>1)
                        EONSIM_PETSC(MatSetValue(a,i,stride+pass+col,-value,INSERT_VALUES));
                }
            }
            if(refresh==2&&rank==0)
                EONSIM_PETSC(MatSetValue(a,1,N-1,1.,INSERT_VALUES));
            EONSIM_PETSC(MatAssemblyBegin(a,MAT_FINAL_ASSEMBLY));
            EONSIM_PETSC(MatAssemblyEnd(a,MAT_FINAL_ASSEMBLY));
            compare(a);
        }
    }
    PetscOwner<Mat,MatDestroy> unsupported;
    EONSIM_PETSC(MatCreateShell(comm,n,n,N,N,nullptr,unsupported.put()));
    if(product.prepare(unsupported.get(),x.get()))
        throw std::runtime_error("Packed SpMV accepted a matrix shell");
}
