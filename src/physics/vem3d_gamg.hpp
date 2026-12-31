#pragma once
#include "eonsim/nonlinear_system.hpp"
#include "eonsim/vem3d_partition.hpp"
#include "../core/collective_stage.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace eonsim::vem3d {

// The reference coordinates and support masks do not change during solve().
// PETSc retains this space with the assembled P through numerical updates.
inline void configure_gamg(MPI_Comm comm,const Partition& mesh,NonlinearAssemblyPhases& phases) {
    phases.after_jacobian=[comm,&mesh](const std::vector<double>&,Mat p) {
        MatNullSpace existing=nullptr;
        EONSIM_PETSC(MatGetNearNullSpace(p,&existing));
        if(existing) return;
        EONSIM_PETSC(MatSetBlockSize(p,3));

        // Translate and scale positions to avoid coordinate-origin dependent
        // loss of rank. Empty ranks participate without duplicating ghosts.
        const PetscInt n=mesh.layout.owned/3;
        std::array<double,6> bounds;
        bounds.fill(std::numeric_limits<double>::lowest());
        for(PetscInt a=0;a<n;++a) for(int i=0;i<3;++i) {
            const double x=mesh.nodes[a].x[i];
            bounds[i]=std::max(bounds[i],x);
            bounds[3+i]=std::max(bounds[3+i],-x);
        }
        collective::check(comm,MPI_Allreduce(MPI_IN_PLACE,bounds.data(),6,MPI_DOUBLE,MPI_MAX,comm));
        Vec3 center{};
        double radius=0.;
        for(int i=0;i<3;++i) {
            center[i]=.5*bounds[i]-.5*bounds[3+i];
            radius=std::max(radius,.5*bounds[i]+.5*bounds[3+i]);
        }
        if(!(radius>0&&std::isfinite(radius))) throw std::runtime_error("Invalid gamg reference extent");

        std::array<PetscOwner<Vec,VecDestroy>,6> vectors;
        std::array<Vec,6> basis{};
        PetscInt count=0;
        for(int k=0;k<6;++k) {
            EONSIM_PETSC(MatCreateVecs(p,vectors[k].put(),nullptr));
            Vec v=vectors[k].get();
            PetscScalar* entries;
            EONSIM_PETSC(VecGetArrayWrite(v,&entries));
            for(PetscInt a=0;a<n;++a) {
                const auto& node=mesh.nodes[a];
                Vec3 motion{};
                if(k<3) motion[k]=1.;
                else {
                    // e_i cross (X - center)
                    const int j=(k+1)%3,l=(k+2)%3;
                    motion[j]=-(node.x[l]-center[l])/radius;
                    motion[l]= (node.x[j]-center[j])/radius;
                }
                for(int i=0;i<3;++i) entries[3*a+i]=node.mask[i]?0.:motion[i];
            }
            EONSIM_PETSC(VecRestoreArrayWrite(v,&entries));
            // Supports can remove a translation or make a rotation dependent.
            // Reorthogonalize the remaining modes in the global owned norm.
            PetscReal original,norm;
            EONSIM_PETSC(VecNorm(v,NORM_2,&original));
            for(int pass=0;pass<2&&count;++pass) {
                std::array<PetscScalar,6> dots{};
                EONSIM_PETSC(VecMDot(v,count,basis.data(),dots.data()));
                for(PetscInt i=0;i<count;++i) dots[i]=-dots[i];
                EONSIM_PETSC(VecMAXPY(v,count,dots.data(),basis.data()));
            }
            EONSIM_PETSC(VecNorm(v,NORM_2,&norm));
            if(norm<=1.e-12*original) continue;
            EONSIM_PETSC(VecScale(v,1./norm));
            basis[count++]=v;
        }
        if(!count) throw std::runtime_error("No unconstrained gamg displacement modes");
        PetscOwner<MatNullSpace,MatNullSpaceDestroy> space;
        EONSIM_PETSC(MatNullSpaceCreate(comm,PETSC_FALSE,count,basis.data(),space.put()));
        EONSIM_PETSC(MatSetNearNullSpace(p,space.get()));
    };
}
} // namespace eonsim::vem3d
