#pragma once
#include "../preconditioner/frozen_space.hpp"

namespace eonsim::nonlinear_detail {
// Small sampled harmonic space. Refresh images on the current Jacobian before
// projecting the true residual left by H4. Never change the stopping tolerance.
struct StrictRitz {
    using Vector=PetscOwner<Vec,VecDestroy>;
    pc_detail::frozen_space::Basis samples,live;
    Vector keep[2],trial,check;
    int used=0,age=0;
    PetscInt interval=12;
    bool enabled=false;
    void project(Mat a,Vec x,Vec b,Vec r,double& beta) {
        if(!used||beta<=0) return;
        PetscInt n=0;
        for(int i=0;i<used;++i) {
            EONSIM_PETSC(VecCopy(keep[i].get(),live.directions[n]));
            EONSIM_PETSC(live.append(a,n));
        }
        if(!n) return;
        PetscScalar h[2]{};
        EONSIM_PETSC(VecMDot(r,n,live.images,h));
        EONSIM_PETSC(VecCopy(x,trial.get()));
        EONSIM_PETSC(VecMAXPY(trial.get(),n,h,live.directions));
        EONSIM_PETSC(MatMult(a,trial.get(),check.get()));
        EONSIM_PETSC(VecAYPX(check.get(),-1.,b));
        double after;
        EONSIM_PETSC(VecNorm(check.get(),NORM_2,&after));
        bool ok=std::isfinite(after)&&after<beta;
        EONSIM_PETSC(PetscPrintf(PetscObjectComm((PetscObject)a),
             "strict_ritz rank=%d accepted=%d ratio=%.12g\n",int(n),int(ok),after/beta));
        if(ok) {
            EONSIM_PETSC(VecCopy(trial.get(),x));
            EONSIM_PETSC(VecCopy(check.get(),r));
            beta=after;
        }
    }
    void learn(Mat a,int count,Vec* z) {
        if(count<2||(used&&++age<interval)) return;
        age=0;
        if(!trial.get()) {
            EONSIM_PETSC(samples.allocate(z[0],6));
            EONSIM_PETSC(live.allocate(z[0],2));
            for(auto& k:keep) EONSIM_PETSC(VecDuplicate(z[0],k.put()));
            EONSIM_PETSC(VecDuplicate(z[0],trial.put()));
            EONSIM_PETSC(VecDuplicate(z[0],check.put()));
        }
        PetscInt n=0;
        int take=std::min(count,6);
        for(int j=0;j<take;++j) {
            EONSIM_PETSC(VecCopy(z[j*(count-1)/(take-1)],samples.directions[n]));
            EONSIM_PETSC(samples.append(a,n));
        }
        double h[36]{},y[12]{};
        if(!n) return;
        for(int j=0;j<n;++j) EONSIM_PETSC(VecMDot(samples.directions[j],n,samples.images,h+j*n));
        auto comm=PetscObjectComm((PetscObject)a);
        int rank=0;
        collective::check(comm,MPI_Comm_rank(comm,&rank));
        if(!rank) used=pc_detail::frozen_space::select(h,n,2,y);
        collective::check(comm,MPI_Bcast(&used,1,MPI_INT,0,comm));
        collective::check(comm,MPI_Bcast(y,used*n,MPI_DOUBLE,0,comm));
        for(int i=0;i<used;++i) {
            EONSIM_PETSC(VecSet(keep[i].get(),0.));
            EONSIM_PETSC(VecMAXPY(keep[i].get(),n,y+i*n,samples.directions));
        }
    }
};
}
