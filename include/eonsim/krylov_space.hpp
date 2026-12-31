#pragma once
#include "eonsim/linear_system.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

namespace eonsim {
// One history per equation layout and Newton ordinal. Only verified algebraic
// corrections enter the ring. Discard the object when repartitioning.
template<int Depth> struct CorrectionHistory {
    static_assert(Depth>0);
    std::array<PetscOwner<Vec,VecDestroy>,Depth> corrections;
    int count=0;
    bool updated=false;
    void clear() { count=0; updated=false; }
    void advance() { if(!updated) count=0; updated=false; }
    bool push(Vec x,int depth) {
        if(depth<1||depth>Depth) throw std::invalid_argument("Invalid correction history depth");
        count=std::min(count+1,depth);
        for(int i=count-1;i>0;--i) std::swap(corrections[i],corrections[i-1]);
        auto& newest=corrections.front();
        bool created=!newest.get();
        if(created) EONSIM_PETSC(VecDuplicate(x,newest.put()));
        EONSIM_PETSC(VecCopy(x,newest.get()));
        updated=true;
        return created;
    }
};

// Applies a minimum-residual history or recycle projection to x. The caller
// supplies the current operator and RHS (or residual for an additive update)
// and remains responsible for checking the resulting true residual.
struct KrylovSpace {
    static constexpr PetscInt capacity_limit=32;
    using VecHandles=std::array<Vec,capacity_limit>;
    using DotValues=std::array<PetscScalar,capacity_limit>;
    // Current-operator QR scratch lives with the solver layout, never with the physical state.
    std::vector<PetscOwner<Vec,VecDestroy>> directions,images;
    PetscInt dot_batches=0,dot_products=0,vector_creations=0;
    void subtract_projection(Vec v,Vec* orthogonal,PetscInt count,Vec paired=nullptr,Vec* partners=nullptr);
    PetscInt project_current(Mat a,Vec b,Vec x,const PetscOwner<Vec,VecDestroy>* history,
                             PetscInt count,double rank_tolerance,bool drop_invalid=true);
};

inline PetscInt KrylovSpace::project_current(Mat a,Vec b,Vec x,const PetscOwner<Vec,VecDestroy>* history,
                                             PetscInt count,double rank_tolerance,bool drop_invalid) {
    if(count<0||count>capacity_limit||(!history&&count)||!(rank_tolerance>=0&&rank_tolerance<1))
        throw std::invalid_argument("Invalid recycle space");
    VecHandles u_basis{},c_basis{};
    PetscInt used=0;
    for(PetscInt i=0;i<count;++i) {
        const auto& stored=history[i];
        if(static_cast<std::size_t>(used)==directions.size()) {
            directions.emplace_back(); images.emplace_back();
            EONSIM_PETSC(VecDuplicate(x,directions.back().put()));
            EONSIM_PETSC(VecDuplicate(x,images.back().put()));
            vector_creations+=2;
        }
        const Vec u=directions[used].get(),c=images[used].get();
        EONSIM_PETSC(VecCopy(stored.get(),u)); EONSIM_PETSC(MatMult(a,u,c));
        PetscReal original=0; EONSIM_PETSC(VecNorm(c,NORM_2,&original));
        // A past correction may be poorly scaled for the current Jacobian.
        // Drop unusable predictor directions before normalizing either vector.
        if(drop_invalid&&(!std::isfinite(original)||original<std::numeric_limits<PetscReal>::min())) continue;
        if(!std::isfinite(original)) throw std::runtime_error("Nonfinite current recycled operator image");
        subtract_projection(c,c_basis.data(),used,u,u_basis.data());
        PetscReal norm=0; EONSIM_PETSC(VecNorm(c,NORM_2,&norm));
        if(drop_invalid&&(!std::isfinite(norm)||norm<std::numeric_limits<PetscReal>::min())) continue;
        if(!std::isfinite(norm)) throw std::runtime_error("Nonfinite orthogonalized recycled operator image");
        if(norm<=rank_tolerance*original||norm==0) continue;
        EONSIM_PETSC(VecScale(c,1./norm)); EONSIM_PETSC(VecScale(u,1./norm));
        c_basis[used]=c; u_basis[used]=u; ++used;
    }
    if(used) {
        DotValues coefficients{};
        EONSIM_PETSC(VecMDot(b,used,c_basis.data(),coefficients.data()));
        ++dot_batches; dot_products+=used;
        EONSIM_PETSC(VecMAXPY(x,used,coefficients.data(),u_basis.data()));
    }
    return used;
}

// Twice-applied classical Gram-Schmidt batches all independent dot products in
// each pass. Apply identical coefficients to paired directions to preserve A*u=c.
inline void KrylovSpace::subtract_projection(Vec v,Vec* orthogonal,PetscInt count,Vec paired,Vec* partners) {
    if(!count) return;
    DotValues coefficients{};
    for(int pass=0;pass<2;++pass) {
        EONSIM_PETSC(VecMDot(v,count,orthogonal,coefficients.data()));
        ++dot_batches; dot_products+=count;
        for(PetscInt i=0;i<count;++i) coefficients[i]=-coefficients[i];
        EONSIM_PETSC(VecMAXPY(v,count,coefficients.data(),orthogonal));
        if(paired) EONSIM_PETSC(VecMAXPY(paired,count,coefficients.data(),partners));
    }
}

}
