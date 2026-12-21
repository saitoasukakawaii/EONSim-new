#pragma once
#include "linear_policy.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim::nonlinear_detail {
// For Y=A*D, reduce the triangular part of [Y,b]^T[Y,b] together.
// Work on scaled columns: tiny but independent histories should not be
// discarded solely because the previous Newton correction was small.
// A failed pivot leaves the original Y and D untouched for CGS2.
inline bool history_gram(LinearPolicy& policy,KSP ksp,Mat a,Vec b,Vec x,
                         PetscInt n,Vec* d,Vec* y) {
#if defined(PETSC_USE_REAL_DOUBLE) && !defined(PETSC_USE_COMPLEX)
    constexpr PetscInt cap=LinearPolicy::max_history+1;
    Vec columns[cap]{};
    std::copy_n(y,n,columns);
    columns[n]=b;
    double gram[cap][cap]{};
    for(PetscInt i=0;i<=n;++i)
        EONSIM_PETSC(VecMDotBegin(columns[i],i+1,columns,gram[i]));
    for(PetscInt i=0;i<=n;++i)
        EONSIM_PETSC(VecMDotEnd(columns[i],i+1,columns,gram[i]));
    ++policy.dot_batches;
    ++policy.gram_batches;
    policy.dot_products+=(n+1)*(n+2)/2;
    double norm[cap]{},w[cap]{};
    for(PetscInt i=0;i<=n;++i) {
        if(!std::isfinite(gram[i][i])||gram[i][i]<=std::numeric_limits<double>::min()) return false;
        norm[i]=std::sqrt(gram[i][i]);
    }
    // Cholesky of the correlation matrix and forward substitution.
    // Do not form an inverse. Small pivots lose too much precision in
    // normal equations, so prefer the two-pass QR for such a history.
    for(PetscInt i=0;i<n;++i) {
        const double rhs=gram[n][i]/norm[i]/norm[n];
        if(!std::isfinite(rhs)) return false;
        w[i]=rhs;
        for(PetscInt j=0;j<=i;++j) {
            double v=gram[i][j]/norm[i]/norm[j];
            for(PetscInt k=0;k<j;++k) v-=gram[i][k]*gram[j][k];
            if(!std::isfinite(v)) return false;
            if(i==j) {
                if(v<=std::sqrt(PETSC_MACHINE_EPSILON)) return false;
                gram[i][j]=std::sqrt(v);
                w[i]/=gram[i][j];
            } else {
                gram[i][j]=v/gram[j][j];
                w[i]-=gram[i][j]*w[j];
            }
        }
    }
    for(PetscInt i=n;i-- >0;) {
        for(PetscInt j=i+1;j<n;++j) w[i]-=gram[j][i]*w[j];
        w[i]/=gram[i][i];
    }
    for(PetscInt i=0;i<n;++i) {
        w[i]*=norm[n]/norm[i];
        if(!std::isfinite(w[i])) return false;
    }
    EONSIM_PETSC(VecMAXPY(x,n,w,d));
    // An independently recomputed original residual must improve on
    // zero, regardless of the residual predicted by the small problem.
    const auto before=policy.projections;
    policy.accept_guess(ksp,a,b,x,norm[n],true);
    return policy.projections>before;
#else
    (void)policy; (void)ksp; (void)a; (void)b; (void)x; (void)n; (void)d; (void)y;
    return false;
#endif
}
} // namespace eonsim::nonlinear_detail
