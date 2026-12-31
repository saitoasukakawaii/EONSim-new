#pragma once
#include "eonsim/linear_system.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace eonsim {

// Common small, generally nonsymmetric system for explicit pressure unknowns
// and condensed impedance updates. The second half of the packed Gram array
// holds absolute accumulation bounds for the cancellation check.
class RcrDenseFactor {
    PetscInt count=0;
    std::vector<PetscScalar> lu,row_scale,column_scale;
    std::vector<PetscInt> pivots;
public:
    void resize(PetscInt n) {
        count=n;
        lu.resize(static_cast<std::size_t>(n)*n);
        row_scale.resize(n); column_scale.resize(n); pivots.resize(n);
    }
    void factor(const std::vector<PetscScalar>& global_gram) {
        const auto square=static_cast<std::size_t>(count)*count;
        const double tolerance=64*std::numeric_limits<double>::epsilon()*std::max<PetscInt>(1,count);
        for(PetscInt i=0;i<count;++i) {
            row_scale[i]=0;
            double accumulation_scale=0;
            for(PetscInt j=0;j<count;++j) {
                const auto index=static_cast<std::size_t>(i)*count+j;
                row_scale[i]=std::max(row_scale[i],std::abs(global_gram[index]));
                accumulation_scale=std::max(accumulation_scale,global_gram[square+index]);
            }
            if(!std::isfinite(row_scale[i])||!std::isfinite(accumulation_scale)||
               !(row_scale[i]>tolerance*accumulation_scale))
                throw LinearSolveFailure("RCR port Schur is singular, nonfinite or cancelled at working precision");
        }
        for(PetscInt j=0;j<count;++j) {
            column_scale[j]=0;
            for(PetscInt i=0;i<count;++i)
                column_scale[j]=std::max(column_scale[j],std::abs(global_gram[static_cast<std::size_t>(i)*count+j]/row_scale[i]));
            if(!std::isfinite(column_scale[j])||!(column_scale[j]>0))
                throw LinearSolveFailure("RCR port Schur has an empty or nonfinite column");
        }
        for(PetscInt i=0;i<count;++i) for(PetscInt j=0;j<count;++j)
            lu[static_cast<std::size_t>(i)*count+j]=(global_gram[static_cast<std::size_t>(i)*count+j]/row_scale[i])/column_scale[j];
        // One port uses a scalar denominator; the common scaled storage also
        // avoids overflow in q=g/S for widely differing port impedances.
        for(PetscInt k=0;k<count;++k) {
            PetscInt pivot=k;
            for(PetscInt i=k+1;i<count;++i)
                if(std::abs(lu[static_cast<std::size_t>(i)*count+k])>std::abs(lu[static_cast<std::size_t>(pivot)*count+k])) pivot=i;
            pivots[k]=pivot;
            const double value=lu[static_cast<std::size_t>(pivot)*count+k];
            if(!std::isfinite(value)||std::abs(value)<=tolerance)
                throw LinearSolveFailure("RCR port Schur has a singular or ill-conditioned dense pivot");
            if(pivot!=k) for(PetscInt j=0;j<count;++j)
                std::swap(lu[static_cast<std::size_t>(k)*count+j],lu[static_cast<std::size_t>(pivot)*count+j]);
            for(PetscInt i=k+1;i<count;++i) {
                auto& multiplier=lu[static_cast<std::size_t>(i)*count+k];
                multiplier/=lu[static_cast<std::size_t>(k)*count+k];
                for(PetscInt j=k+1;j<count;++j)
                    lu[static_cast<std::size_t>(i)*count+j]-=multiplier*lu[static_cast<std::size_t>(k)*count+j];
            }
        }
        if(!std::all_of(lu.begin(),lu.end(),[](double value){return std::isfinite(value);}))
            throw LinearSolveFailure("Nonfinite RCR port Schur factor");
    }

    bool solve(std::vector<PetscScalar>& port_rhs,std::vector<PetscScalar>& negative_solution) const {
        for(PetscInt i=0;i<count;++i) port_rhs[i]/=row_scale[i];
        // Later factorization pivots also swap earlier L multipliers. Apply
        // the complete recorded row permutation before forward substitution.
        for(PetscInt k=0;k<count;++k)
            if(pivots[k]!=k) std::swap(port_rhs[k],port_rhs[pivots[k]]);
        for(PetscInt k=0;k<count;++k) {
            for(PetscInt i=k+1;i<count;++i)
                port_rhs[i]-=lu[static_cast<std::size_t>(i)*count+k]*port_rhs[k];
        }
        for(PetscInt i=count;i-->0;) {
            for(PetscInt j=i+1;j<count;++j)
                port_rhs[i]-=lu[static_cast<std::size_t>(i)*count+j]*port_rhs[j];
            port_rhs[i]/=lu[static_cast<std::size_t>(i)*count+i];
        }
        bool finite=true;
        for(PetscInt i=0;i<count;++i) {
            port_rhs[i]/=column_scale[i];
            negative_solution[i]=-port_rhs[i];
            finite=finite&&std::isfinite(port_rhs[i]);
        }
        return finite;
    }
};
} // namespace eonsim
