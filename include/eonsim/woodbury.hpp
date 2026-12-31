#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace eonsim {
// Inverse of I - V^T D for x = x0 + D c. For additive updates supply -D.
// The caller computes the distributed inner products once, in its own layout.
// Failed factorization invalidates the old core. No partial update is published.
template<int Capacity> class WoodburyCore {
    static_assert(Capacity>0);
    double inverse_[Capacity][Capacity]{};
    int rank_=0;
public:
    double error=0,gain=0;
    bool factor(int n,const double (&gram)[Capacity][Capacity],double pivot_floor=1.e-11,
                double error_limit=1.e-9,double gain_limit=1.e7) {
        rank_=0;
        error=gain=0.;
        if(n<1||n>Capacity||!(pivot_floor>0&&error_limit>0&&gain_limit>0)) return false;
        double mat[Capacity][Capacity]{};
        for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
            if(!std::isfinite(gram[i][j])) return false;
            inverse_[i][j]=double(i==j);
            mat[i][j]=inverse_[i][j]-gram[i][j];
        }
        for(int i=0;i<n;++i) {
            int pivot=i;
            for(int j=i+1;j<n;++j) if(std::abs(mat[j][i])>std::abs(mat[pivot][i])) pivot=j;
            if(!(std::abs(mat[pivot][i])>pivot_floor)) return false;
            for(int j=0;j<n;++j) {
                std::swap(mat[pivot][j],mat[i][j]);
                std::swap(inverse_[pivot][j],inverse_[i][j]);
            }
            const double d=mat[i][i];
            for(int j=0;j<n;++j) { mat[i][j]/=d; inverse_[i][j]/=d; }
            for(int k=0;k<n;++k) if(i!=k) {
                const double c=mat[k][i];
                for(int j=0;j<n;++j) { mat[k][j]-=c*mat[i][j]; inverse_[k][j]-=c*inverse_[i][j]; }
            }
        }
        for(int i=0;i<n;++i) for(int j=0;j<n;++j) {
            double v=-double(i==j);
            for(int k=0;k<n;++k) v+=(double(i==k)-gram[i][k])*inverse_[k][j];
            if(!std::isfinite(v)||!std::isfinite(inverse_[i][j])) return false;
            error=std::max(error,std::abs(v));
            gain=std::max(gain,std::abs(inverse_[i][j]));
        }
        if(error>=error_limit||gain>=gain_limit) return false;
        rank_=n;
        return true;
    }
    bool solve(const double* rhs,double* out) const {
        if(!rank_) return false;
        double tmp[Capacity]{};
        for(int i=0;i<rank_;++i) {
            for(int j=0;j<rank_;++j) tmp[i]+=inverse_[i][j]*rhs[j];
            if(!std::isfinite(tmp[i])) return false;
        }
        std::copy_n(tmp,rank_,out);
        return true;
    }
    // D may consist of different physical fields, with one axpy callback per column.
    template<class Add> bool update(const double* rhs,Add add) const {
        double c[Capacity];
        if(!solve(rhs,c)) return false;
        for(int j=0;j<rank_;++j) add(j,c[j]);
        return true;
    }
};
}
