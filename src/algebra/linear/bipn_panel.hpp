#pragma once
#include "bipn_product.hpp"
#include <cmath>
#include <limits>

namespace eonsim::nonlinear_detail {
// A right-preconditioned update remains an admissible direction even when a
// projected subfield vanishes. Use [z, Pi_p z, Pi_sm z] rather than disjoint
// fields: the span is identical and the original update is considered first.
struct BipnPanel {
    using Storage=PetscOwner<Vec,VecDestroy>;
    int mode=0;
    bool batch=false,fuse=false,verify=false;
    int retained=0,dropped=0,fused=0,triples=0,reductions=0,fallback=0;
    std::vector<int> labels[2];
    Storage mask,reference;
    BipnProduct kernel;

    void configure(const std::vector<unsigned char>& fields) {
        for(auto& v:labels) { v.clear(); v.reserve(fields.size()); }
        for(const auto field:fields) {
            labels[0].push_back(field==1);
            labels[1].push_back(std::min(int(field),2));
        }
    }
    void start(Vec sample) {
        retained=dropped=fused=triples=reductions=fallback=0;
        kernel.begin_solve();
        if(!mask.get()) EONSIM_PETSC(VecDuplicate(sample,mask.put()));
        if(verify&&!reference.get()) EONSIM_PETSC(VecDuplicate(sample,reference.put()));
    }
    static void select(Vec src,Vec dest,const std::vector<int>& group,int pick) {
        const double* x=nullptr;
        double* y=nullptr;
        EONSIM_PETSC(VecGetArrayRead(src,&x));
        EONSIM_PETSC(VecGetArrayWrite(dest,&y));
        for(std::size_t i=0;i<group.size();++i) y[i]=group[i]==pick?x[i]:0.;
        EONSIM_PETSC(VecRestoreArrayWrite(dest,&y));
        EONSIM_PETSC(VecRestoreArrayRead(src,&x));
    }
    void multiply(Mat a,int n,Vec* z,Vec* w) {
        const auto& group=labels[n-2];
        if(n==3) ++triples;
        for(int j=1;j<n;++j) select(z[0],z[j],group,j);
        const bool done=fuse&&kernel.apply(a,z[0],w,n,group);
        if(done) ++fused;
        if(!done||verify) {
            select(z[0],mask.get(),group,0);
            for(int j=0;j<n;++j) {
                const Vec expected=done?reference.get():w[j];
                EONSIM_PETSC(MatMult(a,j?z[j]:mask.get(),expected));
                if(done) {
                    double norm=0.,diff=0.;
                    EONSIM_PETSC(VecNorm(expected,NORM_2,&norm));
                    EONSIM_PETSC(VecAXPY(expected,-1.,w[j]));
                    EONSIM_PETSC(VecNorm(expected,NORM_2,&diff));
                    if(!std::isfinite(diff)||diff>1.e-11*std::max(norm,1.e-30))
                        throw std::runtime_error("BIPN split product differs from independent MatMult");
                }
            }
        }
        if(mode!=1) for(int j=1;j<n;++j) EONSIM_PETSC(VecAXPY(w[0],1.,w[j]));
    }

    // Mode 1 only. A bounded two-column least-squares PC for each Arnoldi
    // vector v. The external solve still receives just one direction.
    template<class Sum>
    void local_fit(Vec input,Vec* z,Vec* w,Sum sum) {
        const double *x=nullptr,*p=nullptr,*v=nullptr;
        EONSIM_PETSC(VecGetArrayRead(w[0],&x));
        EONSIM_PETSC(VecGetArrayRead(w[1],&p));
        EONSIM_PETSC(VecGetArrayRead(input,&v));
        double a=0.,b=0.,d=0.,rx=0.,rp=0.;
        for(std::size_t i=0;i<labels[0].size();++i) {
            a+=x[i]*x[i]; b+=x[i]*p[i]; d+=p[i]*p[i];
            rx+=x[i]*v[i]; rp+=p[i]*v[i];
        }
        EONSIM_PETSC(VecRestoreArrayRead(input,&v));
        EONSIM_PETSC(VecRestoreArrayRead(w[1],&p));
        EONSIM_PETSC(VecRestoreArrayRead(w[0],&x));
        double g[]={a,b,d,rx,rp};
        sum(g,5);
        const double u=std::sqrt(g[0]),t=std::sqrt(g[2]);
        if(std::isnormal(u)&&std::isnormal(t)) {
            const double rho=g[1]/u/t,det=1.-rho*rho;
            if(det>1.e-8) {
                const double c=(g[3]/u-rho*g[4]/t)/det/u;
                const double e=(g[4]/t-rho*g[3]/u)/det/t;
                if(std::isfinite(c)&&std::isfinite(e)&&std::max(std::abs(c),std::abs(e))<1.e6&&
                   std::max(std::abs(c),std::abs(e))>1.e-12) {
                    double* direction=nullptr;
                    EONSIM_PETSC(VecGetArray(z[0],&direction));
                    for(std::size_t i=0;i<labels[0].size();++i)
                        direction[i]*=labels[0][i]?e:c;
                    EONSIM_PETSC(VecRestoreArray(z[0],&direction));
                    EONSIM_PETSC(VecScale(w[0],c));
                    EONSIM_PETSC(VecAXPY(w[0],e,w[1]));
                    return;
                }
            }
        }
        ++fallback;
        EONSIM_PETSC(VecAXPY(w[0],1.,w[1]));
    }
};
} // namespace eonsim::nonlinear_detail
