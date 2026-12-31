#pragma once
/** @file Exact forward and transpose Q1 tensor products for the CPU action.
 * The scalar and device laws retain the independent nodal formulation.
 */
#include "mapped_element.hpp"
#include <cstring>

namespace eonsim::fsi_detail::hex8_action {
using Flow=MappedFlow<Hex8Topology>;
using Packet=MappedActionPacket<Hex8Topology>;
using L=Packet::L;
using V=Packet::V;
using M=Packet::M;

// Keep the short tensor products in the caller's registers. Otherwise GCC
// can materialize each lane broadcast and each 3-vector result on the stack.
#if EONSIM_ELEMENT_SIMD && defined(__OPTIMIZE__) && (defined(__GNUC__) || defined(__clang__))
#define EONSIM_HEX8_INLINE inline __attribute__((always_inline))
#else
#define EONSIM_HEX8_INLINE inline
#endif
EONSIM_HEX8_INLINE L broadcast(double x) {
#if EONSIM_ELEMENT_SIMD && defined(__AVX2__) && !defined(__AVX512F__) && (defined(__GNUC__) || defined(__clang__))
    using Four=double __attribute__((vector_size(32)));
    const Four v{x,x,x,x};
    L result;
    static_assert(sizeof(result.values)==sizeof(v));
    std::memcpy(result.values.data(),&v,sizeof(v));
    return result;
#else
    return L(x);
#endif
}

inline L dot(const V& a,const V& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}

inline void freeze(const std::array<Point,8>& x,const fe_detail::MappedPoint& q,
                   Packet& p,std::size_t lane) {
    for(int k=0;k<3;++k) {
        const auto& mixed=q.reference->mixed[k];
        // N_6 = r*s*t, so its three mixed derivatives equal r, s and t.
        p.xi[k].values[lane]=mixed[6];
        const auto& a=q.inverse[(k+1)%3];
        const auto& b=q.inverse[(k+2)%3];
        const double trace=2.*volume_dot(a,b);
        auto& op=p.viscous[k];
        for(int i=0;i<3;++i) {
            p.inverse[k][i].values[lane]=q.inverse[k][i];
            double curvature=0.;
            for(int n=1;n<8;++n)curvature+=mixed[n]*(x[n][i]-x[0][i]);
            p.curvature[k][i].values[lane]=curvature;
            // Symmetric Hessian plus its trace times I (div of 2*strain).
            const int j=(i+1)%3,l=(i+2)%3;
            op.diagonal[i].values[lane]=2.*a[i]*b[i]+trace;
            op.off[i].values[lane]=a[j]*b[l]+b[j]*a[l];
        }
    }
}

// Tensor difference transform along r, s, t, in the element's cyclic
// bottom/top face ordering. Reused at all 8 or 64 quadrature points.
struct Polynomial {
    double c,r,s,t,st,tr,rs,rst;
    template<class F> static Polynomial transform(F f) {
        const double c=f(0),r=f(1)-c,s=f(3)-c,t=f(4)-c;
        const double upper_r=f(5)-f(4),rs=(f(2)-f(3))-r;
        return {c,r,s,t,(f(7)-f(4))-s,upper_r-r,rs,((f(6)-f(7))-upper_r)-rs};
    }
    EONSIM_HEX8_INLINE L value(const V& x,const L& dr) const {
        return (broadcast(c)+broadcast(s)*x[1])+(broadcast(t)+broadcast(st)*x[1])*x[2]+dr*x[0];
    }
    EONSIM_HEX8_INLINE L value(const V& x) const {
        return value(x,(broadcast(r)+broadcast(rs)*x[1])+(broadcast(tr)+broadcast(rst)*x[1])*x[2]);
    }
    // Mixed derivatives are linear along the remaining axis. Reuse these
    // three one-dimensional evaluations to compute the physical gradient.
    EONSIM_HEX8_INLINE V gradient(const Packet& p,V& mixed,L* result) const {
        const auto& x=p.xi;
        const L xyz=broadcast(rst);
        mixed={broadcast(st)+xyz*x[0],broadcast(tr)+xyz*x[1],broadcast(rs)+xyz*x[2]};
        const L dr=(broadcast(r)+broadcast(rs)*x[1])+mixed[1]*x[2];
        const L ds=(broadcast(s)+broadcast(st)*x[2])+mixed[2]*x[0];
        const L dt=(broadcast(t)+broadcast(tr)*x[0])+mixed[0]*x[1];
        if(result)*result=value(x,dr);
        V g;
        for(int j=0;j<3;++j)g[j]=dr*p.inverse[0][j]+ds*p.inverse[1][j]+dt*p.inverse[2][j];
        return g;
    }
};
struct Direction {
    Polynomial velocity[3],pressure,mesh[3],relative[3];
    Direction(const Flow& data,const Flow::State& d) {
        for(int i=0;i<3;++i) {
            velocity[i]=Polynomial::transform([&](int a){return d[7*a+i];});
            mesh[i]=Polynomial::transform([&](int a){return d[7*a+4+i];});
            // Interface and interior time increments may differ within a cell.
            relative[i]=Polynomial::transform([&](int a){
                return d[7*a+i]-d[7*a+4+i]*data.inverse_mesh_dt[a];
            });
        }
        pressure=Polynomial::transform([&](int a){return d[7*a+3];});
    }
};

EONSIM_HEX8_INLINE void evaluate(const Packet& p,const Direction& d,M& D,M& G,
                     V& du,V& dv,L& dp,V& pressure,V& visc) {
    M u_mixed,x_mixed;
    V unused;
    pressure=d.pressure.gradient(p,unused,&dp);
    for(int i=0;i<3;++i) {
        D[i]=d.mesh[i].gradient(p,x_mixed[i],nullptr);
        G[i]=d.velocity[i].gradient(p,u_mixed[i],&du[i]);
        dv[i]=d.relative[i].value(p.xi);
    }
    for(int j=0;j<3;++j) {
        const V displacement{D[0][j],D[1][j],D[2][j]};
        pressure[j]-=dot(p.pressure_gradient,displacement);
        for(int i=0;i<3;++i)G[i][j]-=dot(p.grad[i],displacement);
    }
    // For each mixed derivative, pull back dU - grad(U) dX. G is its
    // physical gradient, so subtract G times the *current* map curvature.
    for(int k=0;k<3;++k) {
        const V dx{x_mixed[0][k],x_mixed[1][k],x_mixed[2][k]};
        V m;
        for(int i=0;i<3;++i)
            m[i]=u_mixed[i][k]-dot(p.grad[i],dx)-dot(G[i],p.curvature[k]);
        const auto& op=p.viscous[k];
        for(int i=0;i<3;++i) {
            const int j=(i+1)%3,l=(i+2)%3;
            visc[i]+=op.diagonal[i]*m[i]+op.off[l]*m[j]+op.off[j]*m[l];
        }
    }
}

EONSIM_HEX8_INLINE void scatter_pair(const Packet& p,int stride,double* result,int node,
                                     const L& m,const L& z) {
    const L top=m*p.xi[2]+z;
    const L upper=p.weight*top,lower=p.weight*(m-top);
    double lo=result[node*stride],hi=result[(node+4)*stride];
    for(std::size_t k=0;k<L::width;++k) {
        lo+=lower.values[k];
        hi+=upper.values[k];
    }
    result[node*stride]=lo;
    result[(node+4)*stride]=hi;
}

// Transpose the tensor evaluation one axis at a time. A pair of linear
// shape functions adds to one and their derivatives cancel. The complement
// therefore costs a subtraction and uses the identical flux for both nodes.
inline void scatter(const Packet& p,const L& mass,const V& stress,int stride,double* result) {
    const auto& x=p.xi;
    const L dr=dot(p.inverse[0],stress),ds=dot(p.inverse[1],stress),dt=dot(p.inverse[2],stress);
    const L r1=mass*x[0]+dr,r0=mass-r1;
    const L ds1=ds*x[0],dt1=dt*x[0],dt0=dt-dt1;
    const L rs11=r1*x[1]+ds1,rs01=r0*x[1]+(ds-ds1);
    const L dt11=dt1*x[1],dt01=dt0*x[1];
    static_assert(8%L::width==0,"Hex8 quadrature fills complete action packets");
    scatter_pair(p,stride,result,0,r0-rs01,dt0-dt01);
    scatter_pair(p,stride,result,1,r1-rs11,dt1-dt11);
    scatter_pair(p,stride,result,2,rs11,dt11);
    scatter_pair(p,stride,result,3,rs01,dt01);
}
#undef EONSIM_HEX8_INLINE
} // namespace eonsim::fsi_detail::hex8_action
