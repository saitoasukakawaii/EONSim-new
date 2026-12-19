#pragma once
#include "eonsim/tet4.hpp"
#include "eonsim/time_step.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace eonsim::meshopt {
/// Exact-in-time geometric flux for a linearly moving oriented Tet4.
/// The face fluxes are swept signed volumes (not rates). Face order matches
/// the outward opposite-vertex convention. The polynomial minimum also
/// rejects an inverted intermediate map with valid endpoints.
struct LinearTetGcl {
    double before=0,after=0,minimum=0,residual=0;
    std::array<double,4> swept{};
};
inline LinearTetGcl linear_tet_gcl(const Tet4Topology::Nodal<Point>& old,
    const Tet4Topology::Nodal<Point>& next,double relative_floor=0) {
    if(!(relative_floor>=0&&relative_floor<=1))
        throw std::invalid_argument("Invalid linear Tet GCL volume floor");
    using L=long double;
    using V=std::array<L,3>;
    using X=std::array<V,4>;
    auto sub=[](const V& a,const V& b){V c{};for(int i=0;i<3;++i)c[i]=a[i]-b[i];return c;};
    auto cross=[](const V& a,const V& b){V c{};for(int i=0;i<3;++i)c[i]=a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3];return c;};
    auto dot=[](const V& a,const V& b){L v=0;for(int i=0;i<3;++i)v+=a[i]*b[i];return v;};
    auto det=[&](const V& a,const V& b,const V& c){return dot(a,cross(b,c));};
    X x{},d{};
    for(int a=0;a<4;++a)for(int i=0;i<3;++i) {
        if(!std::isfinite(old[a][i])||!std::isfinite(next[a][i]))throw StepRejected("Nonfinite linear Tet GCL input");
        x[a][i]=old[a][i];d[a][i]=L(next[a][i])-x[a][i];
    }
    // Volume(s) is cubic, evaluate every derivative root on the closed interval.
    const auto a=sub(x[1],x[0]),b=sub(x[2],x[0]),c=sub(x[3],x[0]);
    const auto u=sub(d[1],d[0]),v=sub(d[2],d[0]),w=sub(d[3],d[0]);
    const L p0=det(a,b,c),p1=det(u,b,c)+det(a,v,c)+det(a,b,w);
    const L p2=det(u,v,c)+det(u,b,w)+det(a,v,w),p3=det(u,v,w);
    const auto poly=[&](L t){return ((p3*t+p2)*t+p1)*t+p0;};
    // Evaluate the endpoint directly, rather than by polynomial cancellation.
    X y{};for(int i=0;i<4;++i)for(int j=0;j<3;++j)y[i][j]=next[i][j];
    const L end=det(sub(y[1],y[0]),sub(y[2],y[0]),sub(y[3],y[0]));
    L minimum=std::min(p0,end);
    const auto root=[&](L t){if(t>0&&t<1)minimum=std::min(minimum,poly(t));};
    const L A=3*p3,B=2*p2,C=p1;
    if(A==0){if(B!=0)root(-C/B);}
    else {
        const L disc=B*B-4*A*C;
        if(disc>=0) {
            const L q=-.5L*(B+std::copysign(std::sqrt(disc),B));
            if(q==0)root(-B/(2*A));
            else {root(q/A);root(C/q);}
        }
    }
    if(!(p0>0&&end>0&&minimum>0&&minimum>=relative_floor*p0)
            ||!std::isfinite(minimum)||!std::isfinite(p0)||!std::isfinite(end))
        throw StepRejected("Linear Tet GCL path volume floor");
    constexpr int faces[4][3]={{1,2,3},{0,3,2},{0,1,3},{0,2,1}};
    LinearTetGcl result;
    result.before=double(p0/6);result.after=double(end/6);result.minimum=double(minimum/6);
    L sum=0,scale=std::abs(p0/6)+std::abs(end/6);
    for(int f=0;f<4;++f) {
        const int i=faces[f][0],j=faces[f][1],k=faces[f][2];
        const auto e=sub(x[j],x[i]),h=sub(x[k],x[i]),de=sub(d[j],d[i]),dh=sub(d[k],d[i]);
        V mean{};for(int q=0;q<3;++q)mean[q]=(d[i][q]+d[j][q]+d[k][q])/3;
        // Integral of area vector = .5*(e x h + .5*(de x h + e x dh) + (de x dh)/3).
        const auto n0=cross(e,h),n1=cross(de,h),n2=cross(e,dh),n3=cross(de,dh);
        V integrated{};for(int q=0;q<3;++q)integrated[q]=.5L*(n0[q]+.5L*(n1[q]+n2[q])+n3[q]/3);
        const L flux=dot(mean,integrated);
        sum+=flux;scale+=std::abs(flux);result.swept[f]=double(flux);
        if(!std::isfinite(result.swept[f]))throw StepRejected("Linear Tet GCL flux outside finite range");
    }
    result.residual=double((end-p0)/6-sum);
    if(!(result.before>0&&result.after>0&&result.minimum>0)
       ||!std::isfinite(result.before)||!std::isfinite(result.after)||!std::isfinite(result.minimum)
       ||!std::isfinite(result.residual)
       ||std::abs((end-p0)/6-sum)>1e-12L*scale)
        throw StepRejected("Linear Tet GCL conservation mismatch");
    return result;
}
} // namespace eonsim::meshopt
